from __future__ import annotations

import json
from pathlib import Path

from mtase_motif.motifs import normalize_iupac


CONTRIBUTION_COLS = [
    "source_combo",
    "candidates",
    "linked",
    "ambiguous",
    "unresolved",
    "primary_motif_calls",
    "hint_only_motif_calls",
]

SOURCE_COMBO_ORDER = [
    "pfam_only",
    "tigrfams_only",
    "rebase_only",
    "pfam+rebase",
    "tigrfams+rebase",
    "pfam+tigrfams",
    "pfam+tigrfams+rebase",
]


def write_db_contribution(
    *,
    candidates_tsv: Path,
    motif_calls_tsv: Path,
    out_tsv: Path,
    metrics_json: Path | None = None,
) -> list[dict[str, str]]:
    candidates = _read_tsv(candidates_tsv)
    motif_calls = {row.get("candidate_id", ""): row for row in _read_tsv(motif_calls_tsv)}

    grouped: dict[str, dict[str, int]] = {}
    for candidate in candidates:
        candidate_id = candidate.get("candidate_id", "")
        combo = candidate.get("source_combo", "") or _source_combo_from_sources(
            candidate.get("candidate_sources", "")
        )
        if not combo:
            combo = "unknown"
        stats = grouped.setdefault(combo, _empty_stats())
        stats["candidates"] += 1

        call = motif_calls.get(candidate_id, {})
        state = call.get("assignment_state", "") or _assignment_state(call)
        if state in {"linked", "ambiguous", "unresolved"}:
            stats[state] += 1
        else:
            stats["unresolved"] += 1

        if normalize_iupac(call.get("motif_iupac", "")):
            stats["primary_motif_calls"] += 1
        elif normalize_iupac(call.get("hint_motif_iupac", "")):
            stats["hint_only_motif_calls"] += 1

    rows: list[dict[str, str]] = []
    for combo in _ordered_combos(grouped):
        stats = grouped[combo]
        rows.append(
            {
                "source_combo": combo,
                "candidates": str(stats["candidates"]),
                "linked": str(stats["linked"]),
                "ambiguous": str(stats["ambiguous"]),
                "unresolved": str(stats["unresolved"]),
                "primary_motif_calls": str(stats["primary_motif_calls"]),
                "hint_only_motif_calls": str(stats["hint_only_motif_calls"]),
            }
        )

    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    with out_tsv.open("w") as handle:
        handle.write("\t".join(CONTRIBUTION_COLS) + "\n")
        for row in rows:
            handle.write("\t".join(row[col] for col in CONTRIBUTION_COLS) + "\n")

    if metrics_json is not None:
        metrics_json.parent.mkdir(parents=True, exist_ok=True)
        metrics_json.write_text(
            json.dumps(
                {
                    "total_candidates": len(candidates),
                    "db_contribution": [_numeric_metric_row(row) for row in rows],
                },
                indent=2,
                sort_keys=True,
            )
        )

    return rows


def _empty_stats() -> dict[str, int]:
    return {
        "candidates": 0,
        "linked": 0,
        "ambiguous": 0,
        "unresolved": 0,
        "primary_motif_calls": 0,
        "hint_only_motif_calls": 0,
    }


def _read_tsv(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    lines = path.read_text().splitlines()
    if not lines:
        return []
    header = lines[0].split("\t")
    rows: list[dict[str, str]] = []
    for raw in lines[1:]:
        if not raw:
            continue
        parts = raw.split("\t")
        rows.append({header[i]: parts[i] if i < len(parts) else "" for i in range(len(header))})
    return rows


def _source_combo_from_sources(raw_sources: str) -> str:
    sources = {source.strip() for source in raw_sources.split(";") if source.strip()}
    ordered = [source for source in ("pfam", "tigrfams", "rebase") if source in sources]
    if not ordered:
        return ""
    if len(ordered) == 1:
        return f"{ordered[0]}_only"
    return "+".join(ordered)


def _assignment_state(row: dict[str, str]) -> str:
    if normalize_iupac(row.get("motif_iupac", "")):
        return "linked"
    if normalize_iupac(row.get("related_motif_iupac", "")) or normalize_iupac(
        row.get("hint_motif_iupac", "")
    ):
        return "ambiguous"
    return "unresolved"


def _numeric_metric_row(row: dict[str, str]) -> dict[str, str | int]:
    numeric_cols = set(CONTRIBUTION_COLS) - {"source_combo"}
    return {
        col: int(row[col]) if col in numeric_cols else row[col]
        for col in CONTRIBUTION_COLS
    }


def _ordered_combos(grouped: dict[str, dict[str, int]]) -> list[str]:
    ordered = [combo for combo in SOURCE_COMBO_ORDER if combo in grouped]
    extras = sorted(combo for combo in grouped if combo not in SOURCE_COMBO_ORDER)
    return ordered + extras
