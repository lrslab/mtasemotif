from __future__ import annotations

from pathlib import Path

from mtase_motif.methylation import methylation_position, normalize_methylation
from mtase_motif.motifs import (
    canonicalize_iupac_orientation,
    classify_iupac_motif,
    infer_mod_position,
    normalize_iupac,
    reverse_complement_iupac,
)

RESULT_SCHEMA_VERSION = "mtase-motif-results-v2"

MOTIF_SEMANTIC_COLS = [
    "mod_position",
    "mod_position_source",
    "motif_class",
    "motif_canonical_iupac",
    "motif_reverse_complement_iupac",
    "assignment_state",
]

METHYLATION_SUPPORT_COLS = [
    "methylation_support_state",
    "methylation_support_methylated_instances",
    "methylation_support_unmethylated_instances",
    "methylation_support_covered_instances",
    "methylation_support_fraction",
    "confidence_before_methylation",
    "methylation_confidence_update",
]

ARCHITECTURE_COLS = [
    "motif_architecture_agreement",
    "motif_architecture_score",
    "confidence_before_architecture",
    "architecture_confidence_update",
]

LOCUS_COLS = [
    "locus_group_id",
]

MOTIF_RESULT_DERIVED_COLS = METHYLATION_SUPPORT_COLS + ARCHITECTURE_COLS
SUMMARY_RESULT_DERIVED_COLS = METHYLATION_SUPPORT_COLS + LOCUS_COLS + ARCHITECTURE_COLS

RESULT_COLS = [
    "candidate_id",
    "contig",
    "start_1based",
    "end_1based",
    "strand",
    "locus_group_id",
    "candidate_type_hint",
    "candidate_evidence_score",
    "candidate_sources",
    "assignment_state",
    "motif_iupac",
    "motif_class",
    "methylation",
    "mod_position",
    "methylation_source",
    "mod_position_source",
    "methylation_support_state",
    "motif_confidence_level",
    "assignment_method",
    "reference_id",
    "reference_pident_pct",
    "reference_qcov_pct",
    "reference_tcov_pct",
    "qc_status",
    "warnings",
]

METHYLATION_SUPPORT_DETAIL_COLS = [
    "candidate_id",
    "motif_iupac",
    "methylation_support_state",
    "methylated_instances",
    "unmethylated_instances",
    "covered_instances",
    "methylated_fraction",
    "motif_confidence_before_support",
    "motif_confidence_update",
]

MOTIF_LOCI_COLS = [
    "candidate_id",
    "motif_iupac",
    "scan_state",
    "motif_site_count",
    "motif_sites_per_mb",
    "warnings",
]

_CANDIDATE_FIELD_ALIASES = {
    "start_1based": "start",
    "end_1based": "end",
    "candidate_type_hint": "type_hint",
    "candidate_evidence_score": "confidence",
    "best_rebase_pident_pct": "best_rebase_pident",
    "best_rebase_qcov_pct": "best_rebase_qcov",
    "best_rebase_tcov_pct": "best_rebase_tcov",
}

_NAMED_ENZYME_MOD_POSITIONS = {
    ("GATC", "m6A"): 2,
    ("CCWGG", "m5C"): 2,
}


def derive_motif_semantics(
    motif_iupac: str,
    methylation: str,
    *,
    methylation_raw: str = "",
    methylation_source: str = "",
    mod_position: str = "",
    mod_position_source: str = "",
) -> dict[str, str]:
    motif = normalize_iupac(motif_iupac)
    methylation_norm = normalize_methylation(methylation)
    if not motif:
        return {
            "mod_position": "",
            "mod_position_source": "",
            "motif_class": "",
            "motif_canonical_iupac": "",
            "motif_reverse_complement_iupac": "",
        }
    explicit_position = _parse_position(mod_position, motif_length=len(motif))
    raw_position = methylation_position(methylation_raw, motif_length=len(motif))
    named_fallback_position = (
        _NAMED_ENZYME_MOD_POSITIONS.get(
            (canonicalize_iupac_orientation(motif), methylation_norm)
        )
        if methylation_source == "named_enzyme_fallback"
        else None
    )
    inferred_position = infer_mod_position(motif, methylation_norm)
    resolved_position = (
        explicit_position or raw_position or named_fallback_position or inferred_position
    )
    if mod_position_source == "known_motif_input_unknown" and explicit_position is None:
        # A missing experimental position must not become a claimed position
        # through the sequence-only raw/named/unique-base fallback paths.
        resolved_position = None
        resolved_source = mod_position_source
    elif explicit_position is not None:
        resolved_source = mod_position_source or "provided"
    elif raw_position is not None:
        resolved_source = "rebase_raw"
    elif named_fallback_position is not None:
        resolved_source = "named_enzyme_fallback"
    elif inferred_position is not None:
        resolved_source = "motif_unique_base"
    else:
        resolved_source = ""
    return {
        "mod_position": str(resolved_position) if resolved_position is not None else "",
        "mod_position_source": resolved_source,
        "motif_class": classify_iupac_motif(motif),
        "motif_canonical_iupac": canonicalize_iupac_orientation(motif),
        "motif_reverse_complement_iupac": reverse_complement_iupac(motif),
    }


def copy_motif_evidence_fields(motif_row: dict[str, str]) -> dict[str, str]:
    fields = {col: motif_row.get(col, "") for col in METHYLATION_SUPPORT_COLS + ARCHITECTURE_COLS}
    fields["methylation_support_methylated_instances"] = fields[
        "methylation_support_methylated_instances"
    ] or motif_row.get("methylation_support_methylated", "")
    fields["methylation_support_unmethylated_instances"] = fields[
        "methylation_support_unmethylated_instances"
    ] or motif_row.get("methylation_support_unmethylated", "")
    fields["methylation_support_covered_instances"] = fields[
        "methylation_support_covered_instances"
    ] or motif_row.get("methylation_support_total", "")
    return fields


def copy_summary_evidence_fields(
    motif_row: dict[str, str], candidate_row: dict[str, str]
) -> dict[str, str]:
    fields = copy_motif_evidence_fields(motif_row)
    fields["locus_group_id"] = candidate_row.get("locus_group_id", "")
    return fields


def write_tsv(path: Path, columns: list[str], rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        handle.write("\t".join(columns) + "\n")
        for row in rows:
            handle.write("\t".join(row.get(col, "") for col in columns) + "\n")


def write_results_table(
    *,
    candidates_tsv: Path,
    motif_calls_tsv: Path,
    out_tsv: Path,
    loci_summary_tsv: Path | None = None,
) -> list[dict[str, str]]:
    """Write the compact, one-row-per-candidate public results table."""

    candidates = _read_tsv(candidates_tsv)
    calls = {row.get("candidate_id", ""): row for row in _read_tsv(motif_calls_tsv)}
    loci = (
        {row.get("candidate_id", ""): row for row in _read_tsv(loci_summary_tsv)}
        if loci_summary_tsv is not None and loci_summary_tsv.is_file()
        else {}
    )

    rows: list[dict[str, str]] = []
    for candidate in candidates:
        candidate_id = candidate.get("candidate_id", "")
        call = calls.get(candidate_id, {})
        locus = loci.get(candidate_id, {})
        warnings = _result_warnings(call, locus)
        assignment_state = call.get("assignment_state", "") or "unresolved"
        if assignment_state == "unresolved":
            qc_status = "unresolved"
        elif assignment_state == "ambiguous":
            qc_status = "review"
        elif warnings:
            qc_status = "warning"
        else:
            qc_status = "pass"

        rows.append(
            {
                "candidate_id": candidate_id,
                "contig": candidate.get("contig", ""),
                "start_1based": candidate_field(candidate, "start_1based"),
                "end_1based": candidate_field(candidate, "end_1based"),
                "strand": candidate.get("strand", ""),
                "locus_group_id": candidate.get("locus_group_id", ""),
                "candidate_type_hint": candidate_field(
                    candidate, "candidate_type_hint"
                ),
                "candidate_evidence_score": candidate_field(
                    candidate, "candidate_evidence_score"
                ),
                "candidate_sources": candidate.get("candidate_sources", ""),
                "assignment_state": assignment_state,
                "motif_iupac": call.get("motif_iupac", ""),
                "motif_class": call.get("motif_class", ""),
                "methylation": call.get("methylation", ""),
                "mod_position": call.get("mod_position", ""),
                "methylation_source": call.get("methylation_source", ""),
                "mod_position_source": call.get("mod_position_source", ""),
                "methylation_support_state": call.get(
                    "methylation_support_state", ""
                ),
                "motif_confidence_level": call.get("confidence", ""),
                "assignment_method": call.get("method", ""),
                "reference_id": call.get("hit_id", ""),
                "reference_pident_pct": call.get("hit_pident", ""),
                "reference_qcov_pct": call.get("hit_qcov", ""),
                "reference_tcov_pct": call.get("hit_tcov", ""),
                "qc_status": qc_status,
                "warnings": ";".join(warnings),
            }
        )

    write_tsv(out_tsv, RESULT_COLS, rows)
    return rows


def write_methylation_support_table(
    *,
    motif_calls_tsv: Path,
    out_tsv: Path,
) -> list[dict[str, str]]:
    """Write one row per candidate when experimental support was supplied."""

    rows = [
        {
            "candidate_id": call.get("candidate_id", ""),
            "motif_iupac": call.get("motif_iupac", ""),
            "methylation_support_state": call.get(
                "methylation_support_state", ""
            ),
            "methylated_instances": call.get(
                "methylation_support_methylated_instances", ""
            ),
            "unmethylated_instances": call.get(
                "methylation_support_unmethylated_instances", ""
            ),
            "covered_instances": call.get(
                "methylation_support_covered_instances", ""
            ),
            "methylated_fraction": call.get(
                "methylation_support_fraction", ""
            ),
            "motif_confidence_before_support": call.get(
                "confidence_before_methylation", ""
            ),
            "motif_confidence_update": call.get(
                "methylation_confidence_update", ""
            ),
        }
        for call in _read_tsv(motif_calls_tsv)
    ]
    write_tsv(out_tsv, METHYLATION_SUPPORT_DETAIL_COLS, rows)
    return rows


def write_motif_loci_table(
    *,
    loci_summary_tsv: Path,
    out_tsv: Path,
) -> list[dict[str, str]]:
    """Write the compact public locus-scan summary."""

    rows = [
        {
            "candidate_id": locus.get("candidate_id", ""),
            "motif_iupac": locus.get("predicted_motif", ""),
            "scan_state": "completed",
            "motif_site_count": locus.get("num_sites", ""),
            "motif_sites_per_mb": locus.get("density_per_mb", ""),
            "warnings": locus.get("warnings", ""),
        }
        for locus in _read_tsv(loci_summary_tsv)
    ]
    write_tsv(out_tsv, MOTIF_LOCI_COLS, rows)
    return rows


def candidate_field(row: dict[str, str], field: str) -> str:
    """Read a v2 candidate field while accepting its v1 name as input."""

    value = row.get(field, "")
    if value:
        return value
    legacy_field = _CANDIDATE_FIELD_ALIASES.get(field)
    return row.get(legacy_field, "") if legacy_field else ""


def _parse_position(value: str, *, motif_length: int) -> int | None:
    try:
        position = int(value.strip())
    except (AttributeError, ValueError):
        return None
    if position <= 0 or position > motif_length:
        return None
    return position


def _read_tsv(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        return []
    lines = path.read_text().splitlines()
    if not lines:
        return []
    header = lines[0].split("\t")
    rows: list[dict[str, str]] = []
    for raw in lines[1:]:
        if not raw.strip():
            continue
        parts = raw.split("\t")
        rows.append(
            {column: parts[index] if index < len(parts) else "" for index, column in enumerate(header)}
        )
    return rows


def _result_warnings(call: dict[str, str], locus: dict[str, str]) -> list[str]:
    warnings = [
        value
        for source in (call.get("degraded_features", ""), locus.get("warnings", ""))
        for value in source.split(";")
        if value
    ]
    if call.get("methylation_conflict", ""):
        warnings.append("methylation_metadata_conflict")
    if call.get("motif_iupac", "") and not call.get("methylation", ""):
        warnings.append("methylation_unresolved")
    if not call.get("motif_iupac", ""):
        warnings.append("motif_unresolved")
    return list(dict.fromkeys(warnings))
