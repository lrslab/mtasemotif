from __future__ import annotations

import csv
import math
from dataclasses import dataclass
from pathlib import Path
from typing import Optional

from mtase_motif.methylation import normalize_methylation
from mtase_motif.motifs import canonicalize_iupac_orientation, normalize_iupac
from mtase_motif.util import MtaseMotifError


SupportKey = tuple[str, str, str, str]
HAMMERHEAD_SUPPORT_COLUMNS = [
    "candidate_id",
    "motif_iupac",
    "methylation",
    "mod_position",
    "methylated_instances",
    "unmethylated_instances",
]


@dataclass(frozen=True)
class MethylationSupport:
    candidate_id: str
    motif_iupac: str
    methylation: str
    mod_position: str
    methylated_instances: int
    unmethylated_instances: int

    @property
    def total_instances(self) -> int:
        return self.methylated_instances + self.unmethylated_instances

    @property
    def fraction(self) -> float:
        total = self.total_instances
        if total <= 0:
            return 0.0
        return self.methylated_instances / total


@dataclass(frozen=True)
class MethylationValidation:
    methylated_instances: Optional[int] = None
    unmethylated_instances: Optional[int] = None
    covered_instances: Optional[int] = None
    fraction: Optional[float] = None
    state: str = "not_provided"


def load_methylation_support(path: Optional[Path]) -> list[MethylationSupport]:
    if path is None:
        return []
    if not path.exists():
        return []

    lines = path.read_text().splitlines()
    if not lines:
        return []

    header = lines[0].split("\t")
    required = ["motif_iupac"]
    missing = [col for col in required if col not in header]
    if missing:
        raise MtaseMotifError(
            f"Malformed methylation support TSV at {path}: missing required columns "
            + ", ".join(missing)
        )

    methylated_col = _first_existing(
        header,
        ["methylated_instances", "methylated_count", "modified_instances", "modified_count"],
    )
    unmethylated_col = _first_existing(
        header,
        [
            "unmethylated_instances",
            "unmethylated_count",
            "non_methylated_instances",
            "non_methylated_count",
            "canonical_instances",
            "canonical_count",
        ],
    )
    if methylated_col is None or unmethylated_col is None:
        raise MtaseMotifError(
            f"Malformed methylation support TSV at {path}: expected methylated and "
            "unmethylated count columns"
        )

    candidate_idx = header.index("candidate_id") if "candidate_id" in header else None
    motif_idx = header.index("motif_iupac")
    methylation_idx = header.index("methylation") if "methylation" in header else None
    mod_position_idx = header.index("mod_position") if "mod_position" in header else None
    methylated_idx = header.index(methylated_col)
    unmethylated_idx = header.index(unmethylated_col)

    records: list[MethylationSupport] = []
    for line_no, raw in enumerate(lines[1:], start=2):
        if not raw.strip():
            continue
        parts = raw.split("\t")
        if len(parts) <= max(motif_idx, methylated_idx, unmethylated_idx):
            continue
        motif = normalize_iupac(parts[motif_idx])
        if not motif:
            continue
        try:
            methylated = _parse_nonnegative_int(parts[methylated_idx])
            unmethylated = _parse_nonnegative_int(parts[unmethylated_idx])
        except ValueError as exc:
            raise MtaseMotifError(
                f"Malformed methylation support TSV at {path}:{line_no}: counts must be non-negative integers"
            ) from exc
        candidate_id = ""
        if candidate_idx is not None and len(parts) > candidate_idx:
            candidate_id = parts[candidate_idx].strip()
        methylation = ""
        if methylation_idx is not None and len(parts) > methylation_idx:
            methylation = normalize_methylation(parts[methylation_idx])
        mod_position = ""
        if mod_position_idx is not None and len(parts) > mod_position_idx:
            try:
                mod_position = _normalize_mod_position(parts[mod_position_idx])
            except ValueError as exc:
                raise MtaseMotifError(
                    f"Malformed methylation support TSV at {path}:{line_no}: "
                    "mod_position must be a positive integer"
                ) from exc
        records.append(
            MethylationSupport(
                candidate_id=candidate_id,
                motif_iupac=motif,
                methylation=methylation,
                mod_position=mod_position,
                methylated_instances=methylated,
                unmethylated_instances=unmethylated,
            )
        )
    return records


def hammerhead_motifs_to_methylation_support(
    *,
    motifs_tsv: Path,
    out_tsv: Path,
    candidate_id: str = "",
    min_methylated: int = 1,
    min_fraction: float = 0.0,
    top_n: Optional[int] = None,
    adenine_methylation: str = "m6A",
    cytosine_methylation: str = "m5C",
) -> list[MethylationSupport]:
    """Convert Hammerhead motif summary rows into normalized support records."""

    if min_methylated < 0:
        raise MtaseMotifError("--min-methylated must be non-negative")
    if min_fraction < 0.0 or min_fraction > 1.0:
        raise MtaseMotifError("--min-fraction must be between 0 and 1")
    if top_n is not None and top_n <= 0:
        raise MtaseMotifError("--top-n must be positive")

    records: list[MethylationSupport] = []
    with motifs_tsv.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        header = reader.fieldnames or []
        missing = [col for col in ("iupac", "x_high", "x_low") if col not in header]
        if missing:
            raise MtaseMotifError(
                f"Malformed Hammerhead motifs TSV at {motifs_tsv}: missing required columns "
                + ", ".join(missing)
            )

        for line_no, row in enumerate(reader, start=2):
            motif = normalize_iupac(row.get("iupac") or "")
            if not motif:
                continue
            try:
                methylated = _parse_nonnegative_count(row.get("x_high") or "")
                unmethylated = _parse_nonnegative_count(row.get("x_low") or "")
            except ValueError as exc:
                raise MtaseMotifError(
                    f"Malformed Hammerhead motifs TSV at {motifs_tsv}:{line_no}: "
                    "x_high and x_low must be non-negative counts"
                ) from exc
            total = methylated + unmethylated
            fraction = methylated / total if total > 0 else 0.0
            if methylated < min_methylated or fraction < min_fraction:
                continue
            records.append(
                MethylationSupport(
                    candidate_id=candidate_id.strip(),
                    motif_iupac=motif,
                    methylation=_infer_hammerhead_methylation(
                        row.get("center_base_called") or row.get("center_base") or "",
                        adenine_methylation=adenine_methylation,
                        cytosine_methylation=cytosine_methylation,
                    ),
                    mod_position=_hammerhead_mod_position(row),
                    methylated_instances=methylated,
                    unmethylated_instances=unmethylated,
                )
            )
            if top_n is not None and len(records) >= top_n:
                break

    _write_methylation_support(records, out_tsv)
    return records


def build_support_index(records: list[MethylationSupport]) -> dict[SupportKey, MethylationSupport]:
    grouped: dict[SupportKey, tuple[int, int]] = {}
    for record in records:
        key = (
            record.candidate_id,
            _canonical_motif(record.motif_iupac),
            normalize_methylation(record.methylation),
            record.mod_position,
        )
        current = grouped.get(key, (0, 0))
        grouped[key] = (
            current[0] + record.methylated_instances,
            current[1] + record.unmethylated_instances,
        )
    return {
        key: MethylationSupport(
            candidate_id=key[0],
            motif_iupac=key[1],
            methylation=key[2],
            mod_position=key[3],
            methylated_instances=value[0],
            unmethylated_instances=value[1],
        )
        for key, value in grouped.items()
    }


def choose_candidate_rescue_support(
    candidate_id: str,
    support_index: dict[SupportKey, MethylationSupport],
    *,
    min_covered_instances: int = 5,
    min_fraction: float = 0.5,
) -> Optional[MethylationSupport]:
    candidate_support = [
        support
        for key, support in support_index.items()
        if key[0] == candidate_id
        and support.motif_iupac
        and support.total_instances >= min_covered_instances
        and support.fraction >= min_fraction
    ]
    if not candidate_support:
        return None
    return sorted(
        candidate_support,
        key=lambda support: (
            -support.total_instances,
            -support.fraction,
            support.motif_iupac,
            support.methylation,
            support.mod_position,
        ),
    )[0]


def validate_motif_support(
    *,
    candidate_id: str,
    motif_iupac: str,
    methylation: str = "",
    mod_position: str = "",
    support_index: dict[SupportKey, MethylationSupport],
    support_provided: Optional[bool] = None,
    min_covered_instances: int = 5,
    supported_fraction: float = 0.5,
    contradicted_fraction: float = 0.1,
) -> MethylationValidation:
    if support_provided is None:
        support_provided = bool(support_index)
    motif = normalize_iupac(motif_iupac)
    if not motif:
        return MethylationValidation(
            state="not_applicable" if support_provided else "not_provided"
        )
    if not support_provided:
        return MethylationValidation()

    canonical = _canonical_motif(motif)
    methylation_norm = normalize_methylation(methylation)
    mod_position_norm = _normalize_mod_position(mod_position)
    support = _lookup_support(
        support_index,
        candidate_id=candidate_id,
        canonical_motif=canonical,
        methylation=methylation_norm,
        mod_position=mod_position_norm,
    )
    if support is None:
        return MethylationValidation(state="not_found")

    total = support.total_instances
    fraction = support.fraction
    if total <= 0:
        state = "insufficient"
    elif total < min_covered_instances:
        state = "insufficient"
    elif fraction >= supported_fraction:
        state = "supported"
    elif fraction <= contradicted_fraction:
        state = "contradicted"
    else:
        state = "mixed"

    return MethylationValidation(
        methylated_instances=support.methylated_instances,
        unmethylated_instances=support.unmethylated_instances,
        covered_instances=total,
        fraction=fraction,
        state=state,
    )


def validation_fields(validation: MethylationValidation) -> dict[str, str]:
    def count(value: Optional[int]) -> str:
        return "" if value is None else str(value)

    return {
        "methylation_support_state": validation.state,
        "methylation_support_methylated_instances": count(validation.methylated_instances),
        "methylation_support_unmethylated_instances": count(validation.unmethylated_instances),
        "methylation_support_covered_instances": count(validation.covered_instances),
        "methylation_support_fraction": (
            "" if validation.fraction is None else f"{validation.fraction:.3f}"
        ),
    }


def update_confidence_from_methylation_support(confidence: str, state: str) -> tuple[str, str]:
    if state == "supported":
        updated = _raise_confidence(confidence)
        return updated, "upgraded" if updated != confidence else "unchanged"
    if state == "contradicted":
        updated = "low" if confidence else ""
        return updated, "downgraded" if updated != confidence else "unchanged"
    if state in {"mixed", "insufficient"}:
        return confidence, "unchanged"
    return confidence, ""


def _raise_confidence(confidence: str) -> str:
    if confidence == "low":
        return "medium"
    if confidence == "medium":
        return "high"
    return confidence


def _canonical_motif(motif_iupac: str) -> str:
    return canonicalize_iupac_orientation(normalize_iupac(motif_iupac))


def _lookup_support(
    support_index: dict[SupportKey, MethylationSupport],
    *,
    candidate_id: str,
    canonical_motif: str,
    methylation: str,
    mod_position: str,
) -> Optional[MethylationSupport]:
    candidate_ids = [candidate_id, ""] if candidate_id else [""]
    methylation_mod_variants = [
        (methylation, mod_position),
        (methylation, ""),
        ("", mod_position),
        ("", ""),
    ]
    seen: set[SupportKey] = set()
    for current_candidate_id in candidate_ids:
        for current_methylation, current_mod_position in methylation_mod_variants:
            key = (
                current_candidate_id,
                canonical_motif,
                current_methylation,
                current_mod_position,
            )
            if key in seen:
                continue
            seen.add(key)
            support = support_index.get(key)
            if support is not None:
                return support
    return None


def _first_existing(header: list[str], candidates: list[str]) -> Optional[str]:
    for candidate in candidates:
        if candidate in header:
            return candidate
    return None


def _parse_nonnegative_int(raw: str) -> int:
    value = int(raw.strip())
    if value < 0:
        raise ValueError(raw)
    return value


def _parse_nonnegative_count(raw: str) -> int:
    text = raw.strip()
    if not text:
        raise ValueError(raw)
    value = float(text)
    if not math.isfinite(value) or value < 0:
        raise ValueError(raw)
    return int(round(value))


def _normalize_mod_position(raw: str) -> str:
    text = raw.strip()
    if not text:
        return ""
    value = int(text)
    if value <= 0:
        raise ValueError(raw)
    return str(value)


def _infer_hammerhead_methylation(
    base: str,
    *,
    adenine_methylation: str,
    cytosine_methylation: str,
) -> str:
    base_norm = base.strip().upper()
    if base_norm == "A":
        return normalize_methylation(adenine_methylation)
    if base_norm == "C":
        return normalize_methylation(cytosine_methylation)
    return ""


def _hammerhead_mod_position(row: dict[str, str]) -> str:
    for column in ("center_offset_called_1based", "anchor_1based"):
        raw = row.get(column, "")
        if not raw or not raw.strip():
            continue
        try:
            return _normalize_mod_position(raw)
        except ValueError:
            return ""
    return ""


def _write_methylation_support(records: list[MethylationSupport], out_tsv: Path) -> None:
    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    with out_tsv.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=HAMMERHEAD_SUPPORT_COLUMNS,
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        for record in records:
            writer.writerow(
                {
                    "candidate_id": record.candidate_id,
                    "motif_iupac": record.motif_iupac,
                    "methylation": record.methylation,
                    "mod_position": record.mod_position,
                    "methylated_instances": record.methylated_instances,
                    "unmethylated_instances": record.unmethylated_instances,
                }
            )
