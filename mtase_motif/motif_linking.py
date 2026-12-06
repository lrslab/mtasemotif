from __future__ import annotations

import csv
import json
import re
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Optional

from mtase_motif.candidate_discovery import GeneCoord, gene_distance, parse_gff_coords
from mtase_motif.config import DEFAULT_KNOWN_MOTIF_POLICY, validate_known_motif_depth
from mtase_motif.methylation import methylation_labels, methylation_position, normalize_methylation
from mtase_motif.motifs import (
    IUPAC_TO_BASES,
    canonicalize_iupac_orientation,
    normalize_iupac,
    reverse_complement_iupac,
)
from mtase_motif.result_schema import write_tsv
from mtase_motif.util import MtaseMotifError


KNOWN_MOTIF_INPUT_COLS = [
    "known_motif_id",
    "motif_iupac",
    "methylation",
    "mod_position",
    "source",
]
KNOWN_MOTIF_INPUT_ALIASES = {
    "known_motif_id": ("known_motif_id", "motif_id"),
    "motif_iupac": ("motif_iupac", "observed_motif_iupac", "motif"),
}

KNOWN_MOTIF_LINK_COLS = [
    "known_motif_id",
    "observed_motif_iupac",
    "methylation",
    "mod_position",
    "source",
    "candidate_id",
    "rank",
    "link_state",
    "link_confidence",
    "link_score",
    "link_policy",
    "reference_id",
    "reference_target_id",
    "reference_motif_iupac",
    "reference_methylation",
    "reference_mod_position",
    "reference_methylation_source",
    "reference_mod_position_source",
    "reference_metadata_conflict",
    "reference_metadata_match_state",
    "methylation_compatibility",
    "mod_position_compatibility",
    "reference_orientation",
    "motif_relation",
    "motif_mismatches",
    "reference_evalue",
    "reference_bits",
    "reference_pident_pct",
    "reference_qcov_pct",
    "reference_tcov_pct",
    "supporting_reference_count",
    "type_iii_m_reference_id",
    "type_iii_m_pident_pct",
    "type_iii_m_qcov_pct",
    "type_iii_m_tcov_pct",
    "rm_partner_id",
    "rm_partner_distance_bp",
    "rm_partner_reference_id",
    "warnings",
    "primary_candidate_ids_json",
    "primary_candidate_count",
    "primary_set_truncated",
    "reference_competition_rank",
    "reference_bits_gap",
]


@dataclass(frozen=True)
class KnownMotif:
    motif_id: str
    motif_iupac: str
    methylation: str
    mod_position: str
    source: str


@dataclass(frozen=True)
class SearchHit:
    query: str
    target: str
    evalue: float
    bits: float
    pident: float
    qcov: float
    tcov: float


@dataclass(frozen=True)
class ReferenceEntry:
    protein_id: str
    reference_id: str
    motif_iupac: str
    methylation: str = ""
    mod_position: str = ""
    methylation_source: str = ""
    mod_position_source: str = ""
    methylation_conflict: str = ""
    mod_position_conflict: str = ""
    metadata_match_state: str = ""


@dataclass(frozen=True)
class RankedReference:
    hit: SearchHit
    reference: ReferenceEntry
    canonical_motif: str
    competition_rank: int
    bits_gap: float


@dataclass(frozen=True)
class MotifRelation:
    label: str
    weight: float
    mismatches: int
    reference_orientation: str = "forward"
    reference_offset: int = 0


@dataclass(frozen=True)
class ReferenceEvidence:
    hit: SearchHit
    reference: ReferenceEntry
    relation: MotifRelation
    strength: float
    methylation_compatibility: str = "unknown"
    mod_position_compatibility: str = "unknown"


@dataclass(frozen=True)
class RestrictionPartner:
    gene_id: str
    distance_bp: int
    reference_id: str
    context_score: float


def load_known_motifs(path: Path) -> list[KnownMotif]:
    """Load motif-first evidence used for reverse enzyme attribution.

    ``motif_iupac`` is the only required column. ``known_motif_id``,
    ``methylation``, ``mod_position`` and ``source`` are optional. Common
    aliases from experimental callers are accepted deliberately so this input
    remains easy to create by hand.
    """

    rows = _read_tsv(path)
    if not rows:
        raise MtaseMotifError(f"Known-motif TSV contains no motif rows: {path}")

    header = set(rows[0])
    motif_column = next(
        (
            name
            for name in KNOWN_MOTIF_INPUT_ALIASES["motif_iupac"]
            if name in header
        ),
        None,
    )
    if motif_column is None:
        raise MtaseMotifError(
            f"Malformed known-motif TSV at {path}: missing motif_iupac column "
            "(accepted aliases: observed_motif_iupac, motif)"
        )
    motif_id_column = next(
        (
            name
            for name in KNOWN_MOTIF_INPUT_ALIASES["known_motif_id"]
            if name in header
        ),
        None,
    )

    motifs: list[KnownMotif] = []
    seen_ids: set[str] = set()
    seen_values: set[tuple[str, str, str, str]] = set()
    for row_no, row in enumerate(rows, start=2):
        motif = normalize_iupac(row.get(motif_column, ""))
        if not motif:
            raise MtaseMotifError(
                f"Malformed known-motif TSV at {path}:{row_no}: invalid or blank motif"
            )
        motif_id = (
            row.get(motif_id_column, "").strip()
            if motif_id_column is not None
            else ""
        ) or f"known_motif_{row_no - 1}"
        if motif_id in seen_ids:
            raise MtaseMotifError(
                f"Malformed known-motif TSV at {path}:{row_no}: duplicate "
                f"known_motif_id {motif_id!r}"
            )
        seen_ids.add(motif_id)

        methylation_raw = row.get("methylation", "").strip()
        if methylation_raw and not methylation_labels(methylation_raw):
            raise MtaseMotifError(
                f"Malformed known-motif TSV at {path}:{row_no}: methylation must "
                "resolve to m6A, m5C, or m4C"
            )
        methylation = normalize_methylation(methylation_raw)
        mod_position = row.get("mod_position", "").strip()
        if mod_position:
            try:
                position = int(mod_position)
            except ValueError as exc:
                raise MtaseMotifError(
                    f"Malformed known-motif TSV at {path}:{row_no}: mod_position "
                    "must be an integer"
                ) from exc
            if position < 1 or position > len(motif):
                raise MtaseMotifError(
                    f"Malformed known-motif TSV at {path}:{row_no}: mod_position "
                    f"must be between 1 and {len(motif)}"
                )
            mod_position = str(position)
            if not _position_matches_chemistry(motif, mod_position, methylation):
                raise MtaseMotifError(
                    f"Malformed known-motif TSV at {path}:{row_no}: mod_position "
                    "base is incompatible with methylation on the displayed strand"
                )

        # Positions refer to the displayed strand. Reverse-complement strings
        # describe opposite modified strands, not interchangeable event IDs.
        source = row.get("source", "").strip() or "user_provided"
        value_key = (
            motif,
            methylation,
            mod_position,
            source,
        )
        if value_key in seen_values:
            continue
        seen_values.add(value_key)
        motifs.append(
            KnownMotif(
                motif_id=motif_id,
                motif_iupac=motif,
                methylation=methylation,
                mod_position=mod_position,
                source=source,
            )
        )
    if not motifs:
        raise MtaseMotifError(f"Known-motif TSV contains no unique motifs: {path}")
    return motifs


def motif_relation(
    observed: str,
    reference: str,
    *,
    observed_position: str = "",
    reference_position: str = "",
) -> Optional[MotifRelation]:
    """Classify exact, IUPAC-compatible, contained, or one-mismatch motifs.

    Both reference orientations are evaluated against the displayed observation.
    Position metadata describes the displayed strand, so reverse-complement
    recognition matching alone does not establish a modified-base match.
    A one-position incompatibility is
    intentionally a capped, medium-strength relationship rather than an exact
    specificity transfer.
    """

    observed_norm = normalize_iupac(observed)
    reference_norm = normalize_iupac(reference)
    if not observed_norm or not reference_norm:
        return None

    candidates: list[MotifRelation] = []
    obs = observed_norm
    for orientation, ref in (
        ("forward", reference_norm),
        ("reverse_complement", reverse_complement_iupac(reference_norm)),
    ):
        if len(obs) == len(ref):
            mismatches = _iupac_incompatibilities(obs, ref)
            if mismatches == 0:
                label = "exact" if obs == ref else "iupac_compatible"
                weight = 1.0 if label == "exact" else 0.97
                candidates.append(MotifRelation(label, weight, 0, orientation))
            elif mismatches == 1:
                candidates.append(MotifRelation("one_mismatch", 0.72, 1, orientation))
            continue

        # Very large length differences usually represent unrelated short
        # words embedded in bipartite motifs, not the same specificity.
        if abs(len(obs) - len(ref)) > 4:
            continue
        longer, shorter = (obs, ref) if len(obs) > len(ref) else (ref, obs)
        shorter_is_reference = len(ref) < len(obs)
        for offset in range(0, len(longer) - len(shorter) + 1):
            segment = longer[offset : offset + len(shorter)]
            mismatches = _iupac_incompatibilities(segment, shorter)
            character_differences = sum(
                1 for left, right in zip(segment, shorter) if left != right
            )
            if mismatches == 0 and character_differences == 0:
                prefix = (
                    "observed_contains_reference"
                    if shorter_is_reference
                    else "reference_contains_observed"
                )
                candidates.append(MotifRelation(
                    prefix, 0.96, 0, orientation,
                    offset if shorter_is_reference else -offset,
                ))
            elif mismatches == 1 and character_differences == 1:
                candidates.append(
                    MotifRelation(
                        "contained_one_mismatch", 0.68, 1, orientation,
                        offset if shorter_is_reference else -offset,
                    )
                )

    if not candidates:
        return None
    return max(candidates, key=lambda item: (
        item.weight,
        _position_compatibility(observed_position, reference_position, item) == "compatible",
        item.reference_orientation == "forward",
    ))


def extract_candidate_neighborhood_proteins(
    *,
    proteins_faa: Path,
    candidates_tsv: Path,
    gff_path: Path,
    out_faa: Path,
    window_bp: int = 5_000,
) -> int:
    """Extract proteins close enough to candidates to provide R-M evidence."""

    coords = parse_gff_coords(gff_path)
    candidates = _read_tsv(candidates_tsv)
    candidate_coords: list[GeneCoord] = []
    for row in candidates:
        candidate_id = row.get("candidate_id", "")
        coord = coords.get(candidate_id) or _coord_from_candidate_row(row)
        if coord is not None:
            candidate_coords.append(coord)

    out_faa.parent.mkdir(parents=True, exist_ok=True)
    written = 0
    current_header = ""
    chunks: list[str] = []

    def flush(handle) -> None:
        nonlocal written, current_header, chunks
        if not current_header:
            return
        protein_id = current_header.split()[0]
        coord = coords.get(protein_id)
        selected = coord is not None and any(
            coord.contig == candidate_coord.contig
            and gene_distance(coord, candidate_coord) <= window_bp
            for candidate_coord in candidate_coords
        )
        if selected:
            sequence = "".join(chunks)
            if sequence:
                handle.write(f">{current_header}\n")
                for offset in range(0, len(sequence), 60):
                    handle.write(sequence[offset : offset + 60] + "\n")
                written += 1
        current_header = ""
        chunks = []

    with proteins_faa.open(errors="ignore") as source, out_faa.open("w") as out:
        for raw in source:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                flush(out)
                current_header = line[1:].strip()
            elif current_header:
                chunks.append(line)
        flush(out)
    return written


def reverse_link_known_motifs(
    *,
    known_motifs_tsv: Path,
    candidates_tsv: Path,
    calls_by_id: dict[str, dict[str, str]],
    characterized_search_tsv: Path,
    characterized_proteins_faa: Path,
    type_iii_m_search_tsv: Optional[Path],
    type_iii_r_search_tsv: Optional[Path],
    gff_path: Optional[Path],
    out_tsv: Path,
    characterized_map_tsv: Optional[Path] = None,
    max_links_per_motif: int = 5,
    rm_window_bp: int = 5_000,
    policy: str = DEFAULT_KNOWN_MOTIF_POLICY,
    max_depth: Optional[int] = None,
) -> list[dict[str, str]]:
    """Rank candidate enzymes for experimentally known motifs and write evidence."""

    if policy not in {"evidence-weighted", "motif-aware"}:
        raise MtaseMotifError(f"Unknown known-motif policy: {policy!r}")
    validate_known_motif_depth(max_depth, policy)
    if max_links_per_motif < 1:
        raise MtaseMotifError("max_links_per_motif must be positive")
    known_motifs = load_known_motifs(known_motifs_tsv)
    candidate_rows = {
        row.get("candidate_id", ""): row
        for row in _read_tsv(candidates_tsv)
        if row.get("candidate_id", "")
    }
    characterized_hits = _load_search_hits(characterized_search_tsv)
    reference_catalog = _load_reference_catalog(
        characterized_proteins_faa,
        map_tsv=characterized_map_tsv,
    )
    ranked_references = {
        cid: _rank_reference_hits(characterized_hits.get(cid, []), reference_catalog, policy)
        for cid in candidate_rows
    }
    type_iii_m_hits = (
        _load_search_hits(type_iii_m_search_tsv)
        if type_iii_m_search_tsv is not None and type_iii_m_search_tsv.is_file()
        else {}
    )
    type_iii_r_hits = (
        _load_search_hits(type_iii_r_search_tsv)
        if type_iii_r_search_tsv is not None and type_iii_r_search_tsv.is_file()
        else {}
    )
    coords = parse_gff_coords(gff_path) if gff_path is not None else {}
    restriction_partners = _restriction_partners(
        candidate_rows=candidate_rows,
        coords=coords,
        type_iii_r_hits=type_iii_r_hits,
        window_bp=rm_window_bp,
    )
    if policy == "motif-aware":
        rows = _motif_aware_links(
            known_motifs=known_motifs,
            ranked_references=ranked_references,
            type_iii_m_hits=type_iii_m_hits,
            restriction_partners=restriction_partners,
            max_links_per_motif=max_links_per_motif,
            max_depth=max_depth,
        )
        write_tsv(out_tsv, KNOWN_MOTIF_LINK_COLS, rows)
        return rows
    exact_reservations = _exact_candidate_reservations(
        known_motifs=known_motifs,
        candidate_rows=candidate_rows,
        calls_by_id=calls_by_id,
        characterized_hits=characterized_hits,
        reference_catalog=reference_catalog,
    )

    output_rows: list[dict[str, str]] = []
    for known in known_motifs:
        scored: list[dict[str, object]] = []
        for candidate_id, candidate_row in candidate_rows.items():
            evidences = _matching_reference_evidence(
                known,
                characterized_hits.get(candidate_id, []),
                reference_catalog,
            )
            call_evidence = _call_reference_evidence(
                known,
                candidate_id=candidate_id,
                call=calls_by_id.get(candidate_id, {}),
                reference_catalog=reference_catalog,
            )
            if call_evidence is not None:
                evidences.append(call_evidence)
            if not evidences:
                continue
            evidences.sort(
                key=lambda item: (
                    not _reference_conflicts(item), item.strength, item.hit.bits,
                ),
                reverse=True,
            )
            best = evidences[0]
            supporting_count = len(
                {
                    (
                        evidence.reference.reference_id,
                        canonicalize_iupac_orientation(
                            evidence.reference.motif_iupac
                        ),
                    )
                    for evidence in evidences
                }
            )
            type_m_hit = _best_role_hit(type_iii_m_hits.get(candidate_id, []))
            type_m_quality = _sequence_quality(type_m_hit) if type_m_hit else 0.0
            partner = restriction_partners.get(candidate_id)
            candidate_quality = _clamp01(
                _float(candidate_row.get("candidate_evidence_score", ""))
            )
            modification_score, modification_warning = _modification_compatibility(
                known,
                candidate_row=candidate_row,
                call=calls_by_id.get(candidate_id, {}),
                reference=best.reference,
            )
            score = _clamp01(
                0.65 * best.strength
                + 0.10 * candidate_quality
                + 0.10 * type_m_quality
                + 0.10 * (partner.context_score if partner else 0.0)
                + 0.05 * modification_score
            )
            warnings: list[str] = []
            reserved_motif_id = exact_reservations.get(candidate_id, "")
            if (
                reserved_motif_id and reserved_motif_id != known.motif_id
                and best.relation.mismatches
            ):
                # A single MTase normally contributes one recognition
                # specificity. Reserve candidates with strong exact evidence
                # before ranking mismatch-only links for other observed motifs.
                score *= 0.45
                warnings.append("candidate_strongly_supports_other_known_motif")
            if best.relation.mismatches:
                warnings.append("motif_relation_one_mismatch")
            if modification_warning:
                warnings.append(modification_warning)
            if best.reference.methylation_conflict or best.reference.mod_position_conflict:
                warnings.append("reference_metadata_conflict")
            if best.methylation_compatibility == "unknown":
                warnings.append("reference_methylation_not_compared")
            if best.mod_position_compatibility == "unknown":
                warnings.append("mod_position_not_compared")
            elif best.mod_position_compatibility != "compatible":
                warnings.append("mod_position_" + best.mod_position_compatibility)
            if type_m_quality >= 0.55 and partner is None:
                warnings.append("type_iii_r_partner_not_found")

            confidence = _link_confidence(
                score=score,
                evidence=best,
                partner=partner,
                metadata_conflict=bool(modification_warning) or _reference_conflicts(best),
            )
            if not confidence:
                continue
            scored.append(
                {
                    "candidate_id": candidate_id,
                    "score": score,
                    "confidence": confidence,
                    "evidence": best,
                    "supporting_count": supporting_count,
                    "type_m_hit": type_m_hit,
                    "partner": partner,
                    "warnings": warnings,
                }
            )

        scored.sort(
            key=lambda item: (
                float(item["score"]),
                _confidence_rank(str(item["confidence"])),
                str(item["candidate_id"]),
            ),
            reverse=True,
        )
        ambiguous_top = (
            len(scored) > 1
            and float(scored[0]["score"]) >= 0.43
            and float(scored[1]["score"]) >= float(scored[0]["score"]) - 0.04
        )
        if not scored:
            output_rows.append(_empty_link_row(known))
            continue

        for rank, item in enumerate(scored[:max_links_per_motif], start=1):
            evidence = item["evidence"]
            assert isinstance(evidence, ReferenceEvidence)
            type_m_hit = item["type_m_hit"]
            assert type_m_hit is None or isinstance(type_m_hit, SearchHit)
            partner = item["partner"]
            assert partner is None or isinstance(partner, RestrictionPartner)
            confidence = str(item["confidence"])
            warnings = list(item["warnings"])
            pool = ranked_references[str(item["candidate_id"])]
            selected = pool.get(evidence.hit.target)
            # A sequence-first fallback or secondary HSP can lack a comparable
            # characterized-reference alignment at the selected bitscore.
            if selected and selected.hit.bits != evidence.hit.bits:
                selected = None
            if selected and _closer_nonmatching_reference(selected, pool):
                warnings.append("closer_reference_has_different_motif")
            if rank == 1 and ambiguous_top:
                link_state = "ambiguous"
                confidence = "medium"
                warnings.append("top_candidates_close")
            elif rank == 1 and confidence == "high":
                link_state = "linked"
            elif rank == 1:
                link_state = "candidate"
            else:
                link_state = "alternative"

            output_rows.append(
                {
                    "known_motif_id": known.motif_id,
                    "observed_motif_iupac": known.motif_iupac,
                    "methylation": known.methylation,
                    "mod_position": known.mod_position,
                    "source": known.source,
                    "candidate_id": str(item["candidate_id"]),
                    "rank": str(rank),
                    "link_state": link_state,
                    "link_confidence": confidence,
                    "link_score": f"{float(item['score']):.3f}",
                    "link_policy": policy,
                    "primary_candidate_ids_json": "",
                    "primary_candidate_count": "",
                    "primary_set_truncated": "",
                    "reference_id": evidence.reference.reference_id,
                    "reference_target_id": evidence.hit.target,
                    "reference_motif_iupac": evidence.reference.motif_iupac,
                    "reference_methylation": evidence.reference.methylation,
                    "reference_mod_position": evidence.reference.mod_position,
                    "reference_methylation_source": evidence.reference.methylation_source,
                    "reference_mod_position_source": evidence.reference.mod_position_source,
                    "reference_metadata_conflict": ";".join(filter(None, (
                        evidence.reference.methylation_conflict,
                        evidence.reference.mod_position_conflict,
                    ))),
                    "reference_metadata_match_state": evidence.reference.metadata_match_state,
                    "methylation_compatibility": evidence.methylation_compatibility,
                    "mod_position_compatibility": evidence.mod_position_compatibility,
                    "reference_orientation": evidence.relation.reference_orientation,
                    "motif_relation": evidence.relation.label,
                    "motif_mismatches": str(evidence.relation.mismatches),
                    "reference_evalue": f"{evidence.hit.evalue:g}",
                    "reference_bits": f"{evidence.hit.bits:g}",
                    "reference_competition_rank": str(selected.competition_rank) if selected else "",
                    "reference_bits_gap": f"{selected.bits_gap:g}" if selected else "",
                    "reference_pident_pct": f"{evidence.hit.pident:g}",
                    "reference_qcov_pct": f"{evidence.hit.qcov:g}",
                    "reference_tcov_pct": f"{evidence.hit.tcov:g}",
                    "supporting_reference_count": str(item["supporting_count"]),
                    "type_iii_m_reference_id": type_m_hit.target if type_m_hit else "",
                    "type_iii_m_pident_pct": f"{type_m_hit.pident:g}" if type_m_hit else "",
                    "type_iii_m_qcov_pct": f"{type_m_hit.qcov:g}" if type_m_hit else "",
                    "type_iii_m_tcov_pct": f"{type_m_hit.tcov:g}" if type_m_hit else "",
                    "rm_partner_id": partner.gene_id if partner else "",
                    "rm_partner_distance_bp": str(partner.distance_bp) if partner else "",
                    "rm_partner_reference_id": partner.reference_id if partner else "",
                    "warnings": ";".join(dict.fromkeys(warnings)),
                }
            )

    write_tsv(out_tsv, KNOWN_MOTIF_LINK_COLS, output_rows)
    return output_rows


def _alignment_rank(hit: SearchHit) -> tuple[float, ...]:
    return hit.bits, -hit.evalue, hit.qcov, hit.tcov, hit.pident


def _passes_link_alignment(hit: SearchHit, policy: str) -> bool:
    if policy == "motif-aware":
        return hit.evalue <= 1e-5 and hit.pident >= 30 and hit.qcov >= 50 and hit.tcov >= 50
    return hit.evalue <= 1e-3 and hit.pident >= 25 and hit.qcov >= 40 and hit.tcov >= 35


def _rank_reference_hits(
    hits: list[SearchHit], catalog: dict[str, ReferenceEntry], policy: str,
) -> dict[str, RankedReference]:
    """Rank distinct characterized targets before comparing their labels to the observation."""
    best_by_target: dict[str, SearchHit] = {}
    for hit in sorted(hits, key=_alignment_rank, reverse=True):
        best_by_target.setdefault(hit.target, hit)
    ranked: dict[str, RankedReference] = {}
    previous_bits = None
    top_bits = 0.0
    competition_rank = 0
    for hit in best_by_target.values():
        ref = catalog.get(hit.target)
        if not _passes_link_alignment(hit, policy) or ref is None or not ref.motif_iupac.strip("N"):
            continue
        if not ranked:
            top_bits = hit.bits
        if hit.bits != previous_bits:
            competition_rank = len(ranked) + 1
            previous_bits = hit.bits
        ranked[hit.target] = RankedReference(
            hit, ref, canonicalize_iupac_orientation(ref.motif_iupac),
            competition_rank, top_bits - hit.bits,
        )
    return ranked


def _motif_aware_links(
    *,
    known_motifs: list[KnownMotif],
    ranked_references: dict[str, dict[str, RankedReference]],
    type_iii_m_hits: dict[str, list[SearchHit]],
    restriction_partners: dict[str, RestrictionPartner],
    max_links_per_motif: int,
    max_depth: Optional[int],
) -> list[dict[str, str]]:
    """Select compatible references within each protein, then compare proteins.

    Discovery scores, inferred sequence-first labels and neighborhood evidence
    do not rank or veto these links. Context is attached after selection. The
    existing high/linked labels denote a unique qualifying winner, not a
    calibrated confidence probability; the composite link_score is left blank.
    """
    by_motif: dict[str, dict[str, list[RankedReference]]] = defaultdict(dict)
    for cid, pool in ranked_references.items():
        for ref in pool.values():
            if max_depth is None or ref.competition_rank <= max_depth:
                by_motif[ref.canonical_motif].setdefault(cid, []).append(ref)

    rows: list[dict[str, str]] = []
    for known in known_motifs:
        candidates: list[tuple[str, ReferenceEvidence, int]] = []
        excluded: set[str] = set()
        observed = canonicalize_iupac_orientation(known.motif_iupac)
        for candidate_id, references in by_motif.get(observed, {}).items():
            compatible: list[ReferenceEvidence] = []
            for ref in references:
                evidence = _reference_evidence(known, ref.hit, ref.reference)
                if evidence is None or evidence.relation.label != "exact":
                    continue
                if _reference_conflicts(evidence):
                    excluded.add("excluded_reference_metadata_conflict")
                    continue
                compatible.append(evidence)
            if compatible:
                # Reference IDs only make equivalent evidence display stable.
                # They never break a tie between candidate proteins.
                best = max(compatible, key=lambda e: (
                    _alignment_rank(e.hit), e.reference.protein_id,
                ))
                count = len({e.reference.reference_id for e in compatible})
                candidates.append((candidate_id, best, count))

        if not candidates:
            row = {key: "" for key in KNOWN_MOTIF_LINK_COLS}
            row.update(_empty_link_row(known))
            row["link_policy"] = "motif-aware"
            row["primary_candidate_ids_json"] = "[]"
            row["primary_candidate_count"] = "0"
            row["primary_set_truncated"] = "false"
            row["warnings"] = ";".join([
                "no_qualifying_complete_motif_match", *sorted(excluded),
            ])
            rows.append(row)
            continue

        candidates.sort(key=lambda item: item[0])
        candidates.sort(key=lambda item: _alignment_rank(item[1].hit), reverse=True)
        winning_rank = _alignment_rank(candidates[0][1].hit)
        primary_ids = sorted(item[0] for item in candidates
                             if _alignment_rank(item[1].hit) == winning_rank)
        primary_set = set(primary_ids)
        tied = len(primary_ids) > 1
        displayed_ids = {item[0] for item in candidates[:max_links_per_motif]}
        for rank, (candidate_id, evidence, count) in enumerate(
            candidates[:max_links_per_motif], start=1,
        ):
            type_m = _best_role_hit(type_iii_m_hits.get(candidate_id, []))
            partner = restriction_partners.get(candidate_id)
            warnings = sorted(excluded)
            if evidence.methylation_compatibility == "unknown":
                warnings.append("reference_methylation_not_compared")
            if evidence.mod_position_compatibility == "unknown":
                warnings.append("mod_position_not_compared")
            if type_m is not None and _sequence_quality(type_m) >= 0.55 and partner is None:
                warnings.append("type_iii_r_partner_not_found")
            pool = ranked_references[candidate_id]
            selected = pool[evidence.hit.target]
            if _closer_nonmatching_reference(selected, pool):
                warnings.append("closer_reference_has_different_motif")
            if tied and candidate_id in primary_set:
                warnings.append("top_candidates_tied")
            row = {key: "" for key in KNOWN_MOTIF_LINK_COLS}
            row.update({
                "known_motif_id": known.motif_id,
                "observed_motif_iupac": known.motif_iupac,
                "methylation": known.methylation,
                "mod_position": known.mod_position,
                "source": known.source,
                "candidate_id": candidate_id,
                "rank": str(rank),
                "link_state": ("ambiguous" if tied else "linked") if candidate_id in primary_set else "alternative",
                "link_confidence": "medium" if tied else "high",
                "link_policy": "motif-aware",
                "reference_competition_rank": str(selected.competition_rank),
                "reference_bits_gap": f"{selected.bits_gap:g}",
                "primary_candidate_ids_json": json.dumps(primary_ids),
                "primary_candidate_count": str(len(primary_ids)),
                "primary_set_truncated": str(not primary_set <= displayed_ids).lower(),
                "reference_id": evidence.reference.reference_id,
                "reference_target_id": evidence.hit.target,
                "reference_motif_iupac": evidence.reference.motif_iupac,
                "reference_methylation": evidence.reference.methylation,
                "reference_mod_position": evidence.reference.mod_position,
                "reference_methylation_source": evidence.reference.methylation_source,
                "reference_mod_position_source": evidence.reference.mod_position_source,
                "reference_metadata_match_state": evidence.reference.metadata_match_state,
                "methylation_compatibility": evidence.methylation_compatibility,
                "mod_position_compatibility": evidence.mod_position_compatibility,
                "reference_orientation": evidence.relation.reference_orientation,
                "motif_relation": evidence.relation.label,
                "motif_mismatches": "0",
                "reference_evalue": f"{evidence.hit.evalue:g}",
                "reference_bits": f"{evidence.hit.bits:g}",
                "reference_pident_pct": f"{evidence.hit.pident:g}",
                "reference_qcov_pct": f"{evidence.hit.qcov:g}",
                "reference_tcov_pct": f"{evidence.hit.tcov:g}",
                "supporting_reference_count": str(count),
                "type_iii_m_reference_id": type_m.target if type_m else "",
                "type_iii_m_pident_pct": f"{type_m.pident:g}" if type_m else "",
                "type_iii_m_qcov_pct": f"{type_m.qcov:g}" if type_m else "",
                "type_iii_m_tcov_pct": f"{type_m.tcov:g}" if type_m else "",
                "rm_partner_id": partner.gene_id if partner else "",
                "rm_partner_distance_bp": str(partner.distance_bp) if partner else "",
                "rm_partner_reference_id": partner.reference_id if partner else "",
                "warnings": ";".join(warnings),
            })
            rows.append(row)
    return rows


def _exact_candidate_reservations(
    *,
    known_motifs: list[KnownMotif],
    candidate_rows: dict[str, dict[str, str]],
    calls_by_id: dict[str, dict[str, str]],
    characterized_hits: dict[str, list[SearchHit]],
    reference_catalog: dict[str, ReferenceEntry],
) -> dict[str, str]:
    reservations: dict[str, str] = {}
    for candidate_id, candidate_row in candidate_rows.items():
        choices: list[tuple[float, str]] = []
        for known in known_motifs:
            evidences = _matching_reference_evidence(
                known,
                characterized_hits.get(candidate_id, []),
                reference_catalog,
            )
            call_evidence = _call_reference_evidence(
                known,
                candidate_id=candidate_id,
                call=calls_by_id.get(candidate_id, {}),
                reference_catalog=reference_catalog,
            )
            if call_evidence is not None:
                evidences.append(call_evidence)
            exact = [
                evidence for evidence in evidences
                if evidence.relation.mismatches == 0 and not _reference_conflicts(evidence)
                and not _modification_compatibility(
                    known, candidate_row=candidate_row,
                    call=calls_by_id.get(candidate_id, {}), reference=evidence.reference,
                )[1]
            ]
            if not exact:
                continue
            best = max(exact, key=lambda evidence: (evidence.strength, evidence.hit.bits))
            if (
                best.strength >= 0.65
                and best.hit.pident >= 50.0
                and best.hit.qcov >= 75.0
                and best.hit.tcov >= 60.0
            ):
                choices.append((best.strength, known.motif_id))
        if choices:
            reservations[candidate_id] = max(choices)[1]
    return reservations


def apply_known_motif_links(
    calls_by_id: dict[str, dict[str, str]],
    link_rows: list[dict[str, str]],
) -> None:
    """Reconcile high-confidence reverse links with sequence-first calls.

    High-confidence, non-ambiguous links become the primary assignment. A
    medium-confidence link remains a hint, preserving the distinction between
    experimental motif evidence and uncertain enzyme attribution.
    """

    top_rows = [row for row in link_rows if row.get("rank") == "1"]
    for link in top_rows:
        candidate_id = link.get("candidate_id", "")
        if not candidate_id or candidate_id not in calls_by_id:
            continue
        row = calls_by_id[candidate_id]
        known_motif = normalize_iupac(link.get("observed_motif_iupac", ""))
        if not known_motif:
            continue
        if link.get("link_state") == "linked" and link.get("link_confidence") == "high":
            current = normalize_iupac(row.get("motif_iupac", ""))
            if row.get("method") == "known_motif_reverse_link" and (
                current, row.get("methylation", ""), row.get("mod_position", "")
            ) != (known_motif, link.get("methylation", ""), link.get("mod_position", "")):
                _set_known_hint(row, link)
                _append_warning(row, "multiple_known_motifs_link_to_candidate")
                continue
            if current and motif_relation(current, known_motif) is None:
                if not normalize_iupac(row.get("related_motif_iupac", "")):
                    row["related_motif_iupac"] = current
                    row["related_methylation"] = row.get("methylation", "")
                    row["related_confidence"] = row.get("confidence", "")
                    row["related_method"] = row.get("method", "")
                    row["related_pident"] = row.get("hit_pident", "")
                    row["related_qcov"] = row.get("hit_qcov", "")
                    row["related_tcov"] = row.get("hit_tcov", "")
                _append_warning(row, "sequence_only_motif_replaced_by_known_motif")

            row["motif_iupac"] = known_motif
            if link.get("methylation", ""):
                row["methylation"] = link["methylation"]
                row["methylation_raw"] = ""
                row["methylation_source"] = "known_motif_input"
            elif current != known_motif:
                row["methylation"] = ""
                row["methylation_raw"] = ""
                row["methylation_source"] = ""
            row["mod_position"] = link.get("mod_position", "")
            row["mod_position_source"] = (
                "known_motif_input" if row["mod_position"] else "known_motif_input_unknown"
            )
            row["confidence"] = "high"
            row["method"] = "known_motif_reverse_link"
            row["hit_id"] = link.get("reference_id", "")
            row["hit_evalue"] = link.get("reference_evalue", "")
            row["hit_bits"] = link.get("reference_bits", "")
            row["hit_pident"] = link.get("reference_pident_pct", "")
            row["hit_qcov"] = link.get("reference_qcov_pct", "")
            row["hit_tcov"] = link.get("reference_tcov_pct", "")
            for warning in link.get("warnings", "").split(";"):
                if warning:
                    _append_warning(row, warning)
            continue

        if link.get("link_state") in {"candidate", "ambiguous"}:
            _set_known_hint(row, link)
            current = normalize_iupac(row.get("motif_iupac", ""))
            if current and motif_relation(current, known_motif) is None:
                _append_warning(row, "known_motif_candidate_conflict")


def _set_known_hint(row: dict[str, str], link: dict[str, str]) -> None:
    known_motif = normalize_iupac(link.get("observed_motif_iupac", ""))
    if not known_motif:
        return
    current_hint = normalize_iupac(row.get("hint_motif_iupac", ""))
    if current_hint and motif_relation(current_hint, known_motif) is None:
        _append_warning(row, "known_motif_hint_competes_with_existing_hint")
        return
    row["hint_motif_iupac"] = known_motif
    row["hint_methylation"] = normalize_methylation(link.get("methylation", ""))
    row["hint_confidence"] = link.get("link_confidence", "") or "medium"
    row["hint_method"] = "known_motif_reverse_link_candidate"
    row["hint_hit_id"] = link.get("reference_id", "")
    row["hint_evalue"] = link.get("reference_evalue", "")
    row["hint_bits"] = link.get("reference_bits", "")
    row["hint_pident"] = link.get("reference_pident_pct", "")
    row["hint_qcov"] = link.get("reference_qcov_pct", "")
    row["hint_tcov"] = link.get("reference_tcov_pct", "")
    for warning in link.get("warnings", "").split(";"):
        if warning:
            _append_warning(row, warning)


def _matching_reference_evidence(
    known: KnownMotif,
    hits: list[SearchHit],
    catalog: dict[str, ReferenceEntry],
) -> list[ReferenceEvidence]:
    evidences: list[ReferenceEvidence] = []
    for hit in hits:
        if not _passes_link_alignment(hit, "evidence-weighted"):
            continue
        reference = catalog.get(hit.target)
        if reference is None or not reference.motif_iupac:
            continue
        evidence = _reference_evidence(known, hit, reference)
        if evidence is not None:
            evidences.append(evidence)
    return evidences


def _call_reference_evidence(
    known: KnownMotif,
    *,
    candidate_id: str,
    call: dict[str, str],
    reference_catalog: dict[str, ReferenceEntry],
) -> Optional[ReferenceEvidence]:
    call_motif = normalize_iupac(call.get("motif_iupac", ""))
    hit = SearchHit(
        query=candidate_id,
        target=call.get("hit_id", "") or "sequence_first_call",
        evalue=_float(call.get("hit_evalue", ""), default=1.0),
        bits=_float(call.get("hit_bits", "")),
        pident=_float(call.get("hit_pident", "")),
        qcov=_float(call.get("hit_qcov", "")),
        tcov=_float(call.get("hit_tcov", "")),
    )
    if hit.pident < 25.0 or hit.qcov < 40.0 or hit.tcov < 35.0:
        return None
    # Prefer the characterized record when the sequence-first hit names the
    # same reference; a conflicting/empty fallback must not bypass its metadata.
    reference = reference_catalog.get(hit.target) or ReferenceEntry(
        protein_id=hit.target,
        reference_id=call.get("hit_id", "") or "sequence_first_call",
        motif_iupac=call_motif,
        methylation=normalize_methylation(call.get("methylation", "")),
        mod_position=_reference_position(call),
        methylation_source=call.get("methylation_source", ""),
        mod_position_source=call.get("mod_position_source", ""),
        methylation_conflict=call.get("methylation_conflict", ""),
        mod_position_conflict=call.get("mod_position_conflict", ""),
    )
    return _reference_evidence(known, hit, reference)


def _reference_position(row: dict[str, str]) -> str:
    if row.get("methylation_conflict") or row.get("mod_position_conflict"):
        return ""
    if row.get("mod_position_source") == "known_motif_input_unknown":
        return ""
    if row.get("mod_position", "").strip():
        return row["mod_position"].strip()
    position = methylation_position(row.get("methylation_raw", "") or row.get("methylation", ""))
    return str(position) if position is not None else ""


def _position_matches_chemistry(motif: str, position: str, methylation: str) -> bool:
    if not position:
        return True
    if not position.isdigit() or not 1 <= int(position) <= len(motif):
        return False
    labels = methylation_labels(methylation)
    expected = {"A" if label == "m6A" else "C" for label in labels}
    return not expected or bool(expected & IUPAC_TO_BASES[motif[int(position) - 1]])


def _position_compatibility(observed: str, reference: str, relation: MotifRelation) -> str:
    if not observed or not reference:
        return "unknown"
    if not observed.isdigit() or not reference.isdigit():
        return "invalid"
    if relation.reference_orientation != "forward":
        # RC maps p to L+1-p AND changes the modified strand. Without an
        # explicit complementary-strand reference, these are different events.
        return "opposite_strand"
    return "compatible" if int(observed) == int(reference) + relation.reference_offset else "conflict"


def _reference_evidence(
    known: KnownMotif, hit: SearchHit, reference: ReferenceEntry,
) -> Optional[ReferenceEvidence]:
    relation = motif_relation(
        known.motif_iupac, reference.motif_iupac,
        observed_position=known.mod_position, reference_position=reference.mod_position,
    )
    if relation is None:
        return None
    known_labels = methylation_labels(known.methylation)
    reference_labels = methylation_labels(reference.methylation)
    chemistry = (
        "unknown" if not known_labels or not reference_labels
        else "compatible" if known_labels & reference_labels else "conflict"
    )
    position = _position_compatibility(known.mod_position, reference.mod_position, relation)
    if not _position_matches_chemistry(reference.motif_iupac, reference.mod_position, reference.methylation):
        position = "invalid"
    return ReferenceEvidence(
        hit=hit, reference=reference, relation=relation,
        strength=_sequence_quality(hit) * relation.weight,
        methylation_compatibility=chemistry, mod_position_compatibility=position,
    )


def _reference_conflicts(evidence: ReferenceEvidence) -> bool:
    return (
        bool(evidence.reference.methylation_conflict or evidence.reference.mod_position_conflict)
        or evidence.methylation_compatibility == "conflict"
        or evidence.mod_position_compatibility in {"conflict", "opposite_strand", "invalid"}
    )


def _restriction_partners(
    *,
    candidate_rows: dict[str, dict[str, str]],
    coords: dict[str, GeneCoord],
    type_iii_r_hits: dict[str, list[SearchHit]],
    window_bp: int,
) -> dict[str, RestrictionPartner]:
    role_hits: dict[str, SearchHit] = {}
    for gene_id, hits in type_iii_r_hits.items():
        best = _best_role_hit(hits, restriction=True)
        if best is not None:
            role_hits[gene_id] = best

    partners: dict[str, RestrictionPartner] = {}
    for candidate_id, row in candidate_rows.items():
        candidate_coord = coords.get(candidate_id) or _coord_from_candidate_row(row)
        if candidate_coord is None:
            continue
        nearby: list[RestrictionPartner] = []
        for gene_id, hit in role_hits.items():
            if gene_id == candidate_id:
                continue
            gene_coord = coords.get(gene_id)
            if gene_coord is None or gene_coord.contig != candidate_coord.contig:
                continue
            distance = gene_distance(candidate_coord, gene_coord)
            if distance > window_bp:
                continue
            if distance <= 500:
                context_score = 1.0
            elif distance <= 2_000:
                context_score = 0.8
            else:
                context_score = 0.6
            nearby.append(
                RestrictionPartner(
                    gene_id=gene_id,
                    distance_bp=distance,
                    reference_id=hit.target,
                    context_score=context_score,
                )
            )
        if nearby:
            partners[candidate_id] = min(
                nearby,
                key=lambda item: (item.distance_bp, -item.context_score, item.gene_id),
            )
    return partners


def _best_role_hit(
    hits: list[SearchHit], *, restriction: bool = False
) -> Optional[SearchHit]:
    passing: list[SearchHit] = []
    for hit in hits:
        if restriction:
            ok = (
                hit.evalue <= 1e-20
                and hit.pident >= 35.0
                and hit.qcov >= 65.0
                and hit.tcov >= 35.0
            )
        else:
            ok = (
                hit.evalue <= 1e-10
                and hit.pident >= 25.0
                and hit.qcov >= 60.0
                and hit.tcov >= 35.0
            )
        if ok:
            passing.append(hit)
    if not passing:
        return None
    return max(passing, key=lambda hit: (_sequence_quality(hit), hit.bits))


def _link_confidence(
    *,
    score: float,
    evidence: ReferenceEvidence,
    partner: Optional[RestrictionPartner],
    metadata_conflict: bool = False,
) -> str:
    hit = evidence.hit
    non_mismatch = evidence.relation.mismatches == 0
    strong_sequence = hit.pident >= 50.0 and hit.qcov >= 75.0 and hit.tcov >= 60.0
    # A moderate Type III M match can become high confidence only when the
    # independently identified R partner supports the same genomic locus.
    high_guard = hit.pident >= 80.0 or partner is not None
    if score >= 0.78 and non_mismatch and strong_sequence and high_guard and not metadata_conflict:
        return "high"
    if score >= 0.43 and hit.pident >= 30.0 and hit.qcov >= 65.0:
        return "medium"
    if score >= 0.28:
        return "low"
    return ""


def _closer_nonmatching_reference(
    chosen: RankedReference, pool: dict[str, RankedReference],
) -> bool:
    return any(ref.hit.bits > chosen.hit.bits and ref.canonical_motif != chosen.canonical_motif
               for ref in pool.values())


def _modification_compatibility(
    known: KnownMotif,
    *,
    candidate_row: dict[str, str],
    call: dict[str, str],
    reference: ReferenceEntry,
) -> tuple[float, str]:
    known_labels = methylation_labels(known.methylation)
    if not known_labels:
        return 0.5, ""
    evidence_labels = [
        methylation_labels(reference.methylation),
        methylation_labels(call.get("methylation", "")),
        methylation_labels(candidate_row.get("methylation_hint", "")),
    ]
    available = [labels for labels in evidence_labels if labels]
    if not available:
        return 0.5, ""
    if any(not (known_labels & labels) for labels in available):
        return 0.0, "methylation_type_conflict"
    return 1.0, ""


def _load_reference_catalog(
    fasta_path: Path, *, map_tsv: Optional[Path]
) -> dict[str, ReferenceEntry]:
    catalog: dict[str, ReferenceEntry] = {}
    if map_tsv is not None and map_tsv.is_file():
        for row in _read_tsv(map_tsv):
            protein_id = row.get("protein_id", "").strip()
            motif = normalize_iupac(row.get("motif_iupac", ""))
            if not protein_id or not motif:
                continue
            catalog[protein_id] = ReferenceEntry(
                protein_id=protein_id,
                reference_id=(
                    row.get("reference_id", "").strip()
                    or row.get("enzyme_id", "").strip()
                    or protein_id
                ),
                motif_iupac=motif,
                methylation="" if row.get("methylation_conflict") else normalize_methylation(
                    row.get("methylation", "") or row.get("methylation_raw", "")
                ),
                mod_position=_reference_position(row),
                methylation_source=row.get("methylation_source", ""),
                mod_position_source=row.get("mod_position_source", ""),
                methylation_conflict=row.get("methylation_conflict", ""),
                mod_position_conflict=row.get("mod_position_conflict", ""),
                metadata_match_state=row.get("metadata_match_state", ""),
            )

    with fasta_path.open(errors="ignore") as handle:
        for raw in handle:
            if not raw.startswith(">"):
                continue
            header = raw[1:].strip()
            protein_id = header.split()[0] if header else ""
            if not protein_id or protein_id in catalog:
                continue
            if "enztype:" in header.lower() and "methyltransferase" not in header.lower():
                continue
            motif = _motif_from_reference_header(header)
            if not motif:
                continue
            reference_match = re.search(r"(?:^|\s)REBASE:([^\s;]+)", header)
            reference_id = reference_match.group(1) if reference_match else protein_id
            catalog[protein_id] = ReferenceEntry(
                protein_id=protein_id,
                reference_id=reference_id,
                motif_iupac=motif,
                methylation="",
            )
    for reference in tuple(catalog.values()):
        catalog.setdefault(reference.reference_id, reference)
    return catalog


def _motif_from_reference_header(header: str) -> str:
    for pattern in (
        r"(?:^|\s)motif=([^\s;]+)",
        r"(?:^|\s)RecSeq:([^\s;]+)",
        r"(?:^|\s)recognition_sequence=([^\s;]+)",
    ):
        match = re.search(pattern, header, flags=re.IGNORECASE)
        if match:
            motif = normalize_iupac(match.group(1))
            if motif:
                return motif
    return ""


def _load_search_hits(path: Path) -> dict[str, list[SearchHit]]:
    rows = _read_tsv(path)
    hits: dict[str, list[SearchHit]] = {}
    for row_no, row in enumerate(rows, start=2):
        query = row.get("query", "").strip()
        target = row.get("target", "").strip()
        if not query or not target:
            continue
        try:
            hit = SearchHit(
                query=query,
                target=target,
                evalue=float(row.get("evalue", "")),
                bits=float(row.get("bits", "")),
                pident=float(row.get("pident", "")),
                qcov=float(row.get("qcov", "")),
                tcov=float(row.get("tcov", "")),
            )
        except ValueError as exc:
            raise MtaseMotifError(
                f"Malformed protein-search TSV at {path}:{row_no}: invalid numeric field"
            ) from exc
        hits.setdefault(query, []).append(hit)
    for query_hits in hits.values():
        query_hits.sort(key=lambda hit: (hit.evalue, -hit.bits))
    return hits


def _read_tsv(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        raise MtaseMotifError(f"Missing TSV: {path}")
    try:
        with path.open("r", encoding="utf-8-sig", newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            if reader.fieldnames is None:
                raise MtaseMotifError(f"Malformed TSV with no header: {path}")
            return [
                {str(key): (value or "") for key, value in row.items()}
                for row in reader
                if any((value or "").strip() for value in row.values())
            ]
    except UnicodeDecodeError as exc:
        raise MtaseMotifError(f"TSV is not UTF-8 text: {path}") from exc


def _coord_from_candidate_row(row: dict[str, str]) -> Optional[GeneCoord]:
    contig = row.get("contig", "").strip()
    try:
        start = int(row.get("start_1based", "") or row.get("start", ""))
        end = int(row.get("end_1based", "") or row.get("end", ""))
    except ValueError:
        return None
    if not contig or start < 1 or end < start:
        return None
    return GeneCoord(contig=contig, start=start, end=end, strand=row.get("strand", ""))


def _iupac_incompatibilities(left: str, right: str) -> int:
    return sum(
        1
        for a, b in zip(left, right)
        if not (IUPAC_TO_BASES[a] & IUPAC_TO_BASES[b])
    )


def _sequence_quality(hit: Optional[SearchHit]) -> float:
    if hit is None:
        return 0.0
    return _clamp01(
        0.45 * _clamp01(hit.pident / 100.0)
        + 0.30 * _clamp01(hit.qcov / 100.0)
        + 0.25 * _clamp01(hit.tcov / 100.0)
    )


def _empty_link_row(known: KnownMotif) -> dict[str, str]:
    return {
        **dict.fromkeys(KNOWN_MOTIF_LINK_COLS, ""),
        "known_motif_id": known.motif_id,
        "observed_motif_iupac": known.motif_iupac,
        "methylation": known.methylation,
        "mod_position": known.mod_position,
        "source": known.source,
        "rank": "1",
        "link_state": "unresolved",
        "link_policy": "evidence-weighted",
        "warnings": "no_compatible_reference_hit",
    }


def _append_warning(row: dict[str, str], warning: str) -> None:
    values = [value for value in row.get("degraded_features", "").split(";") if value]
    if warning not in values:
        values.append(warning)
    row["degraded_features"] = ";".join(values)


def _float(value: str, *, default: float = 0.0) -> float:
    try:
        return float(value)
    except (TypeError, ValueError):
        return default


def _clamp01(value: float) -> float:
    return max(0.0, min(1.0, value))


def _confidence_rank(value: str) -> int:
    return {"high": 3, "medium": 2, "low": 1}.get(value, 0)
