from __future__ import annotations

import logging
import os
import shutil
import subprocess
import tempfile
from dataclasses import dataclass
from pathlib import Path
from typing import Optional

from mtase_motif.config import DEFAULT_KNOWN_MOTIF_POLICY, MOTIF_THRESHOLD_PROFILES
from mtase_motif.methylation import methylation_labels, normalize_methylation
from mtase_motif.methylation_support import (
    MethylationSupport,
    SupportKey,
    build_support_index,
    choose_candidate_rescue_support,
    load_methylation_support,
    update_confidence_from_methylation_support,
    validate_motif_support,
    validation_fields,
)
from mtase_motif.motif_linking import (
    apply_known_motif_links,
    reverse_link_known_motifs,
)
from mtase_motif.motifs import (
    canonicalize_iupac_orientation,
    is_informative_iupac,
    normalize_iupac,
    write_meme_pwm,
)
from mtase_motif.result_schema import (
    MOTIF_RESULT_DERIVED_COLS,
    MOTIF_SEMANTIC_COLS,
    candidate_field,
    derive_motif_semantics,
    write_tsv,
)
from mtase_motif.util import MtaseMotifError


CALL_COLS = [
    "candidate_id",
    "hit_id",
    "hit_evalue",
    "hit_bits",
    "hit_pident",
    "hit_qcov",
    "hit_tcov",
    "motif_iupac",
    "methylation",
    "methylation_raw",
    "methylation_source",
    "methylation_conflict",
    *MOTIF_SEMANTIC_COLS,
    "confidence",
    "method",
    "related_candidate_id",
    "related_motif_iupac",
    "related_methylation",
    "related_confidence",
    "related_method",
    "related_pident",
    "related_qcov",
    "related_tcov",
    "transfer_source_id",
    "transfer_source_evalue",
    "transfer_source_bits",
    "transfer_source_pident",
    "transfer_source_qcov",
    "transfer_source_tcov",
    "hint_motif_iupac",
    "hint_methylation",
    "hint_confidence",
    "hint_method",
    "hint_hit_id",
    "hint_evalue",
    "hint_bits",
    "hint_pident",
    "hint_qcov",
    "hint_tcov",
    "degraded_features",
    *MOTIF_RESULT_DERIVED_COLS,
]

ASSIGNMENT_COLS = [
    "candidate_id",
    "assignment_state",
    "assignment_role",
    "assignment_rank",
    "motif_iupac",
    "motif_canonical_iupac",
    "motif_reverse_complement_iupac",
    "motif_class",
    "methylation",
    "mod_position",
    "mod_position_source",
    "methylation_raw",
    "methylation_source",
    "methylation_conflict",
    "methylation_conflict_detail",
    "motif_confidence",
    "assignment_method",
    "reference_id",
    "reference_evalue",
    "reference_bits",
    "reference_pident_pct",
    "reference_qcov_pct",
    "reference_tcov_pct",
    "source_candidate_id",
    "transfer_source_id",
    "warnings",
]


log = logging.getLogger(__name__)
_WARNED_FEATURES: set[str] = set()
DEFAULT_THRESHOLDS = MOTIF_THRESHOLD_PROFILES["balanced"]
TYPE_I_PRIMARY_MIN_PIDENT = 99.9
TYPE_I_PRIMARY_MIN_QCOV = 99.0
TYPE_I_PRIMARY_MIN_TCOV = 99.0


@dataclass(frozen=True)
class Hit:
    target: str
    evalue: float
    bits: float
    pident: float
    qcov: float
    tcov: float


@dataclass(frozen=True)
class EnzymeMotifEntry:
    enzyme_id: str
    motif_iupac: str
    methylation: str
    methylation_raw: str = ""
    methylation_source: str = ""
    methylation_conflict: str = ""


@dataclass(frozen=True)
class ProteinMapEntry:
    protein_id: str
    enzyme_id: str
    matched_name: str
    motif_iupac: str
    methylation: str
    mapping_method: str
    methylation_raw: str = ""
    methylation_source: str = ""
    methylation_conflict: str = ""


@dataclass(frozen=True)
class RebaseClusterEntry:
    protein_id: str
    cluster_id: str
    representative_id: str
    cluster_size: int
    motif_iupac: str
    methylation: str
    confidence: str
    label_method: str
    best_subject_id: str
    best_evalue: Optional[float]
    best_bits: Optional[float]
    best_pident: Optional[float]
    best_qcov: Optional[float]
    best_tcov: Optional[float]
    support_count: int


@dataclass(frozen=True)
class ResolvedHit:
    hit: Hit
    motif_iupac: str
    methylation: str
    method: str
    methylation_raw: str = ""
    methylation_source: str = ""
    methylation_conflict: str = ""


@dataclass(frozen=True)
class SubjectHit:
    subject_id: str
    evalue: float
    bits: float
    pident: float
    qcov: float
    tcov: float


@dataclass(frozen=True)
class RebaseFamilyRescue:
    source_hit: Hit
    mapped_subject_id: str
    motif_iupac: str
    methylation: str
    evalue: float
    bits: float
    pident: float
    qcov: float
    tcov: float


@dataclass(frozen=True)
class RebaseClusterRescue:
    source_hit: Hit
    entry: RebaseClusterEntry


@dataclass(frozen=True)
class RebaseHint:
    source_hit: Hit
    mapped_subject_id: str
    motif_iupac: str
    methylation: str
    evalue: float
    bits: float
    pident: float
    qcov: float
    tcov: float


@dataclass(frozen=True)
class CandidateFamilyHit:
    candidate_id: str
    motif_iupac: str
    methylation: str
    confidence: str
    method: str
    pident: float
    qcov: float
    tcov: float
    evalue: float
    bits: float


@dataclass(frozen=True)
class TypeISpecificityMotif:
    specificity_candidate_id: str
    resolved: ResolvedHit
    confidence: str


def motif_equivalence_key(motif_iupac: str, methylation: str) -> tuple[str, str]:
    return (
        canonicalize_iupac_orientation(normalize_iupac(motif_iupac)),
        normalize_methylation(methylation),
    )


def is_redundant_submotif(
    motif_iupac: str,
    methylation: str,
    reference_motif_iupac: str,
    reference_methylation: str,
) -> bool:
    motif_norm, motif_methylation = motif_equivalence_key(motif_iupac, methylation)
    reference_norm, reference_methylation_norm = motif_equivalence_key(
        reference_motif_iupac, reference_methylation
    )
    if not motif_norm or not reference_norm or motif_methylation != reference_methylation_norm:
        return False
    if motif_norm == reference_norm:
        return True
    return len(motif_norm) < len(reference_norm) and motif_norm in reference_norm


@dataclass(frozen=True)
class PairwiseHit:
    query_id: str
    subject_id: str
    evalue: float
    bits: float
    pident: float
    qcov: float
    tcov: float


def infer_motifs(
    *,
    candidates_tsv: Path,
    search_tsv: Path,
    enzymes_tsv: Path,
    out_calls: Path,
    assignment_out: Optional[Path] = None,
    candidate_id: str = "",
    consensus_out: Optional[Path] = None,
    pwm_out: Optional[Path] = None,
    candidate_proteins: Optional[Path] = None,
    artifacts_dir: Optional[Path] = None,
    locus_search_tsv: Optional[Path] = None,
    protein_map_tsv: Optional[Path] = None,
    cluster_labels_tsv: Optional[Path] = None,
    rebase_proteins: Optional[Path] = None,
    rebase_motif_proteins: Optional[Path] = None,
    methylation_support_tsv: Optional[Path] = None,
    methylation_rescue_unresolved: bool = False,
    known_motifs_tsv: Optional[Path] = None,
    known_motif_policy: str = DEFAULT_KNOWN_MOTIF_POLICY,
    known_motif_max_depth: Optional[int] = None,
    known_motif_links_out: Optional[Path] = None,
    characterized_search_tsv: Optional[Path] = None,
    characterized_proteins_faa: Optional[Path] = None,
    characterized_map_tsv: Optional[Path] = None,
    type_iii_m_search_tsv: Optional[Path] = None,
    type_iii_r_search_tsv: Optional[Path] = None,
    gff_path: Optional[Path] = None,
    max_evalue: float = DEFAULT_THRESHOLDS.max_evalue,
    min_pident: float = DEFAULT_THRESHOLDS.min_pident,
    min_qcov: float = DEFAULT_THRESHOLDS.min_qcov,
    min_tcov: float = DEFAULT_THRESHOLDS.min_tcov,
    related_min_pident: float = DEFAULT_THRESHOLDS.related_min_pident,
    related_min_qcov: float = DEFAULT_THRESHOLDS.related_min_qcov,
    related_min_tcov: float = DEFAULT_THRESHOLDS.related_min_tcov,
    family_transfer_max_evalue: float = DEFAULT_THRESHOLDS.family_transfer_max_evalue,
    family_transfer_min_pident: float = DEFAULT_THRESHOLDS.family_transfer_min_pident,
    family_transfer_min_qcov: float = DEFAULT_THRESHOLDS.family_transfer_min_qcov,
    family_transfer_min_tcov: float = DEFAULT_THRESHOLDS.family_transfer_min_tcov,
    family_transfer_min_support: int = DEFAULT_THRESHOLDS.family_transfer_min_support,
    family_hint_max_evalue: float = DEFAULT_THRESHOLDS.family_hint_max_evalue,
    family_hint_min_bits: float = DEFAULT_THRESHOLDS.family_hint_min_bits,
    family_hint_min_pident: float = DEFAULT_THRESHOLDS.family_hint_min_pident,
    family_hint_min_qcov: float = DEFAULT_THRESHOLDS.family_hint_min_qcov,
    family_hint_min_tcov: float = DEFAULT_THRESHOLDS.family_hint_min_tcov,
) -> list[dict[str, str]]:
    candidate_mode = bool(candidate_id)
    if candidate_mode and (consensus_out is None or pwm_out is None):
        raise MtaseMotifError("candidate mode requires both consensus_out and pwm_out")
    out_calls.parent.mkdir(parents=True, exist_ok=True)
    candidate_rows = load_candidate_rows(candidates_tsv)
    all_candidate_ids = list(candidate_rows)
    if candidate_mode and candidate_id not in candidate_rows:
        raise MtaseMotifError(
            f"candidate_id {candidate_id!r} was not found in {candidates_tsv}"
        )
    target_candidate_ids = [candidate_id] if candidate_mode else all_candidate_ids
    blastp = shutil.which("blastp")
    related_transfer_possible = (
        candidate_proteins is not None and blastp is not None and len(all_candidate_ids) > 1
    )
    analysis_candidate_ids = all_candidate_ids if (not candidate_mode or related_transfer_possible) else target_candidate_ids

    hits_by_query = load_hits(search_tsv, selected_queries=set(analysis_candidate_ids))
    type_i_specificity_ids = type_i_specificity_partner_ids_for_rows(
        candidate_rows,
        candidate_ids=analysis_candidate_ids,
    )
    locus_hits_by_query = (
        load_hits(locus_search_tsv, selected_queries=type_i_specificity_ids)
        if locus_search_tsv is not None and type_i_specificity_ids
        else {}
    )
    enzyme_to_motif = load_enzyme_motifs(enzymes_tsv)
    protein_to_motif = load_rebase_protein_map(protein_map_tsv)
    rebase_cluster_labels = load_rebase_cluster_labels(cluster_labels_tsv)
    rebase_target_ids = {
        hit.target
        for current_candidate_id in analysis_candidate_ids
        for hit in hits_by_query.get(current_candidate_id, [])
    }
    rebase_target_sequences = load_selected_fasta_sequences(rebase_proteins, rebase_target_ids)
    candidate_sequences = load_fasta_sequences(
        candidate_proteins,
        selected_ids=None if related_transfer_possible or not candidate_mode else set(target_candidate_ids),
    )
    methylation_support = build_support_index(load_methylation_support(methylation_support_tsv))
    methylation_support_provided = methylation_support_tsv is not None

    results_by_id: dict[str, dict[str, str]] = {}
    for current_candidate_id in analysis_candidate_ids:
        row = build_candidate_call(
            current_candidate_id,
            candidate_row=candidate_rows.get(current_candidate_id, {}),
            hits_by_query=hits_by_query,
            locus_hits_by_query=locus_hits_by_query,
            enzyme_to_motif=enzyme_to_motif,
            protein_to_motif=protein_to_motif,
            rebase_cluster_labels=rebase_cluster_labels,
            rebase_target_sequences=rebase_target_sequences,
            rebase_motif_proteins=rebase_motif_proteins,
            blastp_exe=blastp,
            max_evalue=max_evalue,
            min_pident=min_pident,
            min_qcov=min_qcov,
            min_tcov=min_tcov,
            family_transfer_max_evalue=family_transfer_max_evalue,
            family_transfer_min_pident=family_transfer_min_pident,
            family_transfer_min_qcov=family_transfer_min_qcov,
            family_transfer_min_tcov=family_transfer_min_tcov,
            family_transfer_min_support=family_transfer_min_support,
            family_hint_max_evalue=family_hint_max_evalue,
            family_hint_min_bits=family_hint_min_bits,
            family_hint_min_pident=family_hint_min_pident,
            family_hint_min_qcov=family_hint_min_qcov,
            family_hint_min_tcov=family_hint_min_tcov,
        )
        results_by_id[current_candidate_id] = row

    annotate_related_candidate_calls(
        results_by_id,
        candidate_sequences,
        blastp_exe=blastp,
        target_ids=set(target_candidate_ids),
        min_pident=related_min_pident,
        min_qcov=related_min_qcov,
        min_tcov=related_min_tcov,
    )
    promote_related_candidate_calls(
        results_by_id,
        candidate_rows=candidate_rows,
        target_ids=set(target_candidate_ids),
    )

    if known_motifs_tsv is not None:
        required_paths = {
            "known_motif_links_out": known_motif_links_out,
            "characterized_search_tsv": characterized_search_tsv,
            "characterized_proteins_faa": characterized_proteins_faa,
        }
        missing = [name for name, path in required_paths.items() if path is None]
        if missing:
            raise MtaseMotifError(
                "Known-motif reverse linking is missing required input(s): "
                + ", ".join(missing)
            )
        assert known_motif_links_out is not None
        assert characterized_search_tsv is not None
        assert characterized_proteins_faa is not None
        known_link_rows = reverse_link_known_motifs(
            policy=known_motif_policy,
            max_depth=known_motif_max_depth,
            known_motifs_tsv=known_motifs_tsv,
            candidates_tsv=candidates_tsv,
            calls_by_id=results_by_id,
            characterized_search_tsv=characterized_search_tsv,
            characterized_proteins_faa=characterized_proteins_faa,
            characterized_map_tsv=characterized_map_tsv,
            type_iii_m_search_tsv=type_iii_m_search_tsv,
            type_iii_r_search_tsv=type_iii_r_search_tsv,
            gff_path=gff_path,
            out_tsv=known_motif_links_out,
        )
        apply_known_motif_links(results_by_id, known_link_rows)

    if candidate_mode and candidate_proteins is not None and blastp is None and len(all_candidate_ids) > 1:
        row = results_by_id.get(candidate_id)
        if row is not None and not normalize_iupac(row.get("motif_iupac", "")):
            _append_degraded_feature(
                row, "candidate_homology_transfer_skipped_blastp_missing"
            )
            _log_warning_once(
                "candidate_related_blastp_missing",
                "blastp not found in PATH; skipping related-candidate motif transfer. "
                "Install BLAST+ to enable candidate-to-candidate rescue.",
            )

    results = [results_by_id[cid] for cid in target_candidate_ids if cid in results_by_id]
    for row in results:
        if methylation_rescue_unresolved:
            rescue_unresolved_from_methylation_support(row, methylation_support)
        apply_methylation_support(
            row,
            methylation_support,
            support_provided=methylation_support_provided,
        )
        finalize_call_row(row)
        apply_architecture_agreement(
            row, candidate_rows.get(row.get("candidate_id", ""), {}),
            adjust_confidence=not (
                known_motif_policy == "motif-aware"
                and row.get("method") == "known_motif_reverse_link"
            ),
        )
    write_call_rows(out_calls, results)
    if assignment_out is not None:
        write_assignment_rows(assignment_out, results)

    if candidate_mode:
        if results:
            write_candidate_outputs(
                candidate_id,
                results[0],
                consensus_out,
                pwm_out,
            )
        else:
            write_empty_outputs(candidate_id, consensus_out, pwm_out)
    else:
        out_dir = artifacts_dir or out_calls.parent
        for row in results:
            current_candidate_id = row["candidate_id"]
            candidate_dir = out_dir / current_candidate_id / "motif"
            write_candidate_outputs(
                current_candidate_id,
                row,
                candidate_dir / "consensus.txt",
                candidate_dir / "pwm.meme",
            )
    return results


def build_candidate_call(
    candidate_id: str,
    *,
    candidate_row: dict[str, str],
    hits_by_query: dict[str, list[Hit]],
    locus_hits_by_query: dict[str, list[Hit]],
    enzyme_to_motif: dict[str, EnzymeMotifEntry],
    protein_to_motif: dict[str, ProteinMapEntry],
    rebase_cluster_labels: dict[str, RebaseClusterEntry],
    rebase_target_sequences: dict[str, str],
    rebase_motif_proteins: Optional[Path],
    blastp_exe: Optional[str],
    max_evalue: float,
    min_pident: float,
    min_qcov: float,
    min_tcov: float,
    family_transfer_max_evalue: float,
    family_transfer_min_pident: float,
    family_transfer_min_qcov: float,
    family_transfer_min_tcov: float,
    family_transfer_min_support: int,
    family_hint_max_evalue: float,
    family_hint_min_bits: float,
    family_hint_min_pident: float,
    family_hint_min_qcov: float,
    family_hint_min_tcov: float,
) -> dict[str, str]:
    method = "no_motif"
    confidence = ""
    degraded_features: list[str] = []

    passing_hits = choose_passing_hits(
        hits_by_query.get(candidate_id, []),
        max_evalue=max_evalue,
        min_pident=min_pident,
        min_qcov=min_qcov,
        min_tcov=min_tcov,
    )
    can_attempt_rebase_family_search = _can_attempt_rebase_family_search(
        passing_hits,
        enzyme_to_motif=enzyme_to_motif,
        protein_to_motif=protein_to_motif,
        rebase_target_sequences=rebase_target_sequences,
        rebase_motif_proteins=rebase_motif_proteins,
    )
    hit = passing_hits[0] if passing_hits else None
    hit_id = hit.target if hit else ""
    hit_evalue = f"{hit.evalue:g}" if hit else ""
    hit_bits = f"{hit.bits:g}" if hit else ""
    hit_pident = f"{hit.pident:g}" if hit else ""
    hit_qcov = f"{hit.qcov:g}" if hit else ""
    hit_tcov = f"{hit.tcov:g}" if hit else ""
    transfer_source_id = ""
    transfer_source_evalue = ""
    transfer_source_bits = ""
    transfer_source_pident = ""
    transfer_source_qcov = ""
    transfer_source_tcov = ""
    hint_motif_iupac = ""
    hint_methylation = ""
    hint_confidence = ""
    hint_method = ""
    hint_hit_id = ""
    hint_evalue = ""
    hint_bits = ""
    hint_pident = ""
    hint_qcov = ""
    hint_tcov = ""
    motif_iupac = ""
    methylation = ""
    methylation_raw = ""
    methylation_source = ""
    methylation_conflict = ""

    def set_primary_methylation_metadata(resolved: ResolvedHit) -> None:
        nonlocal methylation_raw, methylation_source, methylation_conflict
        methylation_raw = resolved.methylation_raw
        methylation_source = resolved.methylation_source
        methylation_conflict = resolved.methylation_conflict

    def defer_type_i_rebase_motif(resolved: ResolvedHit) -> None:
        nonlocal method, hint_motif_iupac, hint_methylation, hint_confidence, hint_method
        nonlocal hint_hit_id, hint_evalue, hint_bits, hint_pident, hint_qcov, hint_tcov
        method = "rebase_type_i_homology_ambiguous"
        hint_motif_iupac = resolved.motif_iupac
        hint_methylation = normalize_methylation(resolved.methylation)
        hint_confidence = _lower_confidence(confidence_label(resolved.hit))
        hint_method = "rebase_type_i_homology_hint"
        hint_hit_id = resolved.hit.target
        hint_evalue = f"{resolved.hit.evalue:g}"
        hint_bits = f"{resolved.hit.bits:g}"
        hint_pident = f"{resolved.hit.pident:g}"
        hint_qcov = f"{resolved.hit.qcov:g}"
        hint_tcov = f"{resolved.hit.tcov:g}"
        degraded_features.append("type_i_rebase_motif_ambiguous")

    def preserve_primary_as_type_i_hint() -> None:
        nonlocal hint_motif_iupac, hint_methylation, hint_confidence, hint_method
        nonlocal hint_hit_id, hint_evalue, hint_bits, hint_pident, hint_qcov, hint_tcov
        if not motif_iupac or hint_motif_iupac:
            return
        hint_motif_iupac = motif_iupac
        hint_methylation = normalize_methylation(methylation)
        hint_confidence = _lower_confidence(confidence) or confidence
        hint_method = f"{method}_type_i_homology_hint" if method else "type_i_homology_hint"
        hint_hit_id = hit_id
        hint_evalue = hit_evalue
        hint_bits = hit_bits
        hint_pident = hit_pident
        hint_qcov = hit_qcov
        hint_tcov = hit_tcov
        degraded_features.append("type_i_rebase_motif_ambiguous")

    resolved_hits: list[ResolvedHit] = []
    for passing_hit in passing_hits:
        resolved = resolve_hit_motif(
            passing_hit,
            enzyme_to_motif=enzyme_to_motif,
            protein_to_motif=protein_to_motif,
        )
        if resolved is not None:
            resolved_hits.append(resolved)

    if hit is not None:
        resolved_best = resolve_hit_motif(
            hit,
            enzyme_to_motif=enzyme_to_motif,
            protein_to_motif=protein_to_motif,
        )
        if resolved_best is not None:
            if type_i_rebase_primary_is_ambiguous(candidate_row, resolved_best.hit):
                defer_type_i_rebase_motif(resolved_best)
            else:
                motif_iupac = resolved_best.motif_iupac
                methylation = normalize_methylation(resolved_best.methylation)
                set_primary_methylation_metadata(resolved_best)
                confidence = confidence_label(hit)
                method = (
                    "rebase_direct_candidate"
                    if candidate_has_rebase_source(candidate_row)
                    else resolved_best.method
                )
        else:
            consensus = choose_consensus_hit(resolved_hits)
            resolved_alternative = consensus or choose_best_resolved_hit(resolved_hits)
            if resolved_alternative is not None:
                hit = resolved_alternative.hit
                hit_id = hit.target
                hit_evalue = f"{hit.evalue:g}"
                hit_bits = f"{hit.bits:g}"
                hit_pident = f"{hit.pident:g}"
                hit_qcov = f"{hit.qcov:g}"
                hit_tcov = f"{hit.tcov:g}"
                if type_i_rebase_primary_is_ambiguous(candidate_row, resolved_alternative.hit):
                    defer_type_i_rebase_motif(resolved_alternative)
                else:
                    motif_iupac = resolved_alternative.motif_iupac
                    methylation = normalize_methylation(resolved_alternative.methylation)
                    set_primary_methylation_metadata(resolved_alternative)
                    confidence = confidence_label(hit)
                    method = (
                        "rebase_consensus"
                        if consensus is not None
                        else resolved_alternative.method
                    )
                    if consensus is None:
                        degraded_features.append("higher_ranked_rebase_hit_unmapped")
            else:
                cluster_rescue = infer_rebase_cluster_transfer(
                    passing_hits,
                    enzyme_to_motif=enzyme_to_motif,
                    protein_to_motif=protein_to_motif,
                    cluster_labels=rebase_cluster_labels,
                )
                if cluster_rescue is not None:
                    hit_id = cluster_rescue.entry.best_subject_id or cluster_rescue.entry.representative_id
                    hit_evalue = _format_optional_float(cluster_rescue.entry.best_evalue)
                    hit_bits = _format_optional_float(cluster_rescue.entry.best_bits)
                    hit_pident = _format_optional_float(cluster_rescue.entry.best_pident)
                    hit_qcov = _format_optional_float(cluster_rescue.entry.best_qcov)
                    hit_tcov = _format_optional_float(cluster_rescue.entry.best_tcov)
                    motif_iupac = cluster_rescue.entry.motif_iupac
                    methylation = normalize_methylation(cluster_rescue.entry.methylation)
                    methylation_source = "rebase_cluster_labels" if methylation else ""
                    confidence = cluster_rescue.entry.confidence
                    method = "rebase_cluster_transfer"
                    transfer_source_id = cluster_rescue.source_hit.target
                    transfer_source_evalue = f"{cluster_rescue.source_hit.evalue:g}"
                    transfer_source_bits = f"{cluster_rescue.source_hit.bits:g}"
                    transfer_source_pident = f"{cluster_rescue.source_hit.pident:g}"
                    transfer_source_qcov = f"{cluster_rescue.source_hit.qcov:g}"
                    transfer_source_tcov = f"{cluster_rescue.source_hit.tcov:g}"
                else:
                    if blastp_exe is None and can_attempt_rebase_family_search:
                        degraded_features.append("rebase_family_transfer_skipped_blastp_missing")
                        _log_warning_once(
                            "rebase_family_transfer_blastp_missing",
                            "blastp not found in PATH; skipping REBASE family transfer rescue. "
                            "Install BLAST+ to enable motif recovery from unmapped REBASE families.",
                        )
                    else:
                        rescue = infer_rebase_family_transfer(
                            passing_hits,
                            enzyme_to_motif=enzyme_to_motif,
                            protein_to_motif=protein_to_motif,
                            rebase_target_sequences=rebase_target_sequences,
                            rebase_motif_proteins=rebase_motif_proteins,
                            blastp_exe=blastp_exe,
                            max_evalue=family_transfer_max_evalue,
                            min_pident=family_transfer_min_pident,
                            min_qcov=family_transfer_min_qcov,
                            min_tcov=family_transfer_min_tcov,
                            min_support=family_transfer_min_support,
                        )
                        if rescue is not None:
                            hit_id = rescue.mapped_subject_id
                            hit_evalue = f"{rescue.evalue:g}"
                            hit_bits = f"{rescue.bits:g}"
                            hit_pident = f"{rescue.pident:g}"
                            hit_qcov = f"{rescue.qcov:g}"
                            hit_tcov = f"{rescue.tcov:g}"
                            motif_iupac = rescue.motif_iupac
                            methylation = normalize_methylation(rescue.methylation)
                            rescue_entry = protein_to_motif.get(rescue.mapped_subject_id)
                            if rescue_entry is not None:
                                methylation_raw = rescue_entry.methylation_raw
                                methylation_source = rescue_entry.methylation_source
                                methylation_conflict = rescue_entry.methylation_conflict
                            elif methylation:
                                methylation_source = "rebase_family_label"
                            confidence = confidence_from_rebase_family_rescue(rescue)
                            method = "rebase_family_transfer"
                            transfer_source_id = rescue.source_hit.target
                            transfer_source_evalue = f"{rescue.source_hit.evalue:g}"
                            transfer_source_bits = f"{rescue.source_hit.bits:g}"
                            transfer_source_pident = f"{rescue.source_hit.pident:g}"
                            transfer_source_qcov = f"{rescue.source_hit.qcov:g}"
                            transfer_source_tcov = f"{rescue.source_hit.tcov:g}"
                        else:
                            method = "rebase_hit_unmapped"

    specificity_motif = infer_type_i_specificity_motif(
        candidate_row,
        locus_hits_by_query=locus_hits_by_query,
        enzyme_to_motif=enzyme_to_motif,
        protein_to_motif=protein_to_motif,
        max_evalue=family_hint_max_evalue,
        min_bits=family_hint_min_bits,
        min_pident=family_hint_min_pident,
        min_qcov=family_hint_min_qcov,
        min_tcov=family_hint_min_tcov,
    )
    if specificity_motif is not None and (
        not motif_iupac
        or (hit is not None and type_i_rebase_primary_is_ambiguous(candidate_row, hit))
    ):
        preserve_primary_as_type_i_hint()
        specificity_hit = specificity_motif.resolved.hit
        hit_id = specificity_hit.target
        hit_evalue = f"{specificity_hit.evalue:g}"
        hit_bits = f"{specificity_hit.bits:g}"
        hit_pident = f"{specificity_hit.pident:g}"
        hit_qcov = f"{specificity_hit.qcov:g}"
        hit_tcov = f"{specificity_hit.tcov:g}"
        motif_iupac = specificity_motif.resolved.motif_iupac
        methylation = normalize_methylation(specificity_motif.resolved.methylation)
        set_primary_methylation_metadata(specificity_motif.resolved)
        confidence = specificity_motif.confidence
        method = "type_i_specificity_subunit"
        transfer_source_id = specificity_motif.specificity_candidate_id
        transfer_source_evalue = hit_evalue
        transfer_source_bits = hit_bits
        transfer_source_pident = hit_pident
        transfer_source_qcov = hit_qcov
        transfer_source_tcov = hit_tcov

    if not motif_iupac:
        if blastp_exe is None and can_attempt_rebase_family_search:
            degraded_features.append("rebase_family_hint_skipped_blastp_missing")
            _log_warning_once(
                "rebase_family_hint_blastp_missing",
                "blastp not found in PATH; skipping REBASE family hint recovery. "
                "Install BLAST+ to enable weak-family motif hints.",
            )
        else:
            hint = infer_rebase_family_hint(
                passing_hits,
                enzyme_to_motif=enzyme_to_motif,
                protein_to_motif=protein_to_motif,
                rebase_target_sequences=rebase_target_sequences,
                rebase_motif_proteins=rebase_motif_proteins,
                blastp_exe=blastp_exe,
                max_evalue=family_hint_max_evalue,
                min_bits=family_hint_min_bits,
                min_pident=family_hint_min_pident,
                min_qcov=family_hint_min_qcov,
                min_tcov=family_hint_min_tcov,
            )
            if hint is not None:
                if not hint_motif_iupac:
                    hint_motif_iupac = hint.motif_iupac
                    hint_methylation = normalize_methylation(hint.methylation)
                    hint_confidence = confidence_from_rebase_hint(hint)
                    hint_method = "rebase_family_hint"
                    hint_hit_id = hint.mapped_subject_id
                    hint_evalue = f"{hint.evalue:g}"
                    hint_bits = f"{hint.bits:g}"
                    hint_pident = f"{hint.pident:g}"
                    hint_qcov = f"{hint.qcov:g}"
                    hint_tcov = f"{hint.tcov:g}"

    if methylation_conflict:
        degraded_features.append("methylation_metadata_conflict")

    row = {
        "candidate_id": candidate_id,
        "hit_id": hit_id,
        "hit_evalue": hit_evalue,
        "hit_bits": hit_bits,
        "hit_pident": hit_pident,
        "hit_qcov": hit_qcov,
        "hit_tcov": hit_tcov,
        "motif_iupac": motif_iupac,
        "methylation": methylation,
        "methylation_raw": methylation_raw,
        "methylation_source": methylation_source,
        "methylation_conflict": methylation_conflict,
        "mod_position": "",
        "mod_position_source": "",
        "motif_class": "",
        "motif_canonical_iupac": "",
        "motif_reverse_complement_iupac": "",
        "assignment_state": "",
        "confidence": confidence if motif_iupac else "",
        "method": method,
        "related_candidate_id": "",
        "related_motif_iupac": "",
        "related_methylation": "",
        "related_confidence": "",
        "related_method": "",
        "related_pident": "",
        "related_qcov": "",
        "related_tcov": "",
        "transfer_source_id": transfer_source_id,
        "transfer_source_evalue": transfer_source_evalue,
        "transfer_source_bits": transfer_source_bits,
        "transfer_source_pident": transfer_source_pident,
        "transfer_source_qcov": transfer_source_qcov,
        "transfer_source_tcov": transfer_source_tcov,
        "hint_motif_iupac": hint_motif_iupac,
        "hint_methylation": hint_methylation,
        "hint_confidence": hint_confidence,
        "hint_method": hint_method,
        "hint_hit_id": hint_hit_id,
        "hint_evalue": hint_evalue,
        "hint_bits": hint_bits,
        "hint_pident": hint_pident,
        "hint_qcov": hint_qcov,
        "hint_tcov": hint_tcov,
        "degraded_features": ";".join(dict.fromkeys(degraded_features)),
    }
    return row


def annotate_related_candidate_calls(
    results_by_id: dict[str, dict[str, str]],
    candidate_sequences: dict[str, str],
    *,
    blastp_exe: Optional[str] = None,
    target_ids: Optional[set[str]] = None,
    min_pident: float = DEFAULT_THRESHOLDS.related_min_pident,
    min_qcov: float = DEFAULT_THRESHOLDS.related_min_qcov,
    min_tcov: float = DEFAULT_THRESHOLDS.related_min_tcov,
) -> None:
    if not results_by_id or not candidate_sequences:
        return

    resolved_rows = {
        candidate_id: row
        for candidate_id, row in results_by_id.items()
        if normalize_iupac(row.get("motif_iupac", ""))
    }
    if not resolved_rows:
        return

    selected_ids = set(results_by_id) if target_ids is None else {cid for cid in target_ids if cid in results_by_id}
    unresolved_queries: dict[str, str] = {}
    for candidate_id in selected_ids:
        row = results_by_id[candidate_id]
        if normalize_iupac(row.get("motif_iupac", "")):
            continue
        query_seq = candidate_sequences.get(candidate_id, "")
        if not query_seq:
            continue
        unresolved_queries[candidate_id] = query_seq

    if not unresolved_queries:
        return

    subject_sequences = {
        resolved_id: candidate_sequences.get(resolved_id, "")
        for resolved_id in resolved_rows
        if candidate_sequences.get(resolved_id, "")
    }
    if not subject_sequences:
        return

    if blastp_exe is None:
        _log_warning_once(
            "candidate_related_blastp_missing",
            "blastp not found in PATH; skipping related-candidate motif transfer for %d unresolved candidate(s). "
            "Install BLAST+ to enable candidate-to-candidate rescue.",
            len(unresolved_queries),
        )
        for candidate_id in unresolved_queries:
            row = results_by_id[candidate_id]
            _append_degraded_feature(row, "candidate_homology_transfer_skipped_blastp_missing")
        return

    hits_by_query = run_related_candidate_blast(
        blastp_exe=blastp_exe,
        query_sequences=unresolved_queries,
        subject_sequences=subject_sequences,
    )
    for candidate_id, query_hits in hits_by_query.items():
        best = choose_best_related_candidate(
            candidate_id,
            related_hits=query_hits,
            resolved_rows=resolved_rows,
            min_pident=min_pident,
            min_qcov=min_qcov,
            min_tcov=min_tcov,
        )
        if best is None:
            continue
        row = results_by_id[candidate_id]
        row["related_candidate_id"] = best.candidate_id
        row["related_motif_iupac"] = best.motif_iupac
        row["related_methylation"] = best.methylation
        row["related_confidence"] = best.confidence
        row["related_method"] = best.method
        row["related_pident"] = f"{best.pident:g}"
        row["related_qcov"] = f"{best.qcov:g}"
        row["related_tcov"] = f"{best.tcov:g}"


def promote_related_candidate_calls(
    results_by_id: dict[str, dict[str, str]],
    *,
    candidate_rows: dict[str, dict[str, str]],
    target_ids: Optional[set[str]] = None,
) -> None:
    if not results_by_id:
        return

    selected_ids = set(results_by_id) if target_ids is None else {cid for cid in target_ids if cid in results_by_id}
    for candidate_id in selected_ids:
        row = results_by_id[candidate_id]
        if normalize_iupac(row.get("motif_iupac", "")):
            continue

        related_motif = normalize_iupac(row.get("related_motif_iupac", ""))
        if not related_motif:
            continue

        candidate_row = candidate_rows.get(candidate_id, {})
        related_methylation = row.get("related_methylation", "")
        if not candidate_accepts_transferred_motif(candidate_row, related_methylation):
            continue

        row["motif_iupac"] = related_motif
        row["methylation"] = normalize_methylation(related_methylation)
        row["methylation_raw"] = ""
        row["methylation_source"] = (
            f"candidate_homology_transfer:{row.get('related_candidate_id', '')}"
            if row["methylation"]
            else ""
        )
        row["methylation_conflict"] = ""
        row["confidence"] = row.get("related_confidence", "") or "low"
        row["method"] = "candidate_homology_transfer"


def choose_best_related_candidate(
    candidate_id: str,
    *,
    related_hits: list[PairwiseHit],
    resolved_rows: dict[str, dict[str, str]],
    min_pident: float = DEFAULT_THRESHOLDS.related_min_pident,
    min_qcov: float = DEFAULT_THRESHOLDS.related_min_qcov,
    min_tcov: float = DEFAULT_THRESHOLDS.related_min_tcov,
) -> Optional[CandidateFamilyHit]:
    best: Optional[CandidateFamilyHit] = None
    for pairwise in related_hits:
        resolved_id = pairwise.subject_id
        if resolved_id == candidate_id:
            continue
        resolved_row = resolved_rows.get(resolved_id)
        if resolved_row is None:
            continue
        if pairwise.pident < min_pident or pairwise.qcov < min_qcov or pairwise.tcov < min_tcov:
            continue
        related = CandidateFamilyHit(
            candidate_id=resolved_id,
            motif_iupac=normalize_iupac(resolved_row.get("motif_iupac", "")),
            methylation=resolved_row.get("methylation", ""),
            confidence=confidence_from_related_candidate(pairwise.pident, pairwise.qcov, pairwise.tcov),
            method="candidate_homology_family",
            pident=pairwise.pident,
            qcov=pairwise.qcov,
            tcov=pairwise.tcov,
            evalue=pairwise.evalue,
            bits=pairwise.bits,
        )
        if not related.motif_iupac:
            continue
        if best is None or (related.evalue, -related.bits, -related.pident, -related.qcov, -related.tcov) < (
            best.evalue,
            -best.bits,
            -best.pident,
            -best.qcov,
            -best.tcov,
        ):
            best = related
    return best


def run_related_candidate_blast(
    *,
    blastp_exe: str,
    query_sequences: dict[str, str],
    subject_sequences: dict[str, str],
) -> dict[str, list[PairwiseHit]]:
    if not query_sequences or not subject_sequences:
        return {}

    with tempfile.TemporaryDirectory(prefix="motif_related_") as tmpdir:
        tmpdir_path = Path(tmpdir)
        query_faa = tmpdir_path / "queries.faa"
        subject_faa = tmpdir_path / "subjects.faa"
        _write_fasta_records(query_faa, query_sequences)
        _write_fasta_records(subject_faa, subject_sequences)
        proc = subprocess.run(
            [
                blastp_exe,
                "-query",
                str(query_faa),
                "-subject",
                str(subject_faa),
                "-max_target_seqs",
                str(max(10, len(subject_sequences))),
                "-max_hsps",
                "1",
                "-outfmt",
                "6 qseqid sseqid evalue bitscore pident qcovs slen length",
            ],
            capture_output=True,
            text=True,
        )
        if proc.returncode != 0:
            raise MtaseMotifError(
                proc.stderr.strip()
                or (
                    "blastp failed during related-candidate motif transfer "
                    f"for {query_faa} against {subject_faa}"
                )
            )

    hits_by_query: dict[str, list[PairwiseHit]] = {}
    for raw in proc.stdout.splitlines():
        if not raw.strip():
            continue
        parts = raw.split("\t")
        if len(parts) != 8:
            continue
        try:
            evalue = float(parts[2])
            bits = float(parts[3])
            pident = float(parts[4])
            qcov = float(parts[5])
            slen = float(parts[6])
            alen = float(parts[7])
        except ValueError:
            continue
        tcov = 0.0 if slen <= 0 else (100.0 * alen / slen)
        hit = PairwiseHit(
            query_id=parts[0],
            subject_id=parts[1],
            evalue=evalue,
            bits=bits,
            pident=pident,
            qcov=qcov,
            tcov=tcov,
        )
        hits_by_query.setdefault(hit.query_id, []).append(hit)
    return hits_by_query


def confidence_from_related_candidate(pident: float, qcov: float, tcov: float) -> str:
    if pident >= 70.0 and qcov >= 90.0 and tcov >= 90.0:
        return "high"
    if pident >= 60.0 and qcov >= 80.0 and tcov >= 80.0:
        return "medium"
    return "low"


def candidate_accepts_transferred_motif(candidate_row: dict[str, str], related_methylation: str) -> bool:
    candidate_labels = methylation_labels(candidate_row.get("methylation_hint", ""))
    related_labels = methylation_labels(related_methylation)
    if not candidate_labels or not related_labels:
        return True
    return bool(candidate_labels & related_labels)


def infer_type_i_specificity_motif(
    candidate_row: dict[str, str],
    *,
    locus_hits_by_query: dict[str, list[Hit]],
    enzyme_to_motif: dict[str, EnzymeMotifEntry],
    protein_to_motif: dict[str, ProteinMapEntry],
    max_evalue: float,
    min_bits: float,
    min_pident: float,
    min_qcov: float,
    min_tcov: float,
) -> Optional[TypeISpecificityMotif]:
    if not candidate_is_type_i_m_locus(candidate_row):
        return None

    resolved_hits: list[tuple[str, ResolvedHit]] = []
    for specificity_candidate_id in type_i_specificity_partner_ids(candidate_row):
        partner_hits = choose_passing_hits(
            _best_hits_by_target(locus_hits_by_query.get(specificity_candidate_id, [])),
            max_evalue=max_evalue,
            min_pident=min_pident,
            min_qcov=min_qcov,
            min_tcov=min_tcov,
        )
        for hit in partner_hits:
            if hit.bits < min_bits or not is_type_i_specificity_target(hit.target):
                continue
            resolved = resolve_hit_motif(
                hit,
                enzyme_to_motif=enzyme_to_motif,
                protein_to_motif=protein_to_motif,
            )
            if resolved is None:
                continue
            if not candidate_accepts_transferred_motif(candidate_row, resolved.methylation):
                continue
            resolved_hits.append((specificity_candidate_id, resolved))

    if not resolved_hits:
        return None

    specificity_candidate_id, resolved = sorted(
        resolved_hits,
        key=lambda item: (
            item[1].hit.evalue,
            -item[1].hit.bits,
            -item[1].hit.pident,
            -item[1].hit.qcov,
            -item[1].hit.tcov,
            item[0],
            item[1].hit.target,
        ),
    )[0]
    best_single = TypeISpecificityMotif(
        specificity_candidate_id=specificity_candidate_id,
        resolved=resolved,
        confidence=confidence_from_type_i_specificity(resolved.hit),
    )
    consensus = choose_type_i_specificity_consensus(resolved_hits)
    if consensus is not None and max_cluster_confidence_score(
        consensus.confidence
    ) >= max_cluster_confidence_score(best_single.confidence):
        return consensus

    return best_single


def choose_type_i_specificity_consensus(
    resolved_hits: list[tuple[str, ResolvedHit]],
) -> Optional[TypeISpecificityMotif]:
    groups: dict[tuple[str, str], list[tuple[str, ResolvedHit]]] = {}
    for specificity_candidate_id, resolved in resolved_hits:
        key = motif_equivalence_key(resolved.motif_iupac, resolved.methylation)
        groups.setdefault(key, []).append((specificity_candidate_id, resolved))

    ranked = sorted(
        groups.items(),
        key=lambda item: (
            -len(item[1]),
            -sum(resolved.hit.bits for _partner_id, resolved in item[1]),
            item[0][0],
            item[0][1],
        ),
    )
    if not ranked or len(ranked[0][1]) < 2:
        return None

    best_key, best_hits = ranked[0]
    specificity_candidate_id, representative = sorted(
        best_hits,
        key=lambda item: (
            item[1].hit.evalue,
            -item[1].hit.bits,
            -item[1].hit.pident,
            -item[1].hit.qcov,
            -item[1].hit.tcov,
            item[0],
            item[1].hit.target,
        ),
    )[0]
    return TypeISpecificityMotif(
        specificity_candidate_id=specificity_candidate_id,
        resolved=ResolvedHit(
            hit=representative.hit,
            motif_iupac=best_key[0],
            methylation=best_key[1],
            method="type_i_specificity_consensus",
        ),
        confidence=confidence_from_type_i_specificity(representative.hit),
    )


def type_i_specificity_partner_ids_for_rows(
    candidate_rows: dict[str, dict[str, str]],
    *,
    candidate_ids: list[str],
) -> set[str]:
    partner_ids: set[str] = set()
    for candidate_id in candidate_ids:
        partner_ids.update(type_i_specificity_partner_ids(candidate_rows.get(candidate_id, {})))
    return partner_ids


def type_i_specificity_partner_ids(candidate_row: dict[str, str]) -> list[str]:
    if not candidate_is_type_i_m_locus(candidate_row):
        return []
    partner_ids: list[str] = []
    for feature in candidate_row.get("neighborhood_features", "").split(";"):
        key, sep, value = feature.partition("=")
        if sep and key.strip() == "near_typeI_S":
            for partner_id in value.split(","):
                partner_id = partner_id.strip()
                if partner_id and partner_id not in partner_ids:
                    partner_ids.append(partner_id)
    return partner_ids


def is_type_i_specificity_target(target_id: str) -> bool:
    prefix = target_id.split(".", 1)[0]
    return prefix == "S" or (prefix.startswith("S") and prefix[1:].isdigit())


def confidence_from_type_i_specificity(hit: Hit) -> str:
    if hit.evalue <= 1e-80 and hit.pident >= 85.0 and hit.qcov >= 90.0 and hit.tcov >= 70.0:
        return "high"
    if hit.evalue <= 1e-20 and hit.pident >= 35.0 and hit.qcov >= 70.0 and hit.tcov >= 30.0:
        return "medium"
    return "low"


def _best_hits_by_target(hits: list[Hit]) -> list[Hit]:
    best_by_target: dict[str, Hit] = {}
    for hit in hits:
        current = best_by_target.get(hit.target)
        if current is None or (hit.evalue, -hit.bits, -hit.pident, -hit.qcov, -hit.tcov) < (
            current.evalue,
            -current.bits,
            -current.pident,
            -current.qcov,
            -current.tcov,
        ):
            best_by_target[hit.target] = hit
    return list(best_by_target.values())


def candidate_has_rebase_source(candidate_row: dict[str, str]) -> bool:
    sources = {source.strip() for source in candidate_row.get("candidate_sources", "").split(";")}
    if "rebase" in sources:
        return True
    combo = candidate_row.get("source_combo", "")
    return combo == "rebase_only" or "rebase" in combo.split("+")


def type_i_rebase_primary_is_ambiguous(candidate_row: dict[str, str], hit: Hit) -> bool:
    if not candidate_is_type_i_m_locus(candidate_row):
        return False
    return (
        hit.pident < TYPE_I_PRIMARY_MIN_PIDENT
        or hit.qcov < TYPE_I_PRIMARY_MIN_QCOV
        or hit.tcov < TYPE_I_PRIMARY_MIN_TCOV
    )


def candidate_is_type_i_m_locus(candidate_row: dict[str, str]) -> bool:
    type_hint = candidate_field(candidate_row, "candidate_type_hint").lower()
    if "type_i_like" in type_hint:
        return True
    features = {feature.strip() for feature in candidate_row.get("neighborhood_features", "").split(";")}
    return "cand_typeI_M" in features


def _append_degraded_feature(row: dict[str, str], feature: str) -> None:
    current = [item for item in row.get("degraded_features", "").split(";") if item]
    if feature not in current:
        current.append(feature)
    row["degraded_features"] = ";".join(current)


def _log_warning_once(key: str, message: str, *args: object) -> None:
    if key in _WARNED_FEATURES:
        return
    _WARNED_FEATURES.add(key)
    log.warning(message, *args)


def _write_fasta_records(path: Path, records: dict[str, str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        for seq_id, sequence in records.items():
            handle.write(f">{seq_id}\n{sequence}\n")


def _validated_tsv_header(path: Path, header_line: str, *, required_cols: list[str]) -> list[str]:
    header = header_line.split("\t")
    missing = [col for col in required_cols if col not in header]
    if missing:
        raise MtaseMotifError(
            f"Malformed TSV at {path}: missing required columns {', '.join(missing)}"
        )
    return header


def infer_assignment_state(row: dict[str, str]) -> str:
    if normalize_iupac(row.get("motif_iupac", "")):
        return "linked"
    if normalize_iupac(row.get("related_motif_iupac", "")) or normalize_iupac(row.get("hint_motif_iupac", "")):
        return "ambiguous"
    return "unresolved"


def rescue_unresolved_from_methylation_support(
    row: dict[str, str], support_index: dict[SupportKey, MethylationSupport]
) -> None:
    if normalize_iupac(row.get("motif_iupac", "")):
        return
    support = choose_candidate_rescue_support(row.get("candidate_id", ""), support_index)
    if support is None:
        return
    row["motif_iupac"] = support.motif_iupac
    row["methylation"] = support.methylation
    row["methylation_raw"] = ""
    row["methylation_source"] = "methylation_support" if support.methylation else ""
    row["methylation_conflict"] = ""
    row["mod_position"] = support.mod_position
    row["mod_position_source"] = "methylation_support" if support.mod_position else ""
    row["confidence"] = "low"
    row["method"] = "methylation_support_rescue"


def apply_methylation_support(
    row: dict[str, str],
    support_index: dict[SupportKey, MethylationSupport],
    *,
    support_provided: bool = False,
) -> None:
    motif_iupac = normalize_iupac(row.get("motif_iupac", ""))
    methylation = normalize_methylation(row.get("methylation", ""))
    semantics = derive_motif_semantics(
        motif_iupac,
        methylation,
        methylation_raw=row.get("methylation_raw", ""),
        methylation_source=row.get("methylation_source", ""),
        mod_position=row.get("mod_position", ""),
        mod_position_source=row.get("mod_position_source", ""),
    )
    mod_position = semantics["mod_position"]

    validation = validate_motif_support(
        candidate_id=row.get("candidate_id", ""),
        motif_iupac=motif_iupac,
        methylation=methylation,
        mod_position=mod_position,
        support_index=support_index,
        support_provided=support_provided,
    )
    row.update(validation_fields(validation))
    row["confidence_before_methylation"] = ""
    row["methylation_confidence_update"] = ""

    if not motif_iupac:
        return

    confidence = row.get("confidence", "")
    updated_confidence, confidence_update = update_confidence_from_methylation_support(
        confidence, validation.state
    )
    row["confidence"] = updated_confidence
    if confidence_update:
        row["confidence_before_methylation"] = confidence
        row["methylation_confidence_update"] = confidence_update
    if validation.state == "contradicted":
        _append_degraded_feature(row, "methylation_support_contradiction")


def apply_architecture_agreement(
    row: dict[str, str], candidate_row: dict[str, str], *, adjust_confidence: bool = True,
) -> None:
    agreement, score = motif_architecture_agreement(
        candidate_field(candidate_row, "candidate_type_hint"),
        row.get("motif_class", ""),
    )
    row["motif_architecture_agreement"] = agreement
    row["motif_architecture_score"] = f"{score:.3f}" if score is not None else ""
    row["confidence_before_architecture"] = ""
    row["architecture_confidence_update"] = ""

    if agreement != "inconsistent":
        return

    if not adjust_confidence:
        row["architecture_confidence_update"] = "annotation_only"
        _append_degraded_feature(row, "motif_architecture_inconsistent")
        return

    confidence = row.get("confidence", "")
    updated_confidence = _lower_confidence(confidence)
    row["confidence"] = updated_confidence
    if updated_confidence != confidence:
        row["confidence_before_architecture"] = confidence
        row["architecture_confidence_update"] = "downgraded"
    else:
        row["architecture_confidence_update"] = "unchanged"
    _append_degraded_feature(row, "motif_architecture_inconsistent")


def motif_architecture_agreement(type_hint: str, motif_class: str) -> tuple[str, Optional[float]]:
    type_value = (type_hint or "").lower()
    motif_value = (motif_class or "").lower()
    if not type_value or not motif_value:
        return "not_applicable", None
    if "type_iii" in type_value:
        if motif_value in {"bipartite", "non_palindromic"}:
            return "consistent", 1.0
        return "weak", 0.5
    if "type_ii_or_orphan" in type_value:
        if motif_value == "palindromic":
            return "consistent", 1.0
        return "weak", 0.5
    if "type_ii" in type_value:
        if motif_value == "palindromic":
            return "consistent", 1.0
        return "inconsistent", 0.0
    if "type_i" in type_value:
        if motif_value in {"bipartite", "non_palindromic"}:
            return "consistent", 1.0
        return "weak", 0.5
    return "not_applicable", None


def _lower_confidence(confidence: str) -> str:
    if confidence == "high":
        return "medium"
    if confidence == "medium":
        return "low"
    return confidence


def finalize_call_row(row: dict[str, str]) -> None:
    row["motif_iupac"] = normalize_iupac(row.get("motif_iupac", ""))
    row["methylation"] = normalize_methylation(row.get("methylation", ""))
    row["related_motif_iupac"] = normalize_iupac(row.get("related_motif_iupac", ""))
    row["related_methylation"] = normalize_methylation(row.get("related_methylation", ""))
    row["hint_motif_iupac"] = normalize_iupac(row.get("hint_motif_iupac", ""))
    row["hint_methylation"] = normalize_methylation(row.get("hint_methylation", ""))

    motif_iupac = row["motif_iupac"]
    if motif_iupac:
        row.update(
            derive_motif_semantics(
                motif_iupac,
                row.get("methylation", ""),
                methylation_raw=row.get("methylation_raw", ""),
                methylation_source=row.get("methylation_source", ""),
                mod_position=row.get("mod_position", ""),
                mod_position_source=row.get("mod_position_source", ""),
            )
        )
    else:
        row["methylation_raw"] = ""
        row["methylation_source"] = ""
        row["methylation_conflict"] = ""
        row.update(derive_motif_semantics("", ""))

    row["assignment_state"] = infer_assignment_state(row)


def _build_assignment_row(
    *,
    candidate_id: str,
    assignment_state: str,
    assignment_role: str,
    assignment_rank: int,
    motif_iupac: str,
    methylation: str,
    methylation_raw: str = "",
    methylation_source: str = "",
    methylation_conflict: str = "",
    mod_position: str = "",
    mod_position_source: str = "",
    confidence: str,
    method: str,
    hit_id: str = "",
    hit_evalue: str = "",
    hit_bits: str = "",
    hit_pident: str = "",
    hit_qcov: str = "",
    hit_tcov: str = "",
    related_candidate_id: str = "",
    transfer_source_id: str = "",
    warnings: str = "",
) -> dict[str, str]:
    motif_norm = normalize_iupac(motif_iupac)
    methylation_norm = normalize_methylation(methylation)
    semantics = derive_motif_semantics(
        motif_norm,
        methylation_norm,
        methylation_raw=methylation_raw,
        methylation_source=methylation_source,
        mod_position=mod_position,
        mod_position_source=mod_position_source,
    )
    return {
        "candidate_id": candidate_id,
        "assignment_state": assignment_state,
        "assignment_role": assignment_role,
        "assignment_rank": str(assignment_rank),
        "motif_iupac": motif_norm,
        "motif_canonical_iupac": semantics["motif_canonical_iupac"],
        "motif_reverse_complement_iupac": semantics["motif_reverse_complement_iupac"],
        "motif_class": semantics["motif_class"],
        "methylation": methylation_norm,
        "mod_position": semantics["mod_position"],
        "mod_position_source": semantics["mod_position_source"],
        "motif_confidence": confidence,
        "assignment_method": method,
        "reference_id": hit_id,
        "reference_evalue": hit_evalue,
        "reference_bits": hit_bits,
        "reference_pident_pct": hit_pident,
        "reference_qcov_pct": hit_qcov,
        "reference_tcov_pct": hit_tcov,
        "source_candidate_id": related_candidate_id,
        "transfer_source_id": transfer_source_id,
        "methylation_raw": methylation_raw,
        "methylation_source": methylation_source,
        "methylation_conflict": "true" if methylation_conflict else "false",
        "methylation_conflict_detail": methylation_conflict,
        "warnings": warnings,
    }


def build_assignment_rows(row: dict[str, str]) -> list[dict[str, str]]:
    candidate_id = row.get("candidate_id", "")
    assignment_state = row.get("assignment_state", "") or infer_assignment_state(row)
    rows: list[dict[str, str]] = []
    seen: set[tuple[str, str, str]] = set()

    def add_assignment(
        *,
        assignment_role: str,
        motif_iupac: str,
        methylation: str,
        methylation_raw: str = "",
        methylation_source: str = "",
        methylation_conflict: str = "",
        mod_position: str = "",
        mod_position_source: str = "",
        confidence: str,
        method: str,
        hit_id: str = "",
        hit_evalue: str = "",
        hit_bits: str = "",
        hit_pident: str = "",
        hit_qcov: str = "",
        hit_tcov: str = "",
        related_candidate_id: str = "",
        transfer_source_id: str = "",
        warnings: str = "",
    ) -> None:
        motif_norm = normalize_iupac(motif_iupac)
        if not motif_norm:
            return
        motif_key, methylation_key = motif_equivalence_key(motif_norm, methylation)
        key = (
            assignment_role,
            motif_key,
            methylation_key,
        )
        if key in seen:
            return
        seen.add(key)
        rows.append(
            _build_assignment_row(
                candidate_id=candidate_id,
                assignment_state=assignment_state,
                assignment_role=assignment_role,
                assignment_rank=len(rows) + 1,
                motif_iupac=motif_norm,
                methylation=methylation,
                methylation_raw=methylation_raw,
                methylation_source=methylation_source,
                methylation_conflict=methylation_conflict,
                mod_position=mod_position,
                mod_position_source=mod_position_source,
                confidence=confidence,
                method=method,
                hit_id=hit_id,
                hit_evalue=hit_evalue,
                hit_bits=hit_bits,
                hit_pident=hit_pident,
                hit_qcov=hit_qcov,
                hit_tcov=hit_tcov,
                related_candidate_id=related_candidate_id,
                transfer_source_id=transfer_source_id,
                warnings=warnings,
            )
        )

    primary_motif = normalize_iupac(row.get("motif_iupac", ""))
    primary_methylation = normalize_methylation(row.get("methylation", ""))
    primary_key = motif_equivalence_key(primary_motif, primary_methylation)
    if primary_motif:
        add_assignment(
            assignment_role="primary",
            motif_iupac=primary_motif,
            methylation=primary_methylation,
            methylation_raw=row.get("methylation_raw", ""),
            methylation_source=row.get("methylation_source", ""),
            methylation_conflict=row.get("methylation_conflict", ""),
            mod_position=row.get("mod_position", ""),
            mod_position_source=row.get("mod_position_source", ""),
            confidence=row.get("confidence", ""),
            method=row.get("method", ""),
            hit_id=row.get("hit_id", ""),
            hit_evalue=row.get("hit_evalue", ""),
            hit_bits=row.get("hit_bits", ""),
            hit_pident=row.get("hit_pident", ""),
            hit_qcov=row.get("hit_qcov", ""),
            hit_tcov=row.get("hit_tcov", ""),
            related_candidate_id=row.get("related_candidate_id", ""),
            transfer_source_id=row.get("transfer_source_id", ""),
            warnings=row.get("degraded_features", ""),
        )

    related_motif = normalize_iupac(row.get("related_motif_iupac", ""))
    related_methylation = normalize_methylation(row.get("related_methylation", ""))
    related_key = motif_equivalence_key(related_motif, related_methylation)
    if related_motif and related_key != primary_key and not is_redundant_submotif(
        related_motif, related_methylation, primary_motif, primary_methylation
    ):
        add_assignment(
            assignment_role="alternate",
            motif_iupac=related_motif,
            methylation=related_methylation,
            confidence=row.get("related_confidence", ""),
            method=row.get("related_method", ""),
            hit_pident=row.get("related_pident", ""),
            hit_qcov=row.get("related_qcov", ""),
            hit_tcov=row.get("related_tcov", ""),
            related_candidate_id=row.get("related_candidate_id", ""),
        )

    hint_motif = normalize_iupac(row.get("hint_motif_iupac", ""))
    hint_methylation = normalize_methylation(row.get("hint_methylation", ""))
    hint_key = motif_equivalence_key(hint_motif, hint_methylation)
    if hint_motif and hint_key != primary_key and not is_redundant_submotif(
        hint_motif, hint_methylation, primary_motif, primary_methylation
    ):
        add_assignment(
            assignment_role="hint",
            motif_iupac=hint_motif,
            methylation=hint_methylation,
            confidence=row.get("hint_confidence", ""),
            method=row.get("hint_method", ""),
            hit_id=row.get("hint_hit_id", ""),
            hit_evalue=row.get("hint_evalue", ""),
            hit_bits=row.get("hint_bits", ""),
            hit_pident=row.get("hint_pident", ""),
            hit_qcov=row.get("hint_qcov", ""),
            hit_tcov=row.get("hint_tcov", ""),
        )

    if rows:
        return rows

    return [
        _build_assignment_row(
            candidate_id=candidate_id,
            assignment_state=assignment_state,
            assignment_role="unresolved",
            assignment_rank=1,
            motif_iupac="",
            methylation="",
            confidence="",
            method=row.get("method", ""),
            hit_id=row.get("hit_id", ""),
            related_candidate_id=row.get("related_candidate_id", ""),
            transfer_source_id=row.get("transfer_source_id", ""),
            warnings=row.get("degraded_features", ""),
        )
    ]


def write_call_rows(path: Path, rows: list[dict[str, str]]) -> None:
    write_tsv(path, CALL_COLS, rows)


def write_assignment_rows(path: Path, rows: list[dict[str, str]]) -> None:
    assignment_rows: list[dict[str, str]] = []
    for row in rows:
        assignment_rows.extend(build_assignment_rows(row))
    write_tsv(path, ASSIGNMENT_COLS, assignment_rows)


def write_candidate_outputs(
    candidate_id: str,
    row: dict[str, str],
    consensus_path: Path,
    pwm_path: Path,
) -> None:
    motif_iupac = normalize_iupac(row.get("motif_iupac", ""))
    if motif_iupac:
        consensus_path.parent.mkdir(parents=True, exist_ok=True)
        consensus_path.write_text(motif_iupac + "\n")
        write_meme_pwm(pwm_path, motif_id=candidate_id, motif_iupac=motif_iupac)
        return
    write_empty_outputs(candidate_id, consensus_path, pwm_path)


def write_empty_outputs(candidate_id: str, consensus_path: Path, pwm_path: Path) -> None:
    consensus_path.parent.mkdir(parents=True, exist_ok=True)
    consensus_path.write_text("\n")
    write_empty_meme(pwm_path, motif_id=candidate_id)


def write_empty_meme(path: Path, *, motif_id: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        "MEME version 4\n\n"
        "ALPHABET= ACGT\n\n"
        "strands: + -\n\n"
        "Background letter frequencies (from uniform background):\n"
        "A 0.25 C 0.25 G 0.25 T 0.25\n\n"
        f"# No motif inferred for {motif_id}\n"
    )


def load_candidate_rows(path: Path) -> dict[str, dict[str, str]]:
    rows: dict[str, dict[str, str]] = {}
    lines = path.read_text().splitlines()
    if not lines:
        return rows

    header = _validated_tsv_header(path, lines[0], required_cols=["candidate_id"])
    for raw in lines[1:]:
        if not raw:
            continue
        parts = raw.split("\t")
        row = {header[i]: parts[i] if i < len(parts) else "" for i in range(len(header))}
        candidate_id = row.get("candidate_id", "")
        if candidate_id:
            rows[candidate_id] = row
    return rows


def load_fasta_sequences(
    path: Optional[Path],
    *,
    selected_ids: Optional[set[str]] = None,
) -> dict[str, str]:
    if path is None or not path.exists():
        return {}

    seqs: dict[str, str] = {}
    current_id: Optional[str] = None
    chunks: list[str] = []
    keep = selected_ids is None

    def flush() -> None:
        nonlocal current_id, chunks, keep
        if current_id is None:
            return
        if keep:
            seqs[current_id] = "".join(chunks).rstrip("*")
        current_id = None
        chunks = []
        keep = selected_ids is None

    with path.open() as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                flush()
                current_id = line[1:].split()[0]
                keep = selected_ids is None or current_id in selected_ids
                continue
            if current_id is not None and keep:
                chunks.append(line)
    flush()
    return seqs


def load_selected_fasta_sequences(path: Optional[Path], selected_ids: set[str]) -> dict[str, str]:
    if path is None or not path.exists() or not selected_ids:
        return {}

    seqs: dict[str, str] = {}
    current_id: Optional[str] = None
    keep = False
    chunks: list[str] = []

    def flush() -> None:
        nonlocal current_id, keep, chunks
        if current_id is None:
            return
        if keep:
            seqs[current_id] = "".join(chunks).rstrip("*")
        current_id = None
        keep = False
        chunks = []

    with path.open() as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                flush()
                current_id = line[1:].split()[0]
                keep = current_id in selected_ids
                continue
            if current_id is not None and keep:
                chunks.append(line)
    flush()
    return seqs


def load_hits(path: Path, *, selected_queries: Optional[set[str]] = None) -> dict[str, list[Hit]]:
    hits: dict[str, list[Hit]] = {}
    lines = path.read_text().splitlines()
    if not lines:
        return hits
    header = _validated_tsv_header(
        path,
        lines[0],
        required_cols=["query", "target", "evalue", "bits", "pident", "qcov", "tcov"],
    )
    query_idx = header.index("query")
    target_idx = header.index("target")
    evalue_idx = header.index("evalue")
    bits_idx = header.index("bits")
    pident_idx = header.index("pident")
    qcov_idx = header.index("qcov")
    tcov_idx = header.index("tcov")
    for raw in lines[1:]:
        if not raw.strip():
            continue
        parts = raw.split("\t")
        if len(parts) <= max(query_idx, target_idx, evalue_idx, bits_idx, pident_idx, qcov_idx, tcov_idx):
            continue
        query, target = parts[query_idx], parts[target_idx]
        if selected_queries is not None and query not in selected_queries:
            continue
        try:
            evalue = float(parts[evalue_idx])
            bits = float(parts[bits_idx])
            pident = _percent_if_fraction(float(parts[pident_idx]))
            qcov = _percent_if_fraction(float(parts[qcov_idx]))
            tcov = _percent_if_fraction(float(parts[tcov_idx]))
        except ValueError:
            continue
        hits.setdefault(query, []).append(
            Hit(target=target, evalue=evalue, bits=bits, pident=pident, qcov=qcov, tcov=tcov)
        )
    return hits


def load_enzyme_motifs(path: Path) -> dict[str, EnzymeMotifEntry]:
    motif: dict[str, EnzymeMotifEntry] = {}
    lines = path.read_text().splitlines()
    if not lines:
        return motif

    header = _validated_tsv_header(
        path,
        lines[0],
        required_cols=["enzyme_id", "recognition_seq_iupac", "methylation"],
    )
    for raw in lines[1:]:
        if not raw:
            continue
        parts = raw.split("\t")
        row = {header[i]: parts[i] if i < len(parts) else "" for i in range(len(header))}
        enzyme_id = row.get("enzyme_id", "")
        if not enzyme_id:
            continue
        motif[enzyme_id] = EnzymeMotifEntry(
            enzyme_id=enzyme_id,
            motif_iupac=normalize_iupac(row.get("recognition_seq_iupac", "")),
            methylation=normalize_methylation(row.get("methylation", "")),
            methylation_raw=row.get("methylation_raw", ""),
            methylation_source=row.get("methylation_source", ""),
            methylation_conflict=row.get("methylation_conflict", ""),
        )
    return motif


def load_rebase_protein_map(path: Optional[Path]) -> dict[str, ProteinMapEntry]:
    mapping: dict[str, ProteinMapEntry] = {}
    if path is None or not path.exists():
        return mapping

    lines = path.read_text().splitlines()
    if not lines:
        return mapping
    header = _validated_tsv_header(
        path,
        lines[0],
        required_cols=["protein_id", "enzyme_id", "matched_name", "motif_iupac", "methylation", "mapping_method"],
    )
    for raw in lines[1:]:
        if not raw:
            continue
        parts = raw.split("\t")
        row = {header[i]: parts[i] if i < len(parts) else "" for i in range(len(header))}
        entry = ProteinMapEntry(
            protein_id=row.get("protein_id", ""),
            enzyme_id=row.get("enzyme_id", ""),
            matched_name=row.get("matched_name", ""),
            motif_iupac=normalize_iupac(row.get("motif_iupac", "")),
            methylation=normalize_methylation(row.get("methylation", "")),
            mapping_method=row.get("mapping_method", ""),
            methylation_raw=row.get("methylation_raw", ""),
            methylation_source=row.get("methylation_source", ""),
            methylation_conflict=row.get("methylation_conflict", ""),
        )
        if entry.protein_id:
            mapping[entry.protein_id] = entry
    return mapping


def load_rebase_cluster_labels(path: Optional[Path]) -> dict[str, RebaseClusterEntry]:
    mapping: dict[str, RebaseClusterEntry] = {}
    if path is None or not path.exists():
        return mapping

    lines = path.read_text().splitlines()
    if not lines:
        return mapping
    header = _validated_tsv_header(
        path,
        lines[0],
        required_cols=[
            "protein_id",
            "cluster_id",
            "representative_id",
            "cluster_size",
            "motif_iupac",
            "methylation",
            "confidence",
            "label_method",
            "best_subject_id",
            "best_evalue",
            "best_bits",
            "best_pident",
            "best_qcov",
            "best_tcov",
            "support_count",
        ],
    )
    for raw in lines[1:]:
        if not raw:
            continue
        parts = raw.split("\t")
        row = {header[i]: parts[i] if i < len(parts) else "" for i in range(len(header))}
        protein_id = row.get("protein_id", "")
        if not protein_id:
            continue
        mapping[protein_id] = RebaseClusterEntry(
            protein_id=protein_id,
            cluster_id=row.get("cluster_id", ""),
            representative_id=row.get("representative_id", ""),
            cluster_size=_safe_int(row.get("cluster_size", "")),
            motif_iupac=normalize_iupac(row.get("motif_iupac", "")),
            methylation=normalize_methylation(row.get("methylation", "")),
            confidence=row.get("confidence", ""),
            label_method=row.get("label_method", ""),
            best_subject_id=row.get("best_subject_id", ""),
            best_evalue=_optional_float(row.get("best_evalue", "")),
            best_bits=_optional_float(row.get("best_bits", "")),
            best_pident=_optional_float(row.get("best_pident", "")),
            best_qcov=_optional_float(row.get("best_qcov", "")),
            best_tcov=_optional_float(row.get("best_tcov", "")),
            support_count=_safe_int(row.get("support_count", "")),
        )
    return mapping


def choose_passing_hits(
    hits: list[Hit],
    *,
    max_evalue: float,
    min_pident: float,
    min_qcov: float,
    min_tcov: float,
) -> list[Hit]:
    passing = [
        hit
        for hit in hits
        if hit.evalue <= max_evalue
        and hit.pident >= min_pident
        and hit.qcov >= min_qcov
        and hit.tcov >= min_tcov
    ]
    passing.sort(key=lambda hit: (hit.evalue, -hit.bits))
    return passing


def resolve_hit_motif(
    hit: Hit,
    *,
    enzyme_to_motif: dict[str, EnzymeMotifEntry],
    protein_to_motif: dict[str, ProteinMapEntry],
) -> Optional[ResolvedHit]:
    enzyme = enzyme_to_motif.get(hit.target)
    if enzyme is not None and is_informative_iupac(enzyme.motif_iupac):
        resolved = ResolvedHit(
            hit=hit,
            motif_iupac=normalize_iupac(enzyme.motif_iupac),
            methylation=normalize_methylation(enzyme.methylation),
            method="rebase_homology",
            methylation_raw=enzyme.methylation_raw,
            methylation_source=enzyme.methylation_source,
            methylation_conflict=enzyme.methylation_conflict,
        )
        return _apply_named_methylation_fallback(resolved, enzyme.enzyme_id)

    mapped = protein_to_motif.get(hit.target)
    if mapped is not None and is_informative_iupac(mapped.motif_iupac):
        resolved = ResolvedHit(
            hit=hit,
            motif_iupac=normalize_iupac(mapped.motif_iupac),
            methylation=normalize_methylation(mapped.methylation),
            method="rebase_protein_map",
            methylation_raw=mapped.methylation_raw,
            methylation_source=mapped.methylation_source,
            methylation_conflict=mapped.methylation_conflict,
        )
        for name in (mapped.enzyme_id, mapped.matched_name, hit.target):
            enriched = _apply_named_methylation_fallback(resolved, name)
            if enriched.methylation:
                return enriched
        return resolved

    fallback = infer_named_rebase_motif(hit.target)
    if fallback is None:
        return None
    return ResolvedHit(
        hit=hit,
        motif_iupac=normalize_iupac(fallback[0]),
        methylation=fallback[1],
        method="rebase_name_fallback",
        methylation_source="named_enzyme_fallback",
    )


def _apply_named_methylation_fallback(resolved: ResolvedHit, enzyme_name: str) -> ResolvedHit:
    """Fill a missing Dam/Dcm type only when its canonical motif also agrees."""

    if resolved.methylation or resolved.methylation_conflict:
        return resolved
    fallback = infer_named_rebase_motif(enzyme_name)
    if fallback is None:
        return resolved
    fallback_motif, fallback_methylation = fallback
    if canonicalize_iupac_orientation(resolved.motif_iupac) != canonicalize_iupac_orientation(
        fallback_motif
    ):
        return resolved
    return ResolvedHit(
        hit=resolved.hit,
        motif_iupac=resolved.motif_iupac,
        methylation=normalize_methylation(fallback_methylation),
        method=resolved.method,
        methylation_raw=resolved.methylation_raw,
        methylation_source="named_enzyme_fallback",
        methylation_conflict=resolved.methylation_conflict,
    )


def choose_best_resolved_hit(resolved_hits: list[ResolvedHit]) -> Optional[ResolvedHit]:
    """Choose the strongest motif-bearing hit when no consensus is available."""

    if not resolved_hits:
        return None
    return sorted(
        resolved_hits,
        key=lambda resolved: (
            resolved.hit.evalue,
            -resolved.hit.bits,
            -resolved.hit.pident,
            -resolved.hit.qcov,
            -resolved.hit.tcov,
            resolved.hit.target,
        ),
    )[0]


def choose_consensus_hit(resolved_hits: list[ResolvedHit]) -> Optional[ResolvedHit]:
    if len(resolved_hits) < 2:
        return None

    groups: dict[tuple[str, str], list[ResolvedHit]] = {}
    for resolved in resolved_hits:
        key = motif_equivalence_key(resolved.motif_iupac, resolved.methylation)
        groups.setdefault(key, []).append(resolved)

    ranked = sorted(
        groups.items(),
        key=lambda item: (
            -len(item[1]),
            -sum(res.hit.bits for res in item[1]),
            item[0][0],
            item[0][1],
        ),
    )
    best_key, best_hits = ranked[0]
    if len(best_hits) < 2:
        return None

    representative = sorted(
        best_hits,
        key=lambda resolved: (
            resolved.hit.evalue,
            -resolved.hit.bits,
            -resolved.hit.pident,
            -resolved.hit.qcov,
            -resolved.hit.tcov,
        ),
    )[0]
    return ResolvedHit(
        hit=representative.hit,
        motif_iupac=best_key[0],
        methylation=best_key[1],
        method="rebase_consensus",
        methylation_raw=representative.methylation_raw,
        methylation_source=representative.methylation_source,
        methylation_conflict=representative.methylation_conflict,
    )


def infer_rebase_cluster_transfer(
    passing_hits: list[Hit],
    *,
    enzyme_to_motif: dict[str, EnzymeMotifEntry],
    protein_to_motif: dict[str, ProteinMapEntry],
    cluster_labels: dict[str, RebaseClusterEntry],
) -> Optional[RebaseClusterRescue]:
    rescues: list[RebaseClusterRescue] = []
    for hit in passing_hits:
        if resolve_hit_motif(hit, enzyme_to_motif=enzyme_to_motif, protein_to_motif=protein_to_motif) is not None:
            continue
        entry = cluster_labels.get(hit.target)
        if entry is None or not is_informative_iupac(entry.motif_iupac):
            continue
        rescues.append(RebaseClusterRescue(source_hit=hit, entry=entry))
        if len(rescues) >= 5:
            break
    return choose_consensus_rebase_cluster_transfer(rescues)


def choose_consensus_rebase_cluster_transfer(
    rescues: list[RebaseClusterRescue],
) -> Optional[RebaseClusterRescue]:
    if not rescues:
        return None

    groups: dict[tuple[str, str], list[RebaseClusterRescue]] = {}
    for rescue in rescues:
        key = motif_equivalence_key(rescue.entry.motif_iupac, rescue.entry.methylation)
        groups.setdefault(key, []).append(rescue)

    ranked = sorted(
        groups.items(),
        key=lambda item: (
            -len(item[1]),
            -max(max_cluster_confidence_score(rescue.entry.confidence) for rescue in item[1]),
            -sum(rescue.source_hit.bits for rescue in item[1]),
            item[0][0],
            item[0][1],
        ),
    )
    best_key, best_group = ranked[0]
    representative = sorted(
        best_group,
        key=lambda rescue: (
            rescue.source_hit.evalue,
            -rescue.source_hit.bits,
            -rescue.source_hit.pident,
            -rescue.source_hit.qcov,
            -rescue.source_hit.tcov,
        ),
    )[0]
    best_conf = max_cluster_confidence_score(representative.entry.confidence)
    if len(best_group) < 2 and best_conf < 2:
        return None

    return RebaseClusterRescue(
        source_hit=representative.source_hit,
        entry=RebaseClusterEntry(
            protein_id=representative.entry.protein_id,
            cluster_id=representative.entry.cluster_id,
            representative_id=representative.entry.representative_id,
            cluster_size=representative.entry.cluster_size,
            motif_iupac=best_key[0],
            methylation=best_key[1],
            confidence=representative.entry.confidence,
            label_method=representative.entry.label_method,
            best_subject_id=representative.entry.best_subject_id,
            best_evalue=representative.entry.best_evalue,
            best_bits=representative.entry.best_bits,
            best_pident=representative.entry.best_pident,
            best_qcov=representative.entry.best_qcov,
            best_tcov=representative.entry.best_tcov,
            support_count=representative.entry.support_count,
        ),
    )


def infer_rebase_family_transfer(
    passing_hits: list[Hit],
    *,
    enzyme_to_motif: dict[str, EnzymeMotifEntry],
    protein_to_motif: dict[str, ProteinMapEntry],
    rebase_target_sequences: dict[str, str],
    rebase_motif_proteins: Optional[Path],
    blastp_exe: Optional[str],
    max_evalue: float = DEFAULT_THRESHOLDS.family_transfer_max_evalue,
    min_pident: float = DEFAULT_THRESHOLDS.family_transfer_min_pident,
    min_qcov: float = DEFAULT_THRESHOLDS.family_transfer_min_qcov,
    min_tcov: float = DEFAULT_THRESHOLDS.family_transfer_min_tcov,
    min_support: int = DEFAULT_THRESHOLDS.family_transfer_min_support,
) -> Optional[RebaseFamilyRescue]:
    if not passing_hits or rebase_motif_proteins is None or not rebase_motif_proteins.exists():
        return None

    if blastp_exe is None:
        return None

    rescues: list[RebaseFamilyRescue] = []
    unresolved_seen = 0
    for hit in passing_hits:
        if resolve_hit_motif(hit, enzyme_to_motif=enzyme_to_motif, protein_to_motif=protein_to_motif) is not None:
            continue

        query_seq = rebase_target_sequences.get(hit.target, "")
        if not query_seq:
            continue

        rescue = choose_best_rebase_family_neighbor(
            blastp_exe=blastp_exe,
            source_hit=hit,
            query_seq=query_seq,
            subject_faa=rebase_motif_proteins,
            protein_to_motif=protein_to_motif,
            max_evalue=max_evalue,
            min_pident=min_pident,
            min_qcov=min_qcov,
            min_tcov=min_tcov,
        )
        if rescue is not None:
            rescues.append(rescue)

        unresolved_seen += 1
        if unresolved_seen >= 5:
            break

    return choose_consensus_rebase_family_rescue(rescues, min_support=min_support)


def infer_rebase_family_hint(
    passing_hits: list[Hit],
    *,
    enzyme_to_motif: dict[str, EnzymeMotifEntry],
    protein_to_motif: dict[str, ProteinMapEntry],
    rebase_target_sequences: dict[str, str],
    rebase_motif_proteins: Optional[Path],
    blastp_exe: Optional[str],
    max_evalue: float = DEFAULT_THRESHOLDS.family_hint_max_evalue,
    min_bits: float = DEFAULT_THRESHOLDS.family_hint_min_bits,
    min_pident: float = DEFAULT_THRESHOLDS.family_hint_min_pident,
    min_qcov: float = DEFAULT_THRESHOLDS.family_hint_min_qcov,
    min_tcov: float = DEFAULT_THRESHOLDS.family_hint_min_tcov,
) -> Optional[RebaseHint]:
    if not passing_hits or rebase_motif_proteins is None or not rebase_motif_proteins.exists():
        return None

    if blastp_exe is None:
        return None

    hints: list[RebaseHint] = []
    unresolved_seen = 0
    for hit in passing_hits:
        if resolve_hit_motif(hit, enzyme_to_motif=enzyme_to_motif, protein_to_motif=protein_to_motif) is not None:
            continue

        query_seq = rebase_target_sequences.get(hit.target, "")
        if not query_seq:
            continue

        hint = choose_best_rebase_hint_neighbor(
            blastp_exe=blastp_exe,
            source_hit=hit,
            query_seq=query_seq,
            subject_faa=rebase_motif_proteins,
            protein_to_motif=protein_to_motif,
            max_evalue=max_evalue,
            min_bits=min_bits,
            min_pident=min_pident,
            min_qcov=min_qcov,
            min_tcov=min_tcov,
        )
        if hint is not None:
            hints.append(hint)

        unresolved_seen += 1
        if unresolved_seen >= 5:
            break

    return choose_consensus_rebase_hint(hints)


def choose_best_rebase_family_neighbor(
    *,
    blastp_exe: str,
    source_hit: Hit,
    query_seq: str,
    subject_faa: Path,
    protein_to_motif: dict[str, ProteinMapEntry],
    max_evalue: float = DEFAULT_THRESHOLDS.family_transfer_max_evalue,
    min_pident: float = DEFAULT_THRESHOLDS.family_transfer_min_pident,
    min_qcov: float = DEFAULT_THRESHOLDS.family_transfer_min_qcov,
    min_tcov: float = DEFAULT_THRESHOLDS.family_transfer_min_tcov,
) -> Optional[RebaseFamilyRescue]:
    if not query_seq:
        return None

    subject_hits = run_blast_to_subject_fasta(
        blastp_exe=blastp_exe,
        query_id=source_hit.target,
        query_seq=query_seq,
        subject_faa=subject_faa,
        max_target_seqs=10,
        max_evalue=max_evalue,
    )
    best: Optional[RebaseFamilyRescue] = None
    for subject_hit in subject_hits:
        if (
            subject_hit.evalue > max_evalue
            or subject_hit.pident < min_pident
            or subject_hit.qcov < min_qcov
            or subject_hit.tcov < min_tcov
        ):
            continue

        mapped = protein_to_motif.get(subject_hit.subject_id)
        if mapped is None or not is_informative_iupac(mapped.motif_iupac):
            continue

        rescue = RebaseFamilyRescue(
            source_hit=source_hit,
            mapped_subject_id=subject_hit.subject_id,
            motif_iupac=normalize_iupac(mapped.motif_iupac),
            methylation=mapped.methylation,
            evalue=subject_hit.evalue,
            bits=subject_hit.bits,
            pident=subject_hit.pident,
            qcov=subject_hit.qcov,
            tcov=subject_hit.tcov,
        )
        if best is None or (
            rescue.evalue,
            -rescue.bits,
            -rescue.pident,
            -rescue.qcov,
            -rescue.tcov,
        ) < (
            best.evalue,
            -best.bits,
            -best.pident,
            -best.qcov,
            -best.tcov,
        ):
            best = rescue
    return best


def choose_best_rebase_hint_neighbor(
    *,
    blastp_exe: str,
    source_hit: Hit,
    query_seq: str,
    subject_faa: Path,
    protein_to_motif: dict[str, ProteinMapEntry],
    max_evalue: float = DEFAULT_THRESHOLDS.family_hint_max_evalue,
    min_bits: float = DEFAULT_THRESHOLDS.family_hint_min_bits,
    min_pident: float = DEFAULT_THRESHOLDS.family_hint_min_pident,
    min_qcov: float = DEFAULT_THRESHOLDS.family_hint_min_qcov,
    min_tcov: float = DEFAULT_THRESHOLDS.family_hint_min_tcov,
) -> Optional[RebaseHint]:
    if not query_seq:
        return None

    subject_hits = run_blast_to_subject_fasta(
        blastp_exe=blastp_exe,
        query_id=source_hit.target,
        query_seq=query_seq,
        subject_faa=subject_faa,
        max_target_seqs=10,
        max_evalue=max_evalue,
    )
    candidates: list[RebaseHint] = []
    for subject_hit in subject_hits:
        if (
            subject_hit.evalue > max_evalue
            or subject_hit.bits < min_bits
            or subject_hit.pident < min_pident
            or subject_hit.qcov < min_qcov
            or subject_hit.tcov < min_tcov
        ):
            continue

        mapped = protein_to_motif.get(subject_hit.subject_id)
        if mapped is None or not is_informative_iupac(mapped.motif_iupac):
            continue

        candidates.append(
            RebaseHint(
                source_hit=source_hit,
                mapped_subject_id=subject_hit.subject_id,
                motif_iupac=normalize_iupac(mapped.motif_iupac),
                methylation=mapped.methylation,
                evalue=subject_hit.evalue,
                bits=subject_hit.bits,
                pident=subject_hit.pident,
                qcov=subject_hit.qcov,
                tcov=subject_hit.tcov,
            )
        )

    if not candidates:
        return None

    candidates.sort(
        key=lambda hint: (
            hint.evalue,
            -hint.bits,
            -hint.pident,
            -hint.qcov,
            -hint.tcov,
        )
    )
    best = candidates[0]
    second = candidates[1] if len(candidates) > 1 else None
    if second is not None:
        same_label = (
            best.motif_iupac == second.motif_iupac
            and normalize_methylation(best.methylation) == normalize_methylation(second.methylation)
        )
        if not same_label and best.bits < second.bits * 1.03:
            return None
    return best


def run_blast_to_subject_fasta(
    *,
    blastp_exe: str,
    query_id: str,
    query_seq: str,
    subject_faa: Path,
    max_target_seqs: int,
    max_evalue: Optional[float] = None,
) -> list[SubjectHit]:
    with tempfile.TemporaryDirectory(prefix="motif_rebase_family_") as tmpdir:
        query_faa = Path(tmpdir) / "query.faa"
        query_faa.write_text(f">{query_id}\n{query_seq}\n")
        blast_threads = _rebase_family_blast_threads()
        target_args = ["-subject", str(subject_faa)]
        makeblastdb_exe = shutil.which("makeblastdb")
        cached_subject_db = _rebase_family_blast_db_cache_path(subject_faa)
        if cached_subject_db is not None:
            _ensure_rebase_family_blast_db(
                subject_faa=subject_faa,
                subject_db=cached_subject_db,
                makeblastdb_exe=makeblastdb_exe,
            )
            target_args = ["-db", str(cached_subject_db)]
        elif makeblastdb_exe is not None:
            subject_db = Path(tmpdir) / "subject"
            db_proc = subprocess.run(
                [
                    makeblastdb_exe,
                    "-in",
                    str(subject_faa),
                    "-dbtype",
                    "prot",
                    "-out",
                    str(subject_db),
                ],
                capture_output=True,
                text=True,
            )
            if db_proc.returncode != 0:
                raise MtaseMotifError(db_proc.stderr.strip() or "makeblastdb failed")
            target_args = ["-db", str(subject_db)]
        argv = [
            blastp_exe,
            "-query",
            str(query_faa),
            *target_args,
            "-max_target_seqs",
            str(max_target_seqs),
            "-max_hsps",
            "1",
            "-num_threads",
            str(blast_threads),
        ]
        if max_evalue is not None:
            argv.extend(["-evalue", f"{max_evalue:g}"])
        argv.extend(
            [
                "-outfmt",
                "6 qseqid sseqid evalue bitscore pident qcovs slen length",
            ]
        )
        proc = subprocess.run(
            argv,
            capture_output=True,
            text=True,
        )
        if proc.returncode != 0:
            raise MtaseMotifError(
                proc.stderr.strip()
                or (
                    "blastp failed during REBASE family rescue "
                    f"for {query_faa} against {subject_faa}"
                )
            )

    hits: list[SubjectHit] = []
    for raw in proc.stdout.splitlines():
        if not raw.strip():
            continue
        parts = raw.split("\t")
        if len(parts) != 8:
            continue
        try:
            evalue = float(parts[2])
            bits = float(parts[3])
            pident = float(parts[4])
            qcov = float(parts[5])
            slen = float(parts[6])
            alen = float(parts[7])
        except ValueError:
            continue
        tcov = 0.0 if slen <= 0 else (100.0 * alen / slen)
        hits.append(
            SubjectHit(
                subject_id=parts[1],
                evalue=evalue,
                bits=bits,
                pident=pident,
                qcov=qcov,
                tcov=tcov,
            )
        )
    return hits


def _rebase_family_blast_db_cache_path(subject_faa: Path) -> Optional[Path]:
    raw_db = os.environ.get("MTASE_MOTIF_REBASE_FAMILY_BLAST_DB")
    if raw_db:
        return Path(raw_db).expanduser()
    raw_dir = os.environ.get("MTASE_MOTIF_REBASE_FAMILY_BLAST_DB_DIR")
    if not raw_dir:
        return None
    return Path(raw_dir).expanduser() / subject_faa.with_suffix("").name


def _ensure_rebase_family_blast_db(
    *,
    subject_faa: Path,
    subject_db: Path,
    makeblastdb_exe: Optional[str],
) -> None:
    if _blast_db_exists(subject_db):
        return
    if makeblastdb_exe is None:
        raise MtaseMotifError(
            "makeblastdb not found in PATH; cannot build cached REBASE family BLAST DB "
            f"at {subject_db}"
        )
    subject_db.parent.mkdir(parents=True, exist_ok=True)
    db_proc = subprocess.run(
        [
            makeblastdb_exe,
            "-in",
            str(subject_faa),
            "-dbtype",
            "prot",
            "-out",
            str(subject_db),
        ],
        capture_output=True,
        text=True,
    )
    if db_proc.returncode != 0:
        raise MtaseMotifError(db_proc.stderr.strip() or "makeblastdb failed")


def _blast_db_exists(prefix: Path) -> bool:
    return any(Path(str(prefix) + ext).exists() for ext in (".pin", ".psq", ".phr"))


def _rebase_family_blast_threads() -> int:
    raw = os.environ.get("MTASE_MOTIF_REBASE_FAMILY_BLAST_THREADS")
    if raw:
        try:
            threads = int(raw)
        except ValueError as exc:
            raise MtaseMotifError(
                "MTASE_MOTIF_REBASE_FAMILY_BLAST_THREADS must be an integer >= 1"
            ) from exc
        if threads < 1:
            raise MtaseMotifError(
                "MTASE_MOTIF_REBASE_FAMILY_BLAST_THREADS must be an integer >= 1"
            )
        return threads
    return max(1, min(8, os.cpu_count() or 1))


def _can_attempt_rebase_family_search(
    passing_hits: list[Hit],
    *,
    enzyme_to_motif: dict[str, EnzymeMotifEntry],
    protein_to_motif: dict[str, ProteinMapEntry],
    rebase_target_sequences: dict[str, str],
    rebase_motif_proteins: Optional[Path],
) -> bool:
    if rebase_motif_proteins is None or not rebase_motif_proteins.exists():
        return False
    unresolved_seen = 0
    for hit in passing_hits:
        if resolve_hit_motif(hit, enzyme_to_motif=enzyme_to_motif, protein_to_motif=protein_to_motif) is not None:
            continue
        if rebase_target_sequences.get(hit.target, ""):
            return True
        unresolved_seen += 1
        if unresolved_seen >= 5:
            break
    return False


def choose_consensus_rebase_family_rescue(
    rescues: list[RebaseFamilyRescue],
    *,
    min_support: int = DEFAULT_THRESHOLDS.family_transfer_min_support,
) -> Optional[RebaseFamilyRescue]:
    if len(rescues) < min_support:
        return None

    groups: dict[tuple[str, str], list[RebaseFamilyRescue]] = {}
    for rescue in rescues:
        key = motif_equivalence_key(rescue.motif_iupac, rescue.methylation)
        groups.setdefault(key, []).append(rescue)

    ranked = sorted(
        groups.items(),
        key=lambda item: (
            -len(item[1]),
            -sum(rescue.bits for rescue in item[1]),
            item[0][0],
            item[0][1],
        ),
    )
    best_key, best_group = ranked[0]
    if len(best_group) < min_support:
        return None

    representative = sorted(
        best_group,
        key=lambda rescue: (
            rescue.evalue,
            -rescue.bits,
            -rescue.pident,
            -rescue.qcov,
            -rescue.tcov,
        ),
    )[0]
    return RebaseFamilyRescue(
        source_hit=representative.source_hit,
        mapped_subject_id=representative.mapped_subject_id,
        motif_iupac=best_key[0],
        methylation=best_key[1],
        evalue=representative.evalue,
        bits=representative.bits,
        pident=representative.pident,
        qcov=representative.qcov,
        tcov=representative.tcov,
    )


def choose_consensus_rebase_hint(
    hints: list[RebaseHint],
) -> Optional[RebaseHint]:
    if not hints:
        return None

    groups: dict[tuple[str, str], list[RebaseHint]] = {}
    for hint in hints:
        key = motif_equivalence_key(hint.motif_iupac, hint.methylation)
        groups.setdefault(key, []).append(hint)

    ranked = sorted(
        groups.items(),
        key=lambda item: (
            -len(item[1]),
            -sum(hint.bits for hint in item[1]),
            item[0][0],
            item[0][1],
        ),
    )
    best_key, best_group = ranked[0]
    representative = sorted(
        best_group,
        key=lambda hint: (
            hint.evalue,
            -hint.bits,
            -hint.pident,
            -hint.qcov,
            -hint.tcov,
        ),
    )[0]
    return RebaseHint(
        source_hit=representative.source_hit,
        mapped_subject_id=representative.mapped_subject_id,
        motif_iupac=best_key[0],
        methylation=best_key[1],
        evalue=representative.evalue,
        bits=representative.bits,
        pident=representative.pident,
        qcov=representative.qcov,
        tcov=representative.tcov,
    )


def confidence_label(hit: Hit) -> str:
    if hit.evalue <= 1e-50 and hit.pident >= 50 and hit.qcov >= 80 and hit.tcov >= 80:
        return "high"
    if hit.evalue <= 1e-20 and hit.pident >= 30 and hit.qcov >= 70 and hit.tcov >= 70:
        return "medium"
    return "low"


def confidence_from_rebase_family_rescue(rescue: RebaseFamilyRescue) -> str:
    if rescue.pident >= 65.0 and rescue.qcov >= 90.0 and rescue.tcov >= 90.0:
        return "high"
    if rescue.pident >= 50.0 and rescue.qcov >= 80.0 and rescue.tcov >= 80.0:
        return "medium"
    return "low"


def confidence_from_rebase_hint(hint: RebaseHint) -> str:
    if hint.bits >= 90.0 and hint.pident >= 28.0 and hint.qcov >= 90.0:
        return "medium"
    return "low"


def max_cluster_confidence_score(confidence: str) -> int:
    value = confidence.strip().lower()
    if value == "high":
        return 2
    if value == "medium":
        return 1
    return 0


def infer_named_rebase_motif(target_id: str) -> Optional[tuple[str, str]]:
    name = target_id.lower()
    if "dcm" in name:
        return ("CCWGG", "m5C")
    if "dam" in name:
        return ("GATC", "m6A")
    return None


def _percent_if_fraction(value: float) -> float:
    if 0.0 <= value < 1.0:
        return value * 100.0
    return value


def _optional_float(value: str) -> Optional[float]:
    text = value.strip()
    if not text:
        return None
    try:
        return float(text)
    except ValueError:
        return None


def _format_optional_float(value: Optional[float]) -> str:
    if value is None:
        return ""
    return f"{value:g}"


def _safe_int(value: str) -> int:
    text = value.strip()
    if not text:
        return 0
    try:
        return int(float(text))
    except ValueError:
        return 0
