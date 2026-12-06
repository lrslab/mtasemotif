from __future__ import annotations

import json
import logging
import shutil
import subprocess
from dataclasses import asdict, dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Optional

from mtase_motif import __version__
from mtase_motif.candidate_discovery import build_candidates
from mtase_motif.config import RunConfig
from mtase_motif.contribution import write_db_contribution
from mtase_motif.motif_inference import infer_motifs
from mtase_motif.motif_linking import (
    extract_candidate_neighborhood_proteins,
    load_known_motifs,
)
from mtase_motif.pipeline_support import (
    extract_candidate_proteins,
    write_placeholder_gff,
)
from mtase_motif.rebase_search import search_rebase
from mtase_motif.result_schema import (
    RESULT_SCHEMA_VERSION,
    write_methylation_support_table,
    write_motif_loci_table,
    write_results_table,
)
from mtase_motif.scanning import scan_and_summarize
from mtase_motif.util import MtaseMotifError, sha256_file, which


@dataclass(frozen=True)
class RunContext:
    cfg: RunConfig
    work_dir: Path
    artifacts_dir: Path
    pfam_subset: Path
    tigr_subset: Optional[Path]
    rebase_version_dir: Path
    rebase_enzymes: Path
    rebase_proteins: Path
    rebase_protein_map: Optional[Path]
    rebase_cluster_labels: Optional[Path]
    rebase_motif_proteins: Optional[Path]
    mmseqs_db: Path
    blast_db: Path
    expanded_characterized_proteins: Optional[Path]
    expanded_characterized_map: Optional[Path]
    expanded_characterized_mmseqs_db: Path
    expanded_characterized_blast_db: Path
    expanded_type_iii_m_proteins: Optional[Path]
    expanded_type_iii_m_mmseqs_db: Path
    expanded_type_iii_m_blast_db: Path
    expanded_type_iii_r_proteins: Optional[Path]
    expanded_type_iii_r_mmseqs_db: Path
    expanded_type_iii_r_blast_db: Path
    proteins_faa: Path
    gff_path: Path
    pfam_domtbl: Path
    pfam_log: Path
    tigr_domtbl: Path
    tigr_log: Path
    candidates_tsv: Path
    rebase_all_search_tsv: Path
    candidate_proteins_faa: Path
    rebase_search_tsv: Path
    known_neighborhood_proteins_faa: Path
    known_characterized_search_tsv: Path
    known_type_iii_m_search_tsv: Path
    known_type_iii_r_search_tsv: Path
    results_tsv: Path
    motif_calls_tsv: Path
    motif_assignment_tsv: Path
    methylation_support_detail_tsv: Path
    known_motif_links_tsv: Path
    motif_loci_tsv: Path
    db_contribution_tsv: Path
    run_manifest_json: Path
    summary_tsv: Path


@dataclass(frozen=True)
class FastaStats:
    records: int
    residues: int


@dataclass(frozen=True)
class RunSummary:
    candidates: int
    motif_calls: int
    linked: int
    ambiguous: int
    unresolved: int
    primary_motifs: int
    hint_only_motifs: int
    attention_required: int


def validate_fasta_file(path: Path, *, label: str) -> FastaStats:
    """Validate the small amount of FASTA structure the pipeline relies on.

    Sequence content is intentionally not restricted to a narrow alphabet: real
    assemblies and protein callers commonly retain ambiguity symbols.  IDs are
    required to be unique and path-safe because candidate IDs become output
    directory names later in the run.
    """

    if not path.exists():
        raise MtaseMotifError(f"{label} does not exist: {path}")
    if not path.is_file():
        raise MtaseMotifError(f"{label} must be a FASTA file, not a directory: {path}")

    records = 0
    residues = 0
    seen_ids: set[str] = set()
    current_id: Optional[str] = None
    current_has_sequence = False

    try:
        with path.open("r", encoding="utf-8") as handle:
            for line_no, raw in enumerate(handle, start=1):
                line = raw.strip()
                if line_no == 1:
                    line = line.lstrip("\ufeff")
                if not line or line.startswith(";"):
                    continue
                if line.startswith(">"):
                    if current_id is not None and not current_has_sequence:
                        raise MtaseMotifError(
                            f"Malformed {label} at {path}:{line_no}: "
                            f"record {current_id!r} has no sequence"
                        )
                    header = line[1:].strip()
                    if not header:
                        raise MtaseMotifError(
                            f"Malformed {label} at {path}:{line_no}: empty FASTA header"
                        )
                    seq_id = header.split()[0]
                    if seq_id in {".", ".."} or "/" in seq_id or "\\" in seq_id:
                        raise MtaseMotifError(
                            f"Malformed {label} at {path}:{line_no}: FASTA identifier "
                            f"{seq_id!r} is not path-safe (slashes and '.'/'..' are not allowed)"
                        )
                    if seq_id in seen_ids:
                        raise MtaseMotifError(
                            f"Malformed {label} at {path}:{line_no}: duplicate FASTA "
                            f"identifier {seq_id!r}"
                        )
                    seen_ids.add(seq_id)
                    current_id = seq_id
                    current_has_sequence = False
                    records += 1
                    continue
                if current_id is None:
                    raise MtaseMotifError(
                        f"Malformed {label} at {path}:{line_no}: sequence appears before "
                        "the first FASTA header"
                    )
                sequence = "".join(line.split())
                if sequence:
                    residues += len(sequence)
                    current_has_sequence = True
    except UnicodeDecodeError as exc:
        raise MtaseMotifError(f"{label} is not a UTF-8 text FASTA: {path}") from exc
    except OSError as exc:
        raise MtaseMotifError(f"Could not read {label} {path}: {exc}") from exc

    if records == 0:
        raise MtaseMotifError(f"{label} contains no FASTA records: {path}")
    if current_id is not None and not current_has_sequence:
        raise MtaseMotifError(
            f"Malformed {label} at {path}: record {current_id!r} has no sequence"
        )
    return FastaStats(records=records, residues=residues)


def validate_run_inputs(cfg: RunConfig) -> dict[str, FastaStats]:
    stats = {"genome": validate_fasta_file(cfg.genome_fasta, label="Genome FASTA")}
    if cfg.proteins_faa is not None:
        stats["proteins"] = validate_fasta_file(cfg.proteins_faa, label="Proteins FASTA")
    if cfg.out_dir.exists() and not cfg.out_dir.is_dir():
        raise MtaseMotifError(f"--out must be a directory path, not a file: {cfg.out_dir}")
    if cfg.db_dir.exists() and not cfg.db_dir.is_dir():
        raise MtaseMotifError(f"--db-dir must be a directory path, not a file: {cfg.db_dir}")
    if cfg.known_motifs_tsv is not None:
        load_known_motifs(cfg.known_motifs_tsv)
    return stats


def summarize_pipeline_outputs(ctx: RunContext) -> RunSummary:
    """Validate core result tables and return user-facing completion counts."""

    candidate_rows = _read_required_tsv(ctx.candidates_tsv, ["candidate_id"])
    result_rows = _read_required_tsv(
        ctx.results_tsv,
        [
            "candidate_id",
            "motif_iupac",
            "assignment_state",
            "assignment_method",
            "qc_status",
        ],
    )
    assignment_rows = _read_required_tsv(
        ctx.motif_assignment_tsv,
        ["candidate_id", "assignment_state", "assignment_role"],
    )
    _read_required_tsv(ctx.db_contribution_tsv, ["source_combo", "candidates"])

    candidate_ids = _unique_nonempty_ids(candidate_rows, ctx.candidates_tsv)
    result_ids = _unique_nonempty_ids(result_rows, ctx.results_tsv)
    assignment_ids = {
        row.get("candidate_id", "").strip()
        for row in assignment_rows
        if row.get("candidate_id", "").strip()
    }
    if candidate_ids != result_ids:
        raise MtaseMotifError(
            "Pipeline output validation failed: candidate IDs in results.tsv do not "
            "match the candidate-detail table"
        )
    if candidate_ids != assignment_ids:
        raise MtaseMotifError(
            "Pipeline output validation failed: candidate IDs in "
            "details/motif_assignments.tsv do not match details/mtase_candidates.tsv"
        )

    for candidate_id in candidate_ids:
        motif_dir = ctx.artifacts_dir / candidate_id / "motif"
        for filename in ("consensus.txt", "pwm.meme"):
            path = motif_dir / filename
            if not path.is_file():
                raise MtaseMotifError(
                    f"Pipeline output validation failed: missing candidate motif output {path}"
                )

    if not ctx.run_manifest_json.is_file():
        raise MtaseMotifError(
            f"Pipeline output validation failed: missing {ctx.run_manifest_json}"
        )
    try:
        metrics = json.loads(ctx.run_manifest_json.read_text())
    except (OSError, json.JSONDecodeError) as exc:
        raise MtaseMotifError(
            f"Pipeline output validation failed: unreadable JSON {ctx.run_manifest_json}: {exc}"
        ) from exc
    try:
        metric_candidate_count = int(metrics.get("total_candidates", -1))
    except (TypeError, ValueError) as exc:
        raise MtaseMotifError(
            "Pipeline output validation failed: run_manifest.json total_candidates "
            "must be an integer"
        ) from exc
    if metric_candidate_count != len(candidate_ids):
        raise MtaseMotifError(
            "Pipeline output validation failed: run_manifest.json total_candidates does not "
            "match details/mtase_candidates.tsv"
        )

    if ctx.cfg.list_loci:
        summary_rows = _read_required_tsv(
            ctx.motif_loci_tsv,
            ["candidate_id", "scan_state", "motif_site_count"],
        )
        summary_ids = _unique_nonempty_ids(summary_rows, ctx.motif_loci_tsv)
        if summary_ids != candidate_ids:
            raise MtaseMotifError(
                "Pipeline output validation failed: candidate IDs in "
                "details/motif_loci.tsv "
                "do not match details/mtase_candidates.tsv"
            )
    if ctx.cfg.methylation_support_tsv is not None:
        support_rows = _read_required_tsv(
            ctx.methylation_support_detail_tsv,
            ["candidate_id", "methylation_support_state"],
        )
        support_ids = _unique_nonempty_ids(
            support_rows, ctx.methylation_support_detail_tsv
        )
        if support_ids != candidate_ids:
            raise MtaseMotifError(
                "Pipeline output validation failed: candidate IDs in "
                "details/methylation_support.tsv do not match "
                "details/mtase_candidates.tsv"
            )
    if ctx.cfg.known_motifs_tsv is not None:
        link_rows = _read_required_tsv(
            ctx.known_motif_links_tsv,
            [
                "known_motif_id",
                "observed_motif_iupac",
                "candidate_id",
                "rank",
                "link_state",
                "link_confidence",
            ],
        )
        expected_motif_ids = {
            motif.motif_id for motif in load_known_motifs(ctx.cfg.known_motifs_tsv)
        }
        observed_motif_ids = {
            row.get("known_motif_id", "").strip()
            for row in link_rows
            if row.get("known_motif_id", "").strip()
        }
        if observed_motif_ids != expected_motif_ids:
            raise MtaseMotifError(
                "Pipeline output validation failed: known motif IDs in "
                "details/known_motif_links.tsv do not match --known-motifs"
            )
        linked_candidate_ids = {
            row.get("candidate_id", "").strip()
            for row in link_rows
            if row.get("candidate_id", "").strip()
        }
        if not linked_candidate_ids <= candidate_ids:
            raise MtaseMotifError(
                "Pipeline output validation failed: details/known_motif_links.tsv "
                "contains an unknown candidate_id"
            )

    state_counts = {"linked": 0, "ambiguous": 0, "unresolved": 0}
    primary_motifs = 0
    hint_only_motifs = 0
    attention_required = 0
    for row in result_rows:
        state = row.get("assignment_state", "").strip()
        if state not in state_counts:
            raise MtaseMotifError(
                f"Pipeline output validation failed: unknown assignment_state {state!r} "
                f"for candidate {row.get('candidate_id', '')!r}"
            )
        state_counts[state] += 1
        if row.get("motif_iupac", "").strip():
            primary_motifs += 1
        elif state == "ambiguous":
            hint_only_motifs += 1
        if row.get("qc_status", "").strip() != "pass":
            attention_required += 1

    return RunSummary(
        candidates=len(candidate_ids),
        motif_calls=len(result_rows),
        linked=state_counts["linked"],
        ambiguous=state_counts["ambiguous"],
        unresolved=state_counts["unresolved"],
        primary_motifs=primary_motifs,
        hint_only_motifs=hint_only_motifs,
        attention_required=attention_required,
    )


def _read_required_tsv(path: Path, required_columns: list[str]) -> list[dict[str, str]]:
    if not path.is_file():
        raise MtaseMotifError(f"Pipeline output validation failed: missing {path}")
    try:
        lines = path.read_text().splitlines()
    except OSError as exc:
        raise MtaseMotifError(f"Pipeline output validation failed: could not read {path}: {exc}") from exc
    if not lines or not lines[0].strip():
        raise MtaseMotifError(f"Pipeline output validation failed: empty TSV {path}")
    header = lines[0].split("\t")
    missing = [column for column in required_columns if column not in header]
    if missing:
        raise MtaseMotifError(
            f"Pipeline output validation failed: {path} is missing column(s): "
            + ", ".join(missing)
        )
    rows: list[dict[str, str]] = []
    for raw in lines[1:]:
        if not raw.strip():
            continue
        parts = raw.split("\t")
        rows.append({column: parts[idx] if idx < len(parts) else "" for idx, column in enumerate(header)})
    return rows


def _unique_nonempty_ids(rows: list[dict[str, str]], path: Path) -> set[str]:
    ids: set[str] = set()
    for row in rows:
        candidate_id = row.get("candidate_id", "").strip()
        if not candidate_id:
            raise MtaseMotifError(
                f"Pipeline output validation failed: blank candidate_id in {path}"
            )
        if candidate_id in ids:
            raise MtaseMotifError(
                f"Pipeline output validation failed: duplicate candidate_id {candidate_id!r} in {path}"
            )
        ids.add(candidate_id)
    return ids


def resolve_run_context(cfg: RunConfig) -> RunContext:
    work_dir = cfg.out_dir / "work"
    artifacts_dir = cfg.out_dir / "artifacts"
    pfam_subset = cfg.db_dir / "hmms" / "pfam" / "subset.hmm"
    tigr_path = cfg.db_dir / "hmms" / "tigrfams" / "subset.hmm"
    tigr_subset = tigr_path if tigr_path.exists() else None

    rebase_dir = cfg.db_dir / "rebase"
    rebase_versions = sorted([path for path in rebase_dir.iterdir() if path.is_dir()]) if rebase_dir.exists() else []
    if not rebase_versions:
        raise MtaseMotifError(
            f"No REBASE versions found under: {rebase_dir}\n"
            "Run: mtase-motif db fetch rebase"
        )
    rebase_version_dir = rebase_versions[-1]
    rebase_enzymes = rebase_version_dir / "rebase_enzymes.tsv"
    rebase_proteins = rebase_version_dir / "rebase_proteins.faa"
    rebase_protein_map = _optional_existing_path(rebase_version_dir / "rebase_protein_map.tsv")
    rebase_cluster_labels = _optional_existing_path(rebase_version_dir / "rebase_cluster_labels.tsv")
    rebase_motif_proteins = _optional_existing_path(rebase_version_dir / "rebase_motif_proteins.faa")
    mmseqs_db = rebase_version_dir / "mmseqs" / "rebase_proteins"
    blast_db = rebase_version_dir / "blast" / "rebase_proteins"
    expanded_dir = rebase_version_dir / "expanded"
    expanded_characterized_proteins = _first_existing_path(
        expanded_dir / "characterized_mtases.faa",
        expanded_dir / "protein_mini_reg.faa",
    )
    expanded_characterized_map = _optional_existing_path(
        expanded_dir / "characterized_mtase_map.tsv"
    )
    expanded_type_iii_m_proteins = _first_existing_path(
        expanded_dir / "type_iii_m.faa",
        expanded_dir / "all_type_iii_m.faa",
    )
    expanded_type_iii_r_proteins = _first_existing_path(
        expanded_dir / "type_iii_r.faa",
        expanded_dir / "all_type_iii_r.faa",
    )
    expanded_characterized_mmseqs_db = _first_existing_db_prefix(
        [
            expanded_dir / "mmseqs" / "characterized_mtases",
            expanded_dir / "mmseqs" / "protein_mini_reg",
        ],
        kind="mmseqs",
    ) or (expanded_dir / "mmseqs" / "characterized_mtases")
    expanded_characterized_blast_db = _first_existing_db_prefix(
        [
            expanded_dir / "blast" / "characterized_mtases",
            expanded_dir / "protein_mini_reg",
        ],
        kind="blast",
    ) or (expanded_dir / "blast" / "characterized_mtases")
    expanded_type_iii_m_mmseqs_db = _first_existing_db_prefix(
        [
            expanded_dir / "mmseqs" / "type_iii_m",
            expanded_dir / "mmseqs" / "all_type_iii_m",
        ],
        kind="mmseqs",
    ) or (expanded_dir / "mmseqs" / "type_iii_m")
    expanded_type_iii_m_blast_db = _first_existing_db_prefix(
        [
            expanded_dir / "blast" / "type_iii_m",
            expanded_dir / "all_type_iii_m",
        ],
        kind="blast",
    ) or (expanded_dir / "blast" / "type_iii_m")
    expanded_type_iii_r_mmseqs_db = _first_existing_db_prefix(
        [
            expanded_dir / "mmseqs" / "type_iii_r",
            expanded_dir / "mmseqs" / "all_type_iii_r",
        ],
        kind="mmseqs",
    ) or (expanded_dir / "mmseqs" / "type_iii_r")
    expanded_type_iii_r_blast_db = _first_existing_db_prefix(
        [
            expanded_dir / "blast" / "type_iii_r",
            expanded_dir / "all_type_iii_r_v2",
            expanded_dir / "all_type_iii_r",
        ],
        kind="blast",
    ) or (expanded_dir / "blast" / "type_iii_r")
    proteins_faa = cfg.proteins_faa or (work_dir / "prodigal" / "proteins.faa")
    gff_path = work_dir / "prodigal" / "genes.gff"

    return RunContext(
        cfg=cfg,
        work_dir=work_dir,
        artifacts_dir=artifacts_dir,
        pfam_subset=pfam_subset,
        tigr_subset=tigr_subset,
        rebase_version_dir=rebase_version_dir,
        rebase_enzymes=rebase_enzymes,
        rebase_proteins=rebase_proteins,
        rebase_protein_map=rebase_protein_map,
        rebase_cluster_labels=rebase_cluster_labels,
        rebase_motif_proteins=rebase_motif_proteins,
        mmseqs_db=mmseqs_db,
        blast_db=blast_db,
        expanded_characterized_proteins=expanded_characterized_proteins,
        expanded_characterized_map=expanded_characterized_map,
        expanded_characterized_mmseqs_db=expanded_characterized_mmseqs_db,
        expanded_characterized_blast_db=expanded_characterized_blast_db,
        expanded_type_iii_m_proteins=expanded_type_iii_m_proteins,
        expanded_type_iii_m_mmseqs_db=expanded_type_iii_m_mmseqs_db,
        expanded_type_iii_m_blast_db=expanded_type_iii_m_blast_db,
        expanded_type_iii_r_proteins=expanded_type_iii_r_proteins,
        expanded_type_iii_r_mmseqs_db=expanded_type_iii_r_mmseqs_db,
        expanded_type_iii_r_blast_db=expanded_type_iii_r_blast_db,
        proteins_faa=proteins_faa,
        gff_path=gff_path,
        pfam_domtbl=work_dir / "hmmer" / "pfam.domtblout",
        pfam_log=work_dir / "hmmer" / "pfam.hmmscan.txt",
        tigr_domtbl=work_dir / "hmmer" / "tigrfams.domtblout",
        tigr_log=work_dir / "hmmer" / "tigrfams.hmmsearch.txt",
        candidates_tsv=cfg.out_dir / "details" / "mtase_candidates.tsv",
        rebase_all_search_tsv=work_dir / "candidates" / "rebase_all_search.tsv",
        candidate_proteins_faa=work_dir / "motifs" / "mtase_candidates.faa",
        rebase_search_tsv=work_dir / "motifs" / "rebase_search.tsv",
        known_neighborhood_proteins_faa=(
            work_dir / "known_motifs" / "candidate_neighborhoods.faa"
        ),
        known_characterized_search_tsv=(
            work_dir / "known_motifs" / "characterized_mtases.tsv"
        ),
        known_type_iii_m_search_tsv=(
            work_dir / "known_motifs" / "type_iii_m.tsv"
        ),
        known_type_iii_r_search_tsv=(
            work_dir / "known_motifs" / "type_iii_r.tsv"
        ),
        results_tsv=cfg.out_dir / "results.tsv",
        motif_calls_tsv=work_dir / "motifs" / "motif_calls.tsv",
        motif_assignment_tsv=cfg.out_dir / "details" / "motif_assignments.tsv",
        methylation_support_detail_tsv=(
            cfg.out_dir / "details" / "methylation_support.tsv"
        ),
        known_motif_links_tsv=cfg.out_dir / "details" / "known_motif_links.tsv",
        motif_loci_tsv=cfg.out_dir / "details" / "motif_loci.tsv",
        db_contribution_tsv=work_dir / "summary" / "db_contribution.tsv",
        run_manifest_json=cfg.out_dir / "run_manifest.json",
        summary_tsv=work_dir / "loci" / "summary.tsv",
    )


def build_run_plan(ctx: RunContext) -> list[str]:
    steps = [
        "Use provided proteins" if ctx.cfg.proteins_faa is not None
        else f"Call genes with Prodigal (genetic code {ctx.cfg.genetic_code})",
        "Scan proteins against the Pfam MTase subset",
        "Scan proteins against the TIGRFAMs subset" if ctx.tigr_subset is not None else "Skip TIGRFAMs scan",
        "Search whole proteome against the REBASE protein index",
        "Build and classify MTase candidates",
    ]
    steps.extend(
        [
            "Extract candidate protein sequences",
            "Search candidates against the REBASE protein index",
        ]
    )
    if ctx.cfg.known_motifs_tsv is not None:
        steps.extend(
            [
                "Search candidates against characterized REBASE MTases",
                "Search Type III M proteins and neighboring Type III R partners",
                "Reverse-link known motifs to ranked enzyme candidates",
            ]
        )
    steps.extend(
        [
            "Infer motifs from REBASE and optional methylation evidence",
            "Summarize database source contribution",
        ]
    )
    if ctx.cfg.list_loci:
        steps.append("Scan assigned motifs across the genome with FIMO and write locus/QC outputs")
    return steps


def run_pipeline(
    ctx: RunContext,
    *,
    jobs: int = 1,
    dry_run: bool = False,
    logger: Optional[logging.Logger] = None,
) -> list[str]:
    plan = build_run_plan(ctx)
    if dry_run:
        return plan

    if ctx.cfg.known_motifs_tsv is not None:
        _validate_known_motif_resources(ctx)

    log = logger or logging.getLogger("mtase_motif.runner")
    _log_step(log, "gene_calling", ctx.cfg.proteins_faa or ctx.cfg.genome_fasta)
    if ctx.cfg.proteins_faa is None:
        _run_prodigal(
            genome=ctx.cfg.genome_fasta,
            proteins_out=ctx.proteins_faa,
            gff_out=ctx.gff_path,
            genetic_code=ctx.cfg.genetic_code,
        )
    else:
        write_placeholder_gff(ctx.gff_path)

    _log_step(log, "hmmscan_pfam", ctx.pfam_subset)
    _run_hmmscan(
        hmm_path=ctx.pfam_subset,
        proteins_faa=ctx.proteins_faa,
        domtbl_out=ctx.pfam_domtbl,
        log_out=ctx.pfam_log,
        threads=jobs,
    )

    if ctx.tigr_subset is not None:
        _log_step(log, "hmmsearch_tigrfams", ctx.tigr_subset)
        _run_hmmsearch(
            hmm_path=ctx.tigr_subset,
            proteins_faa=ctx.proteins_faa,
            domtbl_out=ctx.tigr_domtbl,
            log_out=ctx.tigr_log,
            threads=jobs,
        )
    else:
        _write_skipped_tigr_outputs(ctx.tigr_domtbl, ctx.tigr_log)

    _log_step(log, "rebase_all_search", ctx.rebase_all_search_tsv)
    search_rebase(
        query_faa=ctx.proteins_faa,
        out_tsv=ctx.rebase_all_search_tsv,
        mmseqs_db=ctx.mmseqs_db,
        blast_db=ctx.blast_db,
        threads=jobs,
        max_evalue=1e-20,
        backend=ctx.cfg.rebase_search_backend,
    )

    _log_step(log, "build_candidates", ctx.candidates_tsv)
    build_candidates(
        pfam_domtbl_path=ctx.pfam_domtbl,
        tigr_domtbl_path=ctx.tigr_domtbl,
        gff_path=ctx.gff_path,
        out_path=ctx.candidates_tsv,
        proteins_faa=ctx.proteins_faa,
        rebase_proteins=ctx.rebase_proteins,
        rebase_search_tsv=ctx.rebase_all_search_tsv,
        candidate_rescue_work_dir=ctx.work_dir / "candidate_rescue",
    )

    _log_step(log, "extract_candidate_proteins", ctx.candidate_proteins_faa)
    extract_candidate_proteins(
        proteins_faa=ctx.proteins_faa,
        candidates_tsv=ctx.candidates_tsv,
        out_faa=ctx.candidate_proteins_faa,
    )

    thresholds = ctx.cfg.motif_thresholds()

    _log_step(log, "rebase_search", ctx.rebase_search_tsv)
    search_rebase(
        query_faa=ctx.candidate_proteins_faa,
        out_tsv=ctx.rebase_search_tsv,
        mmseqs_db=ctx.mmseqs_db,
        blast_db=ctx.blast_db,
        threads=jobs,
        max_evalue=thresholds.max_evalue,
        backend=ctx.cfg.rebase_search_backend,
    )

    if ctx.cfg.known_motifs_tsv is not None:
        assert ctx.expanded_characterized_proteins is not None
        assert ctx.expanded_type_iii_m_proteins is not None
        assert ctx.expanded_type_iii_r_proteins is not None
        _log_step(
            log,
            "known_motif_neighborhood_proteins",
            ctx.known_neighborhood_proteins_faa,
        )
        extract_candidate_neighborhood_proteins(
            proteins_faa=ctx.proteins_faa,
            candidates_tsv=ctx.candidates_tsv,
            gff_path=ctx.gff_path,
            out_faa=ctx.known_neighborhood_proteins_faa,
            window_bp=5_000,
        )
        _log_step(
            log,
            "known_motif_characterized_search",
            ctx.known_characterized_search_tsv,
        )
        search_rebase(
            query_faa=ctx.candidate_proteins_faa,
            out_tsv=ctx.known_characterized_search_tsv,
            mmseqs_db=ctx.expanded_characterized_mmseqs_db,
            blast_db=ctx.expanded_characterized_blast_db,
            threads=jobs,
            max_target_seqs=250,
            max_evalue=1e-3,
            backend=ctx.cfg.rebase_search_backend,
        )
        _log_step(log, "known_motif_type_iii_m_search", ctx.known_type_iii_m_search_tsv)
        search_rebase(
            query_faa=ctx.candidate_proteins_faa,
            out_tsv=ctx.known_type_iii_m_search_tsv,
            mmseqs_db=ctx.expanded_type_iii_m_mmseqs_db,
            blast_db=ctx.expanded_type_iii_m_blast_db,
            threads=jobs,
            max_target_seqs=50,
            max_evalue=1e-10,
            backend=ctx.cfg.rebase_search_backend,
        )
        _log_step(log, "known_motif_type_iii_r_search", ctx.known_type_iii_r_search_tsv)
        search_rebase(
            query_faa=ctx.known_neighborhood_proteins_faa,
            out_tsv=ctx.known_type_iii_r_search_tsv,
            mmseqs_db=ctx.expanded_type_iii_r_mmseqs_db,
            blast_db=ctx.expanded_type_iii_r_blast_db,
            threads=jobs,
            max_target_seqs=20,
            max_evalue=1e-20,
            backend=ctx.cfg.rebase_search_backend,
        )

    _log_step(log, "motif_inference", ctx.motif_calls_tsv)
    infer_motifs(
        candidates_tsv=ctx.candidates_tsv,
        search_tsv=ctx.rebase_search_tsv,
        enzymes_tsv=ctx.rebase_enzymes,
        out_calls=ctx.motif_calls_tsv,
        assignment_out=ctx.motif_assignment_tsv,
        candidate_proteins=ctx.candidate_proteins_faa,
        artifacts_dir=ctx.artifacts_dir,
        locus_search_tsv=ctx.rebase_all_search_tsv,
        protein_map_tsv=ctx.rebase_protein_map,
        cluster_labels_tsv=ctx.rebase_cluster_labels,
        rebase_proteins=ctx.rebase_proteins,
        rebase_motif_proteins=ctx.rebase_motif_proteins,
        methylation_support_tsv=ctx.cfg.methylation_support_tsv,
        methylation_rescue_unresolved=ctx.cfg.methylation_rescue_unresolved,
        known_motifs_tsv=ctx.cfg.known_motifs_tsv,
        known_motif_policy=ctx.cfg.known_motif_policy,
        known_motif_max_depth=ctx.cfg.known_motif_max_depth,
        known_motif_links_out=ctx.known_motif_links_tsv,
        characterized_search_tsv=(
            ctx.known_characterized_search_tsv
            if ctx.cfg.known_motifs_tsv is not None
            else None
        ),
        characterized_proteins_faa=(
            ctx.expanded_characterized_proteins
            if ctx.cfg.known_motifs_tsv is not None
            else None
        ),
        characterized_map_tsv=ctx.expanded_characterized_map,
        type_iii_m_search_tsv=(
            ctx.known_type_iii_m_search_tsv
            if ctx.cfg.known_motifs_tsv is not None
            else None
        ),
        type_iii_r_search_tsv=(
            ctx.known_type_iii_r_search_tsv
            if ctx.cfg.known_motifs_tsv is not None
            else None
        ),
        gff_path=ctx.gff_path,
        max_evalue=thresholds.max_evalue,
        min_pident=thresholds.min_pident,
        min_qcov=thresholds.min_qcov,
        min_tcov=thresholds.min_tcov,
        related_min_pident=thresholds.related_min_pident,
        related_min_qcov=thresholds.related_min_qcov,
        related_min_tcov=thresholds.related_min_tcov,
        family_transfer_max_evalue=thresholds.family_transfer_max_evalue,
        family_transfer_min_pident=thresholds.family_transfer_min_pident,
        family_transfer_min_qcov=thresholds.family_transfer_min_qcov,
        family_transfer_min_tcov=thresholds.family_transfer_min_tcov,
        family_transfer_min_support=thresholds.family_transfer_min_support,
        family_hint_max_evalue=thresholds.family_hint_max_evalue,
        family_hint_min_bits=thresholds.family_hint_min_bits,
        family_hint_min_pident=thresholds.family_hint_min_pident,
        family_hint_min_qcov=thresholds.family_hint_min_qcov,
        family_hint_min_tcov=thresholds.family_hint_min_tcov,
    )

    _log_step(log, "db_contribution", ctx.db_contribution_tsv)
    write_db_contribution(
        candidates_tsv=ctx.candidates_tsv,
        motif_calls_tsv=ctx.motif_calls_tsv,
        out_tsv=ctx.db_contribution_tsv,
        metrics_json=ctx.run_manifest_json,
    )

    if ctx.cfg.list_loci:
        _log_step(log, "scan_loci_and_qc", ctx.summary_tsv)
        scan_and_summarize(
            genome_fa=ctx.cfg.genome_fasta,
            candidates_tsv=ctx.candidates_tsv,
            motifs_tsv=ctx.motif_calls_tsv,
            out_summary=ctx.summary_tsv,
            artifacts_dir=ctx.artifacts_dir,
            work_dir=ctx.work_dir / "fimo",
            fimo_thresh=1e-4,
            bg_order=0,
        )
        write_motif_loci_table(
            loci_summary_tsv=ctx.summary_tsv,
            out_tsv=ctx.motif_loci_tsv,
        )
    if ctx.cfg.methylation_support_tsv is not None:
        _log_step(
            log,
            "write_methylation_support_details",
            ctx.methylation_support_detail_tsv,
        )
        write_methylation_support_table(
            motif_calls_tsv=ctx.motif_calls_tsv,
            out_tsv=ctx.methylation_support_detail_tsv,
        )
    _log_step(log, "write_results", ctx.results_tsv)
    write_results_table(
        candidates_tsv=ctx.candidates_tsv,
        motif_calls_tsv=ctx.motif_calls_tsv,
        out_tsv=ctx.results_tsv,
        loci_summary_tsv=ctx.summary_tsv if ctx.cfg.list_loci else None,
    )
    write_run_manifest(ctx, jobs=jobs)
    return plan


def write_run_manifest(ctx: RunContext, *, jobs: int) -> None:
    """Finalize a compact reproducibility record for the completed run."""

    try:
        data = json.loads(ctx.run_manifest_json.read_text())
    except (OSError, json.JSONDecodeError):
        data = {}

    def input_record(path: Optional[Path]) -> dict[str, object] | None:
        if path is None:
            return None
        return {
            "name": path.name,
            "sha256": sha256_file(path) if path.is_file() else "",
            "size_bytes": path.stat().st_size if path.is_file() else 0,
        }

    db_manifest = ctx.cfg.db_dir / "manifest.json"
    rebase_manifest = ctx.rebase_version_dir / "manifest.json"
    tools = {
        name: _tool_record(name)
        for name in (
            "prodigal",
            "hmmscan",
            "hmmsearch",
            "mmseqs",
            "blastp",
            "fimo",
        )
    }
    outputs = {
        "results": _relative_output_path(ctx.results_tsv, ctx.cfg.out_dir),
        "candidate_details": _relative_output_path(
            ctx.candidates_tsv, ctx.cfg.out_dir
        ),
        "motif_assignments": _relative_output_path(
            ctx.motif_assignment_tsv, ctx.cfg.out_dir
        ),
        "artifacts": _relative_output_path(ctx.artifacts_dir, ctx.cfg.out_dir),
    }
    if ctx.cfg.methylation_support_tsv is not None:
        outputs["methylation_support"] = _relative_output_path(
            ctx.methylation_support_detail_tsv, ctx.cfg.out_dir
        )
    if ctx.cfg.known_motifs_tsv is not None:
        outputs["known_motif_links"] = _relative_output_path(
            ctx.known_motif_links_tsv, ctx.cfg.out_dir
        )
    if ctx.cfg.list_loci:
        outputs["motif_loci"] = _relative_output_path(
            ctx.motif_loci_tsv, ctx.cfg.out_dir
        )
    data.update(
        {
            "schema_version": RESULT_SCHEMA_VERSION,
            "created_at": datetime.now(timezone.utc).isoformat(),
            "software": {"name": "mtase-motif", "version": __version__},
            "inputs": {
                "genome": input_record(ctx.cfg.genome_fasta),
                "proteins": input_record(ctx.cfg.proteins_faa),
                "methylation_support": input_record(ctx.cfg.methylation_support_tsv),
                "known_motifs": input_record(ctx.cfg.known_motifs_tsv),
            },
            "database": {
                "db_manifest_sha256": sha256_file(db_manifest) if db_manifest.is_file() else "",
                "rebase_version": ctx.rebase_version_dir.name,
                "rebase_manifest_sha256": (
                    sha256_file(rebase_manifest) if rebase_manifest.is_file() else ""
                ),
            },
            "parameters": {
                "jobs": jobs,
                "genetic_code": ctx.cfg.genetic_code if ctx.cfg.proteins_faa is None else None,
                "list_loci": ctx.cfg.list_loci,
                "keep_work": ctx.cfg.keep_work,
                "rebase_search_backend": ctx.cfg.rebase_search_backend,
                "motif_sensitivity": ctx.cfg.motif_sensitivity,
                "motif_thresholds": asdict(ctx.cfg.motif_thresholds()),
                "methylation_rescue_unresolved": ctx.cfg.methylation_rescue_unresolved,
                "known_motif_reverse_linking": ctx.cfg.known_motifs_tsv is not None,
                "known_motif_policy": ctx.cfg.known_motif_policy,
                "known_motif_max_depth": ctx.cfg.known_motif_max_depth,
                "known_motif_rm_window_bp": 5_000,
            },
            "tools": tools,
            "outputs": outputs,
        }
    )
    ctx.run_manifest_json.parent.mkdir(parents=True, exist_ok=True)
    ctx.run_manifest_json.write_text(json.dumps(data, indent=2, sort_keys=True) + "\n")


def cleanup_work_dir(ctx: RunContext) -> bool:
    """Remove internal intermediates after successful output validation."""

    if ctx.cfg.keep_work or not ctx.work_dir.exists():
        return False
    out_dir = ctx.cfg.out_dir.resolve()
    work_dir = ctx.work_dir.resolve()
    if work_dir.name != "work" or work_dir.parent != out_dir:
        raise MtaseMotifError(
            f"Refusing to remove unexpected work directory: {ctx.work_dir}"
        )
    shutil.rmtree(work_dir)
    return True


def _relative_output_path(path: Path, out_dir: Path) -> str:
    try:
        return path.relative_to(out_dir).as_posix()
    except ValueError as exc:
        raise MtaseMotifError(
            f"Output path is outside the run directory: {path}"
        ) from exc


_TOOL_VERSION_ARGS = {
    "prodigal": ["-v"],
    "hmmscan": ["-h"],
    "hmmsearch": ["-h"],
    "mmseqs": ["version"],
    "blastp": ["-version"],
    "fimo": ["--version"],
}


def _tool_record(name: str) -> dict[str, object]:
    executable = which(name)
    if executable is None:
        return {"available": False, "version": ""}
    version = ""
    try:
        proc = subprocess.run(
            [executable, *_TOOL_VERSION_ARGS[name]],
            capture_output=True,
            text=True,
            timeout=5,
        )
        lines = [
            line.strip()
            for line in (proc.stdout + "\n" + proc.stderr).splitlines()
            if line.strip()
        ]
        if lines:
            version_line = next(
                (line for line in lines if "HMMER " in line),
                lines[0],
            )
            version = version_line[:200]
    except (OSError, subprocess.SubprocessError):
        pass
    return {"available": True, "version": version}


def _log_step(logger: logging.Logger, step: str, target: Path) -> None:
    logger.info("pipeline_step=%s target=%s", step, target)


def _run_prodigal(*, genome: Path, proteins_out: Path, gff_out: Path, genetic_code: int = 11) -> None:
    prodigal = which("prodigal")
    if prodigal is None:
        raise MtaseMotifError("prodigal not found in PATH")
    proteins_out.parent.mkdir(parents=True, exist_ok=True)
    proc = subprocess.run(
        [
            prodigal,
            "-i",
            str(genome),
            "-a",
            str(proteins_out),
            "-o",
            str(gff_out),
            "-f",
            "gff",
            "-p",
            "single",
            "-g",
            str(genetic_code),
            "-q",
        ],
        capture_output=True,
        text=True,
    )
    if proc.returncode != 0:
        raise MtaseMotifError(proc.stderr.strip() or "prodigal failed")


def _run_hmmscan(
    *,
    hmm_path: Path,
    proteins_faa: Path,
    domtbl_out: Path,
    log_out: Path,
    threads: int,
) -> None:
    hmmscan = which("hmmscan")
    if hmmscan is None:
        raise MtaseMotifError("hmmscan not found in PATH")
    domtbl_out.parent.mkdir(parents=True, exist_ok=True)
    with log_out.open("w") as log_handle:
        proc = subprocess.run(
            [
                hmmscan,
                "--noali",
                "--domtblout",
                str(domtbl_out),
                "--cpu",
                str(threads),
                str(hmm_path),
                str(proteins_faa),
            ],
            stdout=log_handle,
            stderr=subprocess.PIPE,
            text=True,
        )
    if proc.returncode != 0:
        raise MtaseMotifError(proc.stderr.strip() or "hmmscan failed")


def _run_hmmsearch(
    *,
    hmm_path: Path,
    proteins_faa: Path,
    domtbl_out: Path,
    log_out: Path,
    threads: int,
) -> None:
    hmmsearch = which("hmmsearch")
    if hmmsearch is None:
        raise MtaseMotifError("hmmsearch not found in PATH")
    domtbl_out.parent.mkdir(parents=True, exist_ok=True)
    with log_out.open("w") as log_handle:
        proc = subprocess.run(
            [
                hmmsearch,
                "--noali",
                "--domtblout",
                str(domtbl_out),
                "--cpu",
                str(threads),
                str(hmm_path),
                str(proteins_faa),
            ],
            stdout=log_handle,
            stderr=subprocess.PIPE,
            text=True,
        )
    if proc.returncode != 0:
        raise MtaseMotifError(proc.stderr.strip() or "hmmsearch failed")


def _write_skipped_tigr_outputs(domtbl_out: Path, log_out: Path) -> None:
    domtbl_out.parent.mkdir(parents=True, exist_ok=True)
    domtbl_out.write_text("# TIGRFAMs subset not found; skipped TIGRFAMs hmmsearch.\n")
    log_out.write_text("TIGRFAMs subset not found; skipped TIGRFAMs hmmsearch.\n")


def _optional_existing_path(path: Path) -> Optional[Path]:
    return path if path.exists() else None


def _first_existing_path(*paths: Path) -> Optional[Path]:
    return next((path for path in paths if path.is_file()), None)


def _first_existing_db_prefix(paths: list[Path], *, kind: str) -> Optional[Path]:
    for path in paths:
        if kind == "mmseqs":
            if path.exists() or Path(str(path) + ".dbtype").exists():
                return path
        elif kind == "blast":
            if any(Path(str(path) + ext).exists() for ext in (".pin", ".psq", ".phr")):
                return path
        else:
            raise ValueError(f"Unknown protein index kind: {kind}")
    return None


def _validate_known_motif_resources(ctx: RunContext) -> None:
    missing_fastas = [
        label
        for label, path in (
            ("characterized MTases", ctx.expanded_characterized_proteins),
            ("Type III M subunits", ctx.expanded_type_iii_m_proteins),
            ("Type III R subunits", ctx.expanded_type_iii_r_proteins),
        )
        if path is None or not path.is_file()
    ]
    indexes = [
        (
            "characterized MTases",
            ctx.expanded_characterized_mmseqs_db,
            ctx.expanded_characterized_blast_db,
        ),
        (
            "Type III M subunits",
            ctx.expanded_type_iii_m_mmseqs_db,
            ctx.expanded_type_iii_m_blast_db,
        ),
        (
            "Type III R subunits",
            ctx.expanded_type_iii_r_mmseqs_db,
            ctx.expanded_type_iii_r_blast_db,
        ),
    ]
    missing_indexes: list[str] = []
    for label, mmseqs_prefix, blast_prefix in indexes:
        mmseqs_present = mmseqs_prefix.exists() or Path(
            str(mmseqs_prefix) + ".dbtype"
        ).exists()
        blast_present = any(
            Path(str(blast_prefix) + ext).exists()
            for ext in (".pin", ".psq", ".phr")
        )
        backend = ctx.cfg.rebase_search_backend
        available = {
            "auto": mmseqs_present or blast_present,
            "mmseqs": mmseqs_present,
            "blastp": blast_present,
        }[backend]
        if not available:
            missing_indexes.append(label)
    if not missing_fastas and not missing_indexes:
        return

    details: list[str] = []
    if missing_fastas:
        details.append("missing FASTA: " + ", ".join(missing_fastas))
    if missing_indexes:
        details.append("missing search index: " + ", ".join(missing_indexes))
    raise MtaseMotifError(
        "--known-motifs requires the expanded REBASE motif-linking data ("
        + "; ".join(details)
        + ").\nRun: mtase-motif db fetch rebase && mtase-motif db index"
    )
