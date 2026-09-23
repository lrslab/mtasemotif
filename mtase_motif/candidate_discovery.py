from __future__ import annotations

import logging
import math
import re
import shutil
import subprocess
import tempfile
from dataclasses import dataclass
from pathlib import Path
from typing import Optional

from mtase_motif.hmmer import DomainHit, parse_domtblout
from mtase_motif.util import MtaseMotifError


C5_MTASE_PFAMS = {"PF00145"}
N4_N6_MTASE_PFAMS = {"PF01555"}
ECO57I_MTASE_PFAMS = {"PF07669"}
TYPE_I_M_CORE_PFAMS = {"PF02384"}
TYPE_I_M_SUPPORT_PFAMS = {"PF12161"}
MTASE_CANDIDATE_PFAMS = (
    C5_MTASE_PFAMS | N4_N6_MTASE_PFAMS | ECO57I_MTASE_PFAMS | TYPE_I_M_CORE_PFAMS
)
TYPE_I_M_TIGRFAMS = {"TIGR00497"}
TYPE_I_S_PFAMS = {"PF01420"}
TYPE_I_R_PFAMS = {"PF04313"}
NEIGHBOR_WINDOW_BP = 10_000
REBASE_DAM_RESCUE_IDS = {
    "M.EcoKDam",
    "M.StyLT2Dam",
    "M.AacDam",
    "M.YpeDam",
    "M.CneDam",
}

CANDIDATE_COLS = [
    "candidate_id",
    "contig",
    "start_1based",
    "end_1based",
    "strand",
    "domains",
    "candidate_type_hint",
    "methylation_hint",
    "neighborhood_features",
    "candidate_evidence_score",
    "rationale",
    "candidate_sources",
    "source_combo",
    "best_rebase_hit",
    "best_rebase_pident_pct",
    "best_rebase_qcov_pct",
    "best_rebase_tcov_pct",
    "locus_group_id",
]

SOURCE_ORDER = ("pfam", "tigrfams", "rebase")


log = logging.getLogger(__name__)


@dataclass(frozen=True)
class GeneCoord:
    contig: str
    start: int
    end: int
    strand: str


@dataclass(frozen=True)
class RoleFlags:
    has_mtase: bool
    has_n4_n6_mtase_pfam: bool
    has_type_i_m: bool
    has_type_i_m_core_pfam: bool
    has_type_i_m_support_pfam: bool
    has_type_iig: bool
    has_type_i_s: bool
    has_type_i_r: bool
    has_type_iii_mod: bool
    has_type_iii_res: bool
    has_dam_like: bool
    has_dcm_like: bool
    has_likely_rease: bool


@dataclass(frozen=True)
class NeighborhoodSummary:
    type_i_s_ids: tuple[str, ...]
    type_i_r_ids: tuple[str, ...]
    type_iii_res_ids: tuple[str, ...]
    rease_ids: tuple[str, ...]
    min_type_i_s_dist: Optional[int]
    min_type_i_r_dist: Optional[int]
    min_type_iii_res_dist: Optional[int]
    min_rease_dist: Optional[int]

    @property
    def has_type_i_s(self) -> bool:
        return len(self.type_i_s_ids) > 0

    @property
    def has_type_i_r(self) -> bool:
        return len(self.type_i_r_ids) > 0

    @property
    def has_type_iii_res(self) -> bool:
        return len(self.type_iii_res_ids) > 0

    @property
    def has_likely_rease(self) -> bool:
        return len(self.rease_ids) > 0


def empty_neighborhood_summary() -> NeighborhoodSummary:
    return NeighborhoodSummary(
        type_i_s_ids=(),
        type_i_r_ids=(),
        type_iii_res_ids=(),
        rease_ids=(),
        min_type_i_s_dist=None,
        min_type_i_r_dist=None,
        min_type_iii_res_dist=None,
        min_rease_dist=None,
    )


def empty_role_flags() -> RoleFlags:
    return RoleFlags(
        has_mtase=False,
        has_n4_n6_mtase_pfam=False,
        has_type_i_m=False,
        has_type_i_m_core_pfam=False,
        has_type_i_m_support_pfam=False,
        has_type_iig=False,
        has_type_i_s=False,
        has_type_i_r=False,
        has_type_iii_mod=False,
        has_type_iii_res=False,
        has_dam_like=False,
        has_dcm_like=False,
        has_likely_rease=False,
    )


@dataclass(frozen=True)
class RescueHit:
    target: str
    evalue: float
    bits: float
    pident: float
    qcov: float
    tcov: float


def build_candidates(
    *,
    pfam_domtbl_path: Path,
    tigr_domtbl_path: Path,
    gff_path: Path,
    out_path: Path,
    proteins_faa: Optional[Path] = None,
    rebase_proteins: Optional[Path] = None,
    rebase_search_tsv: Optional[Path] = None,
    pfam_evalue_thresh: float = 1e-5,
    tigr_evalue_thresh: float = 1e-5,
    max_domains: int = 5,
    rebase_candidate_max_evalue: float = 1e-20,
    rebase_candidate_min_pident: float = 70.0,
    rebase_candidate_min_qcov: float = 80.0,
    rebase_candidate_min_tcov: float = 80.0,
    rescue_max_evalue: float = 1e-20,
    rescue_min_pident: float = 70.0,
    rescue_min_qcov: float = 80.0,
    rescue_min_tcov: float = 80.0,
    candidate_rescue_work_dir: Optional[Path] = None,
) -> list[dict[str, str]]:
    coords = parse_gff_coords(gff_path)

    hits_by_query: dict[str, list[DomainHit]] = {}
    _merge_hits(
        hits_by_query,
        parse_domtblout(pfam_domtbl_path, pfam_evalue_thresh, source="pfam", program="hmmscan"),
    )
    _merge_hits(
        hits_by_query,
        parse_domtblout(
            tigr_domtbl_path,
            tigr_evalue_thresh,
            source="tigrfams",
            program="hmmsearch",
        ),
    )
    rebase_candidate_hits = load_rebase_candidate_hits(
        rebase_search_tsv,
        max_evalue=rebase_candidate_max_evalue,
        min_pident=rebase_candidate_min_pident,
        min_qcov=rebase_candidate_min_qcov,
        min_tcov=rebase_candidate_min_tcov,
    )

    rows: list[dict[str, str]] = []
    for query_id, hits in hits_by_query.items():
        hits_sorted = sorted(hits, key=lambda h: h.i_evalue)
        best = choose_best_mtase_hit(hits_sorted)
        if best is None:
            continue

        flags = infer_role_flags(hits_sorted)
        candidate_coord = coords.get(query_id)
        if candidate_coord is None:
            neighborhood = empty_neighborhood_summary()
        else:
            neighborhood = summarize_neighborhood(
                candidate_id=query_id,
                candidate_coord=candidate_coord,
                coords=coords,
                hits_by_query=hits_by_query,
                window_bp=NEIGHBOR_WINDOW_BP,
            )

        type_hint = classify_type_hint(best=best, flags=flags, neighborhood=neighborhood)
        sources = domain_sources_for_hits(hits_sorted)
        rebase_hit = rebase_candidate_hits.get(query_id)
        evidence_score = confidence_from_evalue(best.i_evalue)
        if rebase_hit is not None:
            sources.add("rebase")
            evidence_score = max(evidence_score, confidence_from_rebase_candidate(rebase_hit))
        rows.append(
            {
                "candidate_id": query_id,
                **coord_fields(candidate_coord),
                "domains": ";".join(
                    [
                        f"{h.source}:{h.model_acc}({h.model_name}):{h.i_evalue:g}"
                        for h in hits_sorted[:max_domains]
                    ]
                ),
                "candidate_type_hint": type_hint,
                "methylation_hint": methylation_hint_for(
                    best=best,
                    flags=flags,
                    type_hint=type_hint,
                ),
                "neighborhood_features": neighborhood_features_text(
                    flags,
                    neighborhood,
                    coordinates_available=candidate_coord is not None,
                ),
                "locus_group_id": locus_group_id_for(query_id, candidate_coord, neighborhood),
                "candidate_evidence_score": f"{evidence_score:.3f}",
                "rationale": (
                    f"{best.source}_hit {best.model_acc}({best.model_name}) "
                    f"i_evalue={best.i_evalue:g}"
                ),
                **source_fields(sources, rebase_hit),
            }
        )

    existing_ids = {row["candidate_id"] for row in rows}
    for query_id, hit in rebase_candidate_hits.items():
        if query_id in existing_ids:
            continue
        candidate_coord = coords.get(query_id)
        if candidate_coord is None:
            neighborhood = empty_neighborhood_summary()
        else:
            neighborhood = summarize_neighborhood(
                candidate_id=query_id,
                candidate_coord=candidate_coord,
                coords=coords,
                hits_by_query=hits_by_query,
                window_bp=NEIGHBOR_WINDOW_BP,
            )
        features = neighborhood_features_text(
            empty_role_flags(),
            neighborhood,
            coordinates_available=candidate_coord is not None,
        )
        methylation_hint = methylation_hint_for_named_rebase_target(hit.target) or "unknown"
        rows.append(
            {
                "candidate_id": query_id,
                **coord_fields(candidate_coord),
                "domains": f"rebase:{hit.target}:{hit.evalue:g}",
                "candidate_type_hint": type_hint_for_rebase_only_candidate(
                    neighborhood
                ),
                "methylation_hint": methylation_hint,
                "neighborhood_features": f"{features};rebase_full_proteome=1",
                "locus_group_id": locus_group_id_for(query_id, candidate_coord, neighborhood),
                "candidate_evidence_score": f"{confidence_from_rebase_candidate(hit):.3f}",
                "rationale": (
                    f"rebase_full_proteome {hit.target} "
                    f"evalue={hit.evalue:g} pident={hit.pident:g} "
                    f"qcov={hit.qcov:g} tcov={hit.tcov:g}"
                ),
                **source_fields({"rebase"}, hit),
            }
        )
        existing_ids.add(query_id)

    rescue_hits = find_named_rebase_rescue_hits(
        proteins_faa=proteins_faa,
        rebase_proteins=rebase_proteins,
        max_evalue=rescue_max_evalue,
        min_pident=rescue_min_pident,
        min_qcov=rescue_min_qcov,
        min_tcov=rescue_min_tcov,
        work_dir=candidate_rescue_work_dir
        or out_path.parent / "work" / "candidate_rescue",
    )
    for query_id, hit in rescue_hits.items():
        if query_id in existing_ids:
            continue
        candidate_coord = coords.get(query_id)
        if candidate_coord is None:
            neighborhood = empty_neighborhood_summary()
        else:
            neighborhood = summarize_neighborhood(
                candidate_id=query_id,
                candidate_coord=candidate_coord,
                coords=coords,
                hits_by_query=hits_by_query,
                window_bp=NEIGHBOR_WINDOW_BP,
            )
        methylation_hint = methylation_hint_for_named_rebase_target(hit.target)
        if not methylation_hint:
            continue
        rows.append(
            {
                "candidate_id": query_id,
                **coord_fields(candidate_coord),
                "domains": f"rebase_named:{hit.target}:{hit.evalue:g}",
                "candidate_type_hint": "type_II_or_orphan_like",
                "methylation_hint": methylation_hint,
                "neighborhood_features": (
                    "window_bp=10000;rebase_named_rescue=1"
                    if candidate_coord is not None
                    else "window_bp=10000;coord_source=unavailable;rebase_named_rescue=1"
                ),
                "locus_group_id": locus_group_id_for(query_id, candidate_coord, neighborhood),
                "candidate_evidence_score": (
                    f"{confidence_from_named_rebase_rescue(hit):.3f}"
                ),
                "rationale": (
                    f"rebase_named_rescue {hit.target} "
                    f"evalue={hit.evalue:g} pident={hit.pident:g} "
                    f"qcov={hit.qcov:g} tcov={hit.tcov:g}"
                ),
                **source_fields({"rebase"}, hit),
            }
        )

    rows.sort(key=_row_sort_key)
    write_candidates(out_path, rows)
    return rows


def write_candidates(out_path: Path, rows: list[dict[str, str]]) -> None:
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("w") as handle:
        handle.write("\t".join(CANDIDATE_COLS) + "\n")
        for row in rows:
            handle.write("\t".join(row.get(col, "") for col in CANDIDATE_COLS) + "\n")


def domain_sources_for_hits(hits: list[DomainHit]) -> set[str]:
    return {hit.source for hit in hits if hit.source in {"pfam", "tigrfams"}}


def source_fields(sources: set[str], rebase_hit: Optional[RescueHit]) -> dict[str, str]:
    ordered = [source for source in SOURCE_ORDER if source in sources]
    return {
        "candidate_sources": ";".join(ordered),
        "source_combo": source_combo(ordered),
        "best_rebase_hit": rebase_hit.target if rebase_hit is not None else "",
        "best_rebase_pident_pct": (
            f"{rebase_hit.pident:g}" if rebase_hit is not None else ""
        ),
        "best_rebase_qcov_pct": (
            f"{rebase_hit.qcov:g}" if rebase_hit is not None else ""
        ),
        "best_rebase_tcov_pct": (
            f"{rebase_hit.tcov:g}" if rebase_hit is not None else ""
        ),
    }


def source_combo(ordered_sources: list[str]) -> str:
    if not ordered_sources:
        return ""
    if len(ordered_sources) == 1:
        return f"{ordered_sources[0]}_only"
    return "+".join(ordered_sources)


def _merge_hits(
    hits_by_query: dict[str, list[DomainHit]],
    new_hits: dict[str, list[DomainHit]],
) -> None:
    for query_id, hits in new_hits.items():
        hits_by_query.setdefault(query_id, []).extend(hits)


def choose_best_mtase_hit(hits_sorted: list[DomainHit]) -> Optional[DomainHit]:
    catalytic = [h for h in hits_sorted if _is_candidate_pfam_mtase_hit(h)]
    if catalytic:
        return catalytic[0]

    candidate_mtase = [h for h in hits_sorted if _is_candidate_mtase_hit(h)]
    if candidate_mtase:
        return candidate_mtase[0]
    return None


def coord_fields(coord: Optional[GeneCoord]) -> dict[str, str]:
    if coord is None:
        return {
            "contig": "",
            "start_1based": "",
            "end_1based": "",
            "strand": "",
        }
    return {
        "contig": coord.contig,
        "start_1based": str(coord.start),
        "end_1based": str(coord.end),
        "strand": coord.strand,
    }


def find_named_rebase_rescue_hits(
    *,
    proteins_faa: Optional[Path],
    rebase_proteins: Optional[Path],
    max_evalue: float,
    min_pident: float,
    min_qcov: float,
    min_tcov: float,
    work_dir: Path,
) -> dict[str, RescueHit]:
    if proteins_faa is None or rebase_proteins is None:
        return {}
    if not proteins_faa.exists() or not rebase_proteins.exists():
        return {}

    blastp = shutil.which("blastp")
    if blastp is None:
        log.warning(
            "blastp not found in PATH; skipping named REBASE rescue against %s. "
            "Install BLAST+ to enable Dam/Dcm rescue candidates.",
            rebase_proteins,
        )
        return {}

    work_dir.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="named_rebase_", dir=str(work_dir)) as tmpdir:
        subject_faa = Path(tmpdir) / "named_rebase_subset.faa"
        if write_named_rebase_subset(rebase_proteins, subject_faa) == 0:
            return {}

        proc = subprocess.run(
            [
                blastp,
                "-query",
                str(proteins_faa),
                "-subject",
                str(subject_faa),
                "-max_target_seqs",
                "10",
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
                    "blastp named REBASE rescue failed while searching "
                    f"{proteins_faa} against {subject_faa}"
                )
            )

    best_hits: dict[str, RescueHit] = {}
    for raw in proc.stdout.splitlines():
        if not raw.strip():
            continue
        parts = raw.split("\t")
        if len(parts) != 8:
            continue
        query_id, target_id, evalue_raw, bits_raw, pident_raw, qcov_raw, slen_raw, length_raw = parts
        try:
            evalue = float(evalue_raw)
            bits = float(bits_raw)
            pident = float(pident_raw)
            qcov = float(qcov_raw)
            slen = float(slen_raw)
            alen = float(length_raw)
        except ValueError:
            continue
        tcov = 0.0 if slen <= 0 else (100.0 * alen / slen)
        if evalue > max_evalue or pident < min_pident or qcov < min_qcov or tcov < min_tcov:
            continue
        hit = RescueHit(
            target=target_id,
            evalue=evalue,
            bits=bits,
            pident=pident,
            qcov=qcov,
            tcov=tcov,
        )
        current = best_hits.get(query_id)
        if current is None or (hit.evalue, -hit.bits, -hit.pident, -hit.qcov, -hit.tcov) < (
            current.evalue,
            -current.bits,
            -current.pident,
            -current.qcov,
            -current.tcov,
        ):
            best_hits[query_id] = hit
    return best_hits


def load_rebase_candidate_hits(
    path: Optional[Path],
    *,
    max_evalue: float,
    min_pident: float,
    min_qcov: float,
    min_tcov: float,
) -> dict[str, RescueHit]:
    if path is None or not path.exists():
        return {}

    lines = path.read_text().splitlines()
    if not lines:
        return {}

    header = lines[0].split("\t")
    required = ["query", "target", "evalue", "bits", "pident", "qcov", "tcov"]
    if any(col not in header for col in required):
        raise MtaseMotifError(
            f"Malformed REBASE search TSV at {path}: missing required columns "
            + ", ".join(col for col in required if col not in header)
        )
    indexes = {col: header.index(col) for col in required}

    best_hits: dict[str, RescueHit] = {}
    for raw in lines[1:]:
        if not raw.strip():
            continue
        parts = raw.split("\t")
        if len(parts) <= max(indexes.values()):
            continue
        query_id = parts[indexes["query"]]
        target_id = parts[indexes["target"]]
        if not query_id or not target_id:
            continue
        if not _is_explicit_mtase_rebase_target(target_id):
            continue
        try:
            hit = RescueHit(
                target=target_id,
                evalue=float(parts[indexes["evalue"]]),
                bits=float(parts[indexes["bits"]]),
                # search_rebase writes pident as a percentage.  In contrast,
                # coverage fields may also arrive as fractions from external
                # MMseqs-compatible TSVs.
                pident=float(parts[indexes["pident"]]),
                qcov=_percent_if_fraction(float(parts[indexes["qcov"]])),
                tcov=_percent_if_fraction(float(parts[indexes["tcov"]])),
            )
        except ValueError:
            continue
        if (
            hit.evalue > max_evalue
            or hit.pident < min_pident
            or hit.qcov < min_qcov
            or hit.tcov < min_tcov
        ):
            continue
        current = best_hits.get(query_id)
        if current is None or _rebase_hit_sort_key(hit) < _rebase_hit_sort_key(current):
            best_hits[query_id] = hit
    return best_hits


def write_named_rebase_subset(rebase_proteins: Path, out_faa: Path) -> int:
    count = 0
    keep = False
    with rebase_proteins.open() as src, out_faa.open("w") as dst:
        for raw in src:
            if raw.startswith(">"):
                target_id = raw[1:].strip().split()[0]
                keep = target_id in REBASE_DAM_RESCUE_IDS
                if keep:
                    count += 1
                    dst.write(raw)
                continue
            if keep:
                dst.write(raw)
    return count


def methylation_hint_for_named_rebase_target(target_id: str) -> str:
    name = target_id.lower()
    if "dam" in name:
        return "m6A"
    if "dcm" in name:
        return "m5C"
    return ""


def confidence_from_named_rebase_rescue(hit: RescueHit) -> float:
    if hit.evalue <= 1e-50 and hit.pident >= 90 and hit.qcov >= 90 and hit.tcov >= 90:
        return 1.0
    if hit.evalue <= 1e-30 and hit.pident >= 80 and hit.qcov >= 85 and hit.tcov >= 85:
        return 0.9
    return 0.8


def confidence_from_rebase_candidate(hit: RescueHit) -> float:
    return confidence_from_named_rebase_rescue(hit)


def _rebase_hit_sort_key(hit: RescueHit) -> tuple[float, float, float, float, float]:
    return (hit.evalue, -hit.bits, -hit.pident, -hit.qcov, -hit.tcov)


def _percent_if_fraction(value: float) -> float:
    if 0 <= value < 1:
        return value * 100.0
    return value


def _is_explicit_mtase_rebase_target(target_id: str) -> bool:
    token = target_id.strip().split(maxsplit=1)[0]
    if token.upper().startswith("REBASE:"):
        token = token.split(":", 1)[1]
    # The merged REBASE protein set contains non-MTase roles (for example S.*
    # specificity proteins, V.* Vsr repair endonucleases, and unprefixed
    # restriction enzymes such as Eco128I).  Only canonical methyltransferase
    # names may create a candidate without independent HMM evidence.  M1./M2.
    # designate multiple MTases belonging to the same RM system.
    return bool(re.match(r"^M(?:\d+)?\.", token, flags=re.IGNORECASE))


def infer_role_flags(hits: list[DomainHit]) -> RoleFlags:
    text_parts = [_hit_text(h) for h in hits]
    all_text = " || ".join(text_parts)
    has_mtase = any(_is_candidate_mtase_hit(h) for h in hits)
    has_n4_n6_mtase_pfam = any(_is_n4_n6_mtase_pfam_hit(h) for h in hits)
    has_type_i_m_core_pfam = any(_is_type_i_m_core_pfam_hit(h) for h in hits)
    has_type_i_m_support_pfam = any(_is_type_i_m_support_pfam_hit(h) for h in hits)
    has_type_iig = any(_is_type_iig_hit(h) for h in hits)

    has_type_i_m = not has_type_iig and (
        any(_is_type_i_m_hit(h) for h in hits)
        or (has_type_i_m_core_pfam and has_type_i_m_support_pfam)
        or (has_n4_n6_mtase_pfam and has_type_i_m_support_pfam)
    )
    has_type_i_s = any(_is_type_i_s_hit(h) for h in hits)
    has_type_i_r = any(_is_type_i_r_hit(h) for h in hits)
    has_type_iii_mod = any(_is_type_iii_mod_hit(h) for h in hits)
    has_type_iii_res = any(_is_type_iii_res_hit(h) for h in hits)
    has_dam_like = _has_any(
        all_text,
        (" dam", "dam ", "dna adenine methylase", "adenine methyltransferase"),
    )
    has_dcm_like = _has_any(
        all_text,
        (" dcm", "dcm ", "cytosine methyltransferase", "cytosine-specific"),
    )
    has_likely_rease = any(_is_likely_rease_hit(h) for h in hits)

    return RoleFlags(
        has_mtase=has_mtase,
        has_n4_n6_mtase_pfam=has_n4_n6_mtase_pfam,
        has_type_i_m=has_type_i_m,
        has_type_i_m_core_pfam=has_type_i_m_core_pfam,
        has_type_i_m_support_pfam=has_type_i_m_support_pfam,
        has_type_iig=has_type_iig,
        has_type_i_s=has_type_i_s,
        has_type_i_r=has_type_i_r,
        has_type_iii_mod=has_type_iii_mod,
        has_type_iii_res=has_type_iii_res,
        has_dam_like=has_dam_like,
        has_dcm_like=has_dcm_like,
        has_likely_rease=has_likely_rease,
    )


def summarize_neighborhood(
    *,
    candidate_id: str,
    candidate_coord: GeneCoord,
    coords: dict[str, GeneCoord],
    hits_by_query: dict[str, list[DomainHit]],
    window_bp: int,
) -> NeighborhoodSummary:
    type_i_s_dists: list[tuple[int, str]] = []
    type_i_r_dists: list[tuple[int, str]] = []
    type_iii_res_dists: list[tuple[int, str]] = []
    rease_dists: list[tuple[int, str]] = []

    for gene_id, gene_hits in hits_by_query.items():
        if gene_id == candidate_id:
            continue
        gene_coord = coords.get(gene_id)
        if gene_coord is None or gene_coord.contig != candidate_coord.contig:
            continue
        distance = gene_distance(candidate_coord, gene_coord)
        if distance > window_bp:
            continue

        gene_flags = infer_role_flags(gene_hits)
        if gene_flags.has_type_i_s:
            type_i_s_dists.append((distance, gene_id))
        if gene_flags.has_type_i_r:
            type_i_r_dists.append((distance, gene_id))
        if gene_flags.has_type_iii_res:
            type_iii_res_dists.append((distance, gene_id))
        if gene_flags.has_likely_rease:
            rease_dists.append((distance, gene_id))

    type_i_s_dists.sort()
    type_i_r_dists.sort()
    type_iii_res_dists.sort()
    rease_dists.sort()

    return NeighborhoodSummary(
        type_i_s_ids=tuple([gene_id for _, gene_id in type_i_s_dists]),
        type_i_r_ids=tuple([gene_id for _, gene_id in type_i_r_dists]),
        type_iii_res_ids=tuple([gene_id for _, gene_id in type_iii_res_dists]),
        rease_ids=tuple([gene_id for _, gene_id in rease_dists]),
        min_type_i_s_dist=type_i_s_dists[0][0] if type_i_s_dists else None,
        min_type_i_r_dist=type_i_r_dists[0][0] if type_i_r_dists else None,
        min_type_iii_res_dist=type_iii_res_dists[0][0] if type_iii_res_dists else None,
        min_rease_dist=rease_dists[0][0] if rease_dists else None,
    )


def gene_distance(a: GeneCoord, b: GeneCoord) -> int:
    if a.end < b.start:
        return b.start - a.end
    if b.end < a.start:
        return a.start - b.end
    return 0


def classify_type_hint(*, best: DomainHit, flags: RoleFlags, neighborhood: NeighborhoodSummary) -> str:
    if not flags.has_type_iig and (flags.has_type_i_m or _is_type_i_m_hit(best)):
        return "type_I_like"
    if (
        not flags.has_type_iig
        and flags.has_type_i_m_core_pfam
        and not flags.has_likely_rease
        and (flags.has_type_i_m_support_pfam or neighborhood.has_type_i_s or neighborhood.has_type_i_r)
    ):
        return "type_I_like"
    if (
        not flags.has_type_iig
        and flags.has_n4_n6_mtase_pfam
        and not flags.has_likely_rease
        and (
            flags.has_type_i_m_support_pfam
            or (neighborhood.has_type_i_s and neighborhood.has_type_i_r)
        )
    ):
        return "type_I_like"
    if flags.has_type_iii_mod and neighborhood.has_type_iii_res:
        return "type_III_like"
    if (flags.has_dam_like or flags.has_dcm_like) and not neighborhood.has_likely_rease:
        return "orphan_like_dam_dcm"
    if neighborhood.has_likely_rease:
        return "type_II_rm_like"
    if _is_candidate_pfam_mtase_hit(best):
        return "type_II_or_orphan_like"
    if flags.has_mtase:
        return "mtase_like"
    return "unknown"


def type_hint_for_rebase_only_candidate(neighborhood: NeighborhoodSummary) -> str:
    if neighborhood.has_type_i_s and neighborhood.has_type_i_r:
        return "type_I_like"
    if neighborhood.has_type_iii_res:
        return "type_III_like"
    if neighborhood.has_likely_rease:
        return "type_II_rm_like"
    return "type_II_or_orphan_like"


def neighborhood_features_text(
    flags: RoleFlags,
    neighborhood: NeighborhoodSummary,
    *,
    coordinates_available: bool = True,
) -> str:
    features: list[str] = [f"window_bp={NEIGHBOR_WINDOW_BP}"]
    if not coordinates_available:
        features.append("coord_source=unavailable")
    if flags.has_type_i_m:
        features.append("cand_typeI_M")
    if flags.has_type_i_m_core_pfam:
        features.append("cand_typeI_M_core_pfam")
    if flags.has_type_i_m_support_pfam:
        features.append("cand_typeI_M_support_pfam")
    if flags.has_type_iig:
        features.append("cand_typeIIG")
    if flags.has_type_iii_mod:
        features.append("cand_typeIII_Mod")
    if flags.has_dam_like:
        features.append("cand_dam_like")
    if flags.has_dcm_like:
        features.append("cand_dcm_like")
    if flags.has_likely_rease:
        features.append("cand_rease_like_domain")

    if neighborhood.type_i_s_ids:
        features.append("near_typeI_S=" + ",".join(neighborhood.type_i_s_ids[:3]))
    if neighborhood.type_i_r_ids:
        features.append("near_typeI_R=" + ",".join(neighborhood.type_i_r_ids[:3]))
    if neighborhood.type_iii_res_ids:
        features.append("near_typeIII_Res=" + ",".join(neighborhood.type_iii_res_ids[:3]))
    if neighborhood.rease_ids:
        features.append("near_rease=" + ",".join(neighborhood.rease_ids[:3]))
    if neighborhood.min_type_i_s_dist is not None:
        features.append(f"dist_typeI_S={neighborhood.min_type_i_s_dist}")
    if neighborhood.min_type_i_r_dist is not None:
        features.append(f"dist_typeI_R={neighborhood.min_type_i_r_dist}")
    if neighborhood.min_type_iii_res_dist is not None:
        features.append(f"dist_typeIII_Res={neighborhood.min_type_iii_res_dist}")
    if neighborhood.min_rease_dist is not None:
        features.append(f"dist_rease={neighborhood.min_rease_dist}")

    return ";".join(features)


def locus_group_id_for(
    candidate_id: str,
    candidate_coord: Optional[GeneCoord],
    neighborhood: NeighborhoodSummary,
) -> str:
    if candidate_coord is None:
        return ""
    partner_ids = (
        list(neighborhood.type_i_s_ids)
        + list(neighborhood.type_i_r_ids)
        + list(neighborhood.type_iii_res_ids)
        + list(neighborhood.rease_ids)
    )
    group_ids = sorted(set(partner_ids)) or [candidate_id]
    return f"{candidate_coord.contig}:{'+'.join(group_ids)}"


def methylation_hint_for(*, best: DomainHit, flags: RoleFlags, type_hint: str = "") -> str:
    if type_hint == "type_I_like" and flags.has_n4_n6_mtase_pfam:
        return "m6A"
    if flags.has_type_i_m or _is_type_i_m_hit(best) or _is_type_i_m_core_pfam_hit(best):
        return "m6A"

    if best.source == "pfam":
        if _model_acc_in(best, C5_MTASE_PFAMS):
            return "m5C"
        if _model_acc_in(best, N4_N6_MTASE_PFAMS):
            return "m6A/m4C"
        return "unknown"

    if flags.has_dcm_like:
        return "m5C"
    if flags.has_dam_like:
        return "m6A"
    if flags.has_type_iii_mod:
        return "m6A/m4C"
    return "unknown"


def parse_gff_coords(gff: Path) -> dict[str, GeneCoord]:
    coords: dict[str, GeneCoord] = {}
    if not gff.exists():
        return coords
    for raw in gff.read_text().splitlines():
        if not raw or raw.startswith("#"):
            continue
        parts = raw.split("\t")
        if len(parts) < 9:
            continue
        seqid, _source, feature, start_raw, end_raw, _score, strand, _phase, attrs = parts
        if feature != "CDS":
            continue
        attr_map = _parse_gff_attrs(attrs)
        gene_id = attr_map.get("ID") or attr_map.get("Name")
        if not gene_id:
            continue
        try:
            start = int(start_raw)
            end = int(end_raw)
        except ValueError:
            continue
        coord = GeneCoord(contig=seqid, start=start, end=end, strand=strand)
        coords[gene_id] = coord
        prodigal_protein_id = _prodigal_protein_id(seqid=seqid, gene_id=gene_id)
        if prodigal_protein_id is not None:
            coords[prodigal_protein_id] = coord
    return coords


def _parse_gff_attrs(attrs: str) -> dict[str, str]:
    out: dict[str, str] = {}
    for part in attrs.split(";"):
        part = part.strip()
        if not part or "=" not in part:
            continue
        key, value = part.split("=", 1)
        out[key] = value
    return out


def _prodigal_protein_id(*, seqid: str, gene_id: str) -> Optional[str]:
    if "_" not in gene_id:
        return None
    _prefix, suffix = gene_id.split("_", 1)
    if not suffix:
        return None
    return f"{seqid}_{suffix}"


def _is_candidate_mtase_hit(hit: DomainHit) -> bool:
    if _is_candidate_pfam_mtase_hit(hit):
        return True
    if hit.source == "tigrfams":
        return _is_tigr_mtase_hit(hit)
    return False


def _is_candidate_pfam_mtase_hit(hit: DomainHit) -> bool:
    return hit.source == "pfam" and _model_acc_in(hit, MTASE_CANDIDATE_PFAMS)


def _is_tigr_mtase_hit(hit: DomainHit) -> bool:
    text = _hit_text(hit)
    if _is_likely_rease_hit(hit):
        return False
    if _is_type_i_m_hit(hit) or _is_type_iii_mod_hit(hit):
        return True
    return _has_dna_or_rm_mtase_text(text)


def _is_type_i_m_hit(hit: DomainHit) -> bool:
    text = _hit_text(hit)
    if _model_acc_in(hit, TYPE_I_S_PFAMS | TYPE_I_R_PFAMS):
        return False
    if _has_any(text, ("hsds", "specificity subunit", "specificity domain")):
        return False
    if _has_any(text, ("hsdr", "r protein", "r subunit")):
        return False
    if _model_acc_in(hit, TYPE_I_M_TIGRFAMS):
        return True
    if _is_type_iig_text(text) or "type iii" in text:
        return False
    if "hsdm" in text:
        return True
    if not _has_type_i_token(text):
        return False
    return _has_any(
        text,
        (
            "methyltransferase",
            "methylase",
            "m subunit",
            "modification subunit",
            "modification methyltransferase",
        ),
    )


def _has_type_i_token(text: str) -> bool:
    return bool(re.search(r"\btype\s+i\b", text)) and not _is_type_iig_text(text)


def _is_type_iig_text(text: str) -> bool:
    return bool(re.search(r"\btype\s*(?:iig|ii\s*g)\b", text))


def _is_type_iig_hit(hit: DomainHit) -> bool:
    return _is_type_iig_text(_hit_text(hit))


def _is_n4_n6_mtase_pfam_hit(hit: DomainHit) -> bool:
    return hit.source == "pfam" and _model_acc_in(hit, N4_N6_MTASE_PFAMS)


def _is_type_i_m_core_pfam_hit(hit: DomainHit) -> bool:
    return hit.source == "pfam" and _model_acc_in(hit, TYPE_I_M_CORE_PFAMS)


def _is_type_i_m_support_pfam_hit(hit: DomainHit) -> bool:
    return hit.source == "pfam" and _model_acc_in(hit, TYPE_I_M_SUPPORT_PFAMS)


def _is_type_i_s_hit(hit: DomainHit) -> bool:
    text = _hit_text(hit)
    if _is_type_i_m_hit(hit) or _is_type_i_r_hit(hit):
        return False
    return (
        _model_acc_in(hit, TYPE_I_S_PFAMS)
        or "hsds" in text
        or (_has_type_i_token(text) and _has_any(text, ("specificity", "s subunit")))
    )


def _is_type_i_r_hit(hit: DomainHit) -> bool:
    text = _hit_text(hit)
    if _is_type_i_m_hit(hit):
        return False
    return (
        _model_acc_in(hit, TYPE_I_R_PFAMS)
        or "hsdr" in text
        or (
            _has_type_i_token(text)
            and _has_any(text, ("restriction subunit", "restriction enzyme r", "r subunit"))
        )
    )


def _is_type_iii_mod_hit(hit: DomainHit) -> bool:
    text = _hit_text(hit)
    return _has_any(
        text,
        ("type iii methyltransferase", "type iii mod", "type iii modification subunit"),
    )


def _is_type_iii_res_hit(hit: DomainHit) -> bool:
    text = _hit_text(hit)
    return _has_any(text, ("type iii restriction", "type iii res", "type iii res subunit"))


def _is_likely_rease_hit(hit: DomainHit) -> bool:
    text = _hit_text(hit)
    if _is_type_i_m_hit(hit):
        return False
    if "methyltransferase" in text or "methylase" in text:
        return False
    if _is_type_i_r_hit(hit) or _is_type_iii_res_hit(hit):
        return True
    if _has_any(text, ("restriction endonuclease", "restriction enzyme", "restriction subunit")):
        return True
    if "endonuclease" in text:
        return True
    return False


def _hit_text(hit: DomainHit) -> str:
    text = f"{hit.model_name} {hit.model_acc} {hit.model_description}".lower()
    text = text.replace("_", " ").replace("-", " ").replace("/", " ")
    return " ".join(text.split())


def _has_dna_or_rm_mtase_text(text: str) -> bool:
    if _has_word(text, "dam") or _has_word(text, "dcm") or _has_word(text, "hsdm"):
        return True
    return _has_any(
        text,
        (
            "dna methyltransferase",
            "dna methylase",
            "adenine methyltransferase",
            "adenine methylase",
            "cytosine methyltransferase",
            "cytosine methylase",
            "n 6 methyltransferase",
            "n 6 methylase",
            "n 6 dna methyltransferase",
            "n 6 dna methylase",
            "n 4 methyltransferase",
            "n 4 methylase",
            "restriction modification methyltransferase",
            "restriction modification methylase",
            "restriction modification system methyltransferase",
            "type i modification methylase",
            "type i modification methyltransferase",
            "type iii mod",
            "type iii modification subunit",
        ),
    )


def _has_any(text: str, needles: tuple[str, ...]) -> bool:
    return any(needle in text for needle in needles)


def _has_word(text: str, word: str) -> bool:
    return bool(re.search(rf"\b{re.escape(word)}\b", text))


def _model_acc_in(hit: DomainHit, accessions: set[str]) -> bool:
    normalized = {_base_acc(hit.model_acc), _base_acc(hit.model_name)}
    return bool(normalized & accessions)


def _base_acc(acc: str) -> str:
    return acc.split(".", 1)[0].upper()


def confidence_from_evalue(evalue: float) -> float:
    e = max(float(evalue), 1e-300)
    score = (-math.log10(e) - 5.0) / 50.0
    return max(0.0, min(1.0, score))


def _row_sort_key(row: dict[str, str]) -> tuple[str, int, str]:
    contig = row.get("contig") or "~"
    start_raw = row.get("start_1based") or ""
    try:
        start = int(start_raw)
    except Exception:
        start = 1_000_000_000
    return (contig, start, row.get("candidate_id") or "")


def _safe_int(value: Optional[str]) -> int:
    try:
        return int(value or "0")
    except Exception:
        return 0
