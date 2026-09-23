from __future__ import annotations

import json
import shutil
from pathlib import Path
import subprocess
from typing import Optional

import pytest

from mtase_motif.candidate_discovery import (
    GeneCoord,
    NeighborhoodSummary,
    build_candidates,
    empty_neighborhood_summary,
    locus_group_id_for,
)
from mtase_motif.config import resolve_motif_thresholds
from mtase_motif.contribution import write_db_contribution
import mtase_motif.motif_inference as motif_inference
from mtase_motif.motif_inference import infer_motifs
from mtase_motif.pipeline_support import (
    extract_candidate_proteins,
)
from mtase_motif.rebase_search import run_blast, run_mmseqs, search_rebase
from mtase_motif.scanning import scan_and_summarize
from mtase_motif.util import MtaseMotifError


def _candidate_tsv(path: Path) -> None:
    path.write_text(
        "candidate_id\tcontig\tstart\tend\tstrand\tdomains\ttype_hint\tmethylation_hint\tneighborhood_features\tconfidence\trationale\n"
        "cand1\tctg1\t1\t100\t+\tpfam:PF01555(N6_N4_Mtase):1e-40\ttype_II_or_orphan_like\tm6A/m4C\twindow_bp=10000\t0.9\tpfam_hit\n"
    )


def _enzymes_tsv(path: Path) -> None:
    path.write_text(
        "enzyme_id\tnames\ttype\trecognition_seq_iupac\tmethylation\tevidence\n"
        "EcoRI\tEcoRI\tunknown\tGAATTC\tm6A\trebase_emboss\n"
    )


def _candidate_rows(path: Path) -> list[dict[str, str]]:
    lines = path.read_text().splitlines()
    if len(lines) <= 1:
        return []
    header = lines[0].split("\t")
    return [dict(zip(header, line.split("\t"))) for line in lines[1:]]


def _build_candidate_rows(
    tmp_path: Path,
    *,
    pfam_text: str = "",
    tigr_text: str = "",
    gff_text: Optional[str] = None,
) -> list[dict[str, str]]:
    pfam_domtbl = tmp_path / "pfam.domtblout"
    tigr_domtbl = tmp_path / "tigr.domtblout"
    gff = tmp_path / "genes.gff"
    out_tsv = tmp_path / "mtase_candidates.tsv"

    pfam_domtbl.write_text(pfam_text)
    tigr_domtbl.write_text(tigr_text)
    gff.write_text(
        gff_text
        if gff_text is not None
        else "ctg1\tProdigal:2.6\tCDS\t100\t900\t.\t+\t0\tID=1_9;partial=00;start_type=ATG;\n"
    )

    build_candidates(
        pfam_domtbl_path=pfam_domtbl,
        tigr_domtbl_path=tigr_domtbl,
        gff_path=gff,
        out_path=out_tsv,
        pfam_evalue_thresh=1e-5,
        tigr_evalue_thresh=1e-5,
        max_domains=5,
    )
    return _candidate_rows(out_tsv)


def test_build_candidates_maps_prodigal_protein_ids_back_to_gff_coords(tmp_path: Path) -> None:
    pfam_domtbl = tmp_path / "pfam.domtblout"
    tigr_domtbl = tmp_path / "tigr.domtblout"
    gff = tmp_path / "genes.gff"
    out_tsv = tmp_path / "mtase_candidates.tsv"

    pfam_domtbl.write_text(
        "N6_N4_Mtase PF01555.25 100 ctg1_42 - 300 1e-30 200.0 0.0 1 1 1e-50 1e-50 200.0 0.0 1 100 1 100 1 100 0.99 DNA methylase\n"
    )
    tigr_domtbl.write_text("")
    gff.write_text(
        "ctg1\tProdigal:2.6\tCDS\t100\t500\t.\t+\t0\tID=1_42;partial=00;start_type=ATG;\n"
    )

    build_candidates(
        pfam_domtbl_path=pfam_domtbl,
        tigr_domtbl_path=tigr_domtbl,
        gff_path=gff,
        out_path=out_tsv,
        pfam_evalue_thresh=1e-5,
        tigr_evalue_thresh=1e-5,
        max_domains=5,
    )

    lines = out_tsv.read_text().splitlines()
    assert len(lines) == 2
    header = lines[0].split("\t")
    row = dict(zip(header, lines[1].split("\t")))
    assert row["candidate_id"] == "ctg1_42"
    assert row["contig"] == "ctg1"
    assert row["candidate_type_hint"] == "type_II_or_orphan_like"


def test_build_candidates_adds_named_rebase_rescue_candidate(
    tmp_path: Path,
    monkeypatch,
) -> None:
    pfam_domtbl = tmp_path / "pfam.domtblout"
    tigr_domtbl = tmp_path / "tigr.domtblout"
    gff = tmp_path / "genes.gff"
    proteins = tmp_path / "proteins.faa"
    rebase_proteins = tmp_path / "rebase_proteins.faa"
    out_tsv = tmp_path / "mtase_candidates.tsv"

    pfam_domtbl.write_text("")
    tigr_domtbl.write_text("")
    gff.write_text(
        "ctg1\tProdigal:2.6\tCDS\t100\t936\t.\t+\t0\tID=1_3567;partial=00;start_type=ATG;\n"
    )
    proteins.write_text(">ctg1_3567\nMPEPTIDE\n")
    rebase_proteins.write_text(">M.EcoKDam\nMPEPTIDE\n>M.EcoPE144Dcm3P\nMOTHER\n")

    def fake_run(argv, capture_output, text):
        assert "-subject" in argv
        return subprocess.CompletedProcess(
            argv,
            0,
            stdout="ctg1_3567\tM.EcoKDam\t0.0\t579\t99.640\t100\t279\t278\n",
            stderr="",
        )

    monkeypatch.setattr(shutil, "which", lambda name: "/usr/bin/blastp" if name == "blastp" else None)
    monkeypatch.setattr(subprocess, "run", fake_run)

    build_candidates(
        pfam_domtbl_path=pfam_domtbl,
        tigr_domtbl_path=tigr_domtbl,
        gff_path=gff,
        out_path=out_tsv,
        proteins_faa=proteins,
        rebase_proteins=rebase_proteins,
        pfam_evalue_thresh=1e-5,
        tigr_evalue_thresh=1e-5,
        max_domains=5,
        rescue_max_evalue=1e-20,
        rescue_min_pident=70.0,
        rescue_min_qcov=80.0,
        rescue_min_tcov=80.0,
    )

    lines = out_tsv.read_text().splitlines()
    assert len(lines) == 2
    header = lines[0].split("\t")
    row = dict(zip(header, lines[1].split("\t")))
    assert row["candidate_id"] == "ctg1_3567"
    assert row["methylation_hint"] == "m6A"
    assert row["domains"] == "rebase_named:M.EcoKDam:0"
    assert "rebase_named_rescue M.EcoKDam" in row["rationale"]


def test_build_candidates_adds_rebase_only_candidate_from_full_proteome_search(
    tmp_path: Path,
) -> None:
    pfam_domtbl = tmp_path / "pfam.domtblout"
    tigr_domtbl = tmp_path / "tigr.domtblout"
    gff = tmp_path / "genes.gff"
    rebase_search = tmp_path / "rebase_all_search.tsv"
    out_tsv = tmp_path / "mtase_candidates.tsv"

    pfam_domtbl.write_text("")
    tigr_domtbl.write_text("")
    gff.write_text(
        "ctg1\tProdigal:2.6\tCDS\t100\t936\t.\t+\t0\tID=1_3567;partial=00;start_type=ATG;\n"
    )
    rebase_search.write_text(
        "query\ttarget\tevalue\tbits\tpident\tqcov\ttcov\n"
        "ctg1_3567\tM.AatII\t1e-90\t320\t96\t100\t98\n"
    )

    build_candidates(
        pfam_domtbl_path=pfam_domtbl,
        tigr_domtbl_path=tigr_domtbl,
        gff_path=gff,
        out_path=out_tsv,
        rebase_search_tsv=rebase_search,
    )

    row = _candidate_rows(out_tsv)[0]
    assert row["candidate_id"] == "ctg1_3567"
    assert row["candidate_sources"] == "rebase"
    assert row["source_combo"] == "rebase_only"
    assert row["best_rebase_hit"] == "M.AatII"
    assert row["best_rebase_pident_pct"] == "96"
    assert row["domains"] == "rebase:M.AatII:1e-90"


def test_build_candidates_does_not_scale_one_percent_blast_coverage_to_full_coverage(
    tmp_path: Path,
) -> None:
    pfam_domtbl = tmp_path / "pfam.domtblout"
    tigr_domtbl = tmp_path / "tigr.domtblout"
    gff = tmp_path / "genes.gff"
    rebase_search = tmp_path / "rebase_all_search.tsv"
    out_tsv = tmp_path / "mtase_candidates.tsv"

    pfam_domtbl.write_text("")
    tigr_domtbl.write_text("")
    gff.write_text(
        "ctg1\tProdigal:2.6\tCDS\t100\t936\t.\t+\t0\tID=1_3567;partial=00;start_type=ATG;\n"
    )
    rebase_search.write_text(
        "query\ttarget\tevalue\tbits\tpident\tqcov\ttcov\n"
        "ctg1_3567\tM.AatII\t1e-90\t320\t96\t1\t1\n"
    )

    build_candidates(
        pfam_domtbl_path=pfam_domtbl,
        tigr_domtbl_path=tigr_domtbl,
        gff_path=gff,
        out_path=out_tsv,
        rebase_search_tsv=rebase_search,
    )

    assert _candidate_rows(out_tsv) == []


def test_build_candidates_does_not_scale_sub_one_percent_identity(
    tmp_path: Path,
) -> None:
    pfam_domtbl = tmp_path / "pfam.domtblout"
    tigr_domtbl = tmp_path / "tigr.domtblout"
    gff = tmp_path / "genes.gff"
    rebase_search = tmp_path / "rebase_all_search.tsv"
    out_tsv = tmp_path / "mtase_candidates.tsv"

    pfam_domtbl.write_text("")
    tigr_domtbl.write_text("")
    gff.write_text("")
    rebase_search.write_text(
        "query\ttarget\tevalue\tbits\tpident\tqcov\ttcov\n"
        "low_identity\tM.AatII\t1e-90\t320\t0.8\t100\t100\n"
    )

    build_candidates(
        pfam_domtbl_path=pfam_domtbl,
        tigr_domtbl_path=tigr_domtbl,
        gff_path=gff,
        out_path=out_tsv,
        rebase_search_tsv=rebase_search,
    )

    assert _candidate_rows(out_tsv) == []


def test_build_candidates_requires_explicit_rebase_mtase_target_but_keeps_hmm_candidate(
    tmp_path: Path,
) -> None:
    pfam_domtbl = tmp_path / "pfam.domtblout"
    tigr_domtbl = tmp_path / "tigr.domtblout"
    gff = tmp_path / "genes.gff"
    rebase_search = tmp_path / "rebase_all_search.tsv"
    out_tsv = tmp_path / "mtase_candidates.tsv"

    pfam_domtbl.write_text(
        "N6_N4_Mtase PF01555.25 100 pfam_supported - 300 1e-30 200.0 0.0 1 1 "
        "1e-50 1e-50 200.0 0.0 1 100 1 100 1 100 0.99 DNA methylase\n"
    )
    tigr_domtbl.write_text("")
    gff.write_text("")
    rebase_search.write_text(
        "query\ttarget\tevalue\tbits\tpident\tqcov\ttcov\n"
        "specificity_only\tS.Aap10433I\t1e-100\t400\t99\t100\t100\n"
        "restriction_only\tR.Aap10433I\t1e-100\t400\t99\t100\t100\n"
        "repair_only\tV.EcoKDcm\t1e-100\t400\t99\t100\t100\n"
        "plain_restriction_only\tEco128I\t1e-100\t400\t99\t100\t100\n"
        "controller_only\tC.EcoO109I\t1e-100\t400\t99\t100\t100\n"
        "type_i_role_only\tI-EcoKI\t1e-100\t400\t99\t100\t100\n"
        "pfam_supported\tEco128I\t1e-100\t400\t99\t100\t100\n"
        "mixed\tV.EcoKDcm\t1e-100\t400\t99\t100\t100\n"
        "mixed\tM.Aap10433I\t1e-80\t300\t95\t100\t100\n"
        "m1_only\tM1.EcoKI\t1e-90\t350\t97\t100\t100\n"
        "m2_only\tM2.EcoKI\t1e-90\t350\t97\t100\t100\n"
    )

    build_candidates(
        pfam_domtbl_path=pfam_domtbl,
        tigr_domtbl_path=tigr_domtbl,
        gff_path=gff,
        out_path=out_tsv,
        rebase_search_tsv=rebase_search,
    )

    rows = {row["candidate_id"]: row for row in _candidate_rows(out_tsv)}
    assert set(rows) == {"m1_only", "m2_only", "mixed", "pfam_supported"}
    assert rows["mixed"]["best_rebase_hit"] == "M.Aap10433I"
    assert rows["mixed"]["source_combo"] == "rebase_only"
    assert rows["m1_only"]["best_rebase_hit"] == "M1.EcoKI"
    assert rows["m2_only"]["best_rebase_hit"] == "M2.EcoKI"
    assert rows["pfam_supported"]["source_combo"] == "pfam_only"


def test_build_candidates_rebase_gate_defaults_and_relaxed_overrides(
    tmp_path: Path,
) -> None:
    pfam_domtbl = tmp_path / "pfam.domtblout"
    tigr_domtbl = tmp_path / "tigr.domtblout"
    gff = tmp_path / "genes.gff"
    rebase_search = tmp_path / "rebase_all_search.tsv"
    default_out = tmp_path / "default_candidates.tsv"
    relaxed_out = tmp_path / "relaxed_candidates.tsv"

    pfam_domtbl.write_text("")
    tigr_domtbl.write_text("")
    gff.write_text("")
    rebase_search.write_text(
        "query\ttarget\tevalue\tbits\tpident\tqcov\ttcov\n"
        "evalue_only\tM.Evalue\t1e-10\t300\t95\t100\t100\n"
        "pident_only\tM.Pident\t1e-90\t300\t65\t100\t100\n"
        "qcov_only\tM.Qcov\t1e-90\t300\t95\t75\t100\n"
        "tcov_only\tM.Tcov\t1e-90\t300\t95\t100\t75\n"
    )

    build_candidates(
        pfam_domtbl_path=pfam_domtbl,
        tigr_domtbl_path=tigr_domtbl,
        gff_path=gff,
        out_path=default_out,
        rebase_search_tsv=rebase_search,
    )
    assert _candidate_rows(default_out) == []

    build_candidates(
        pfam_domtbl_path=pfam_domtbl,
        tigr_domtbl_path=tigr_domtbl,
        gff_path=gff,
        out_path=relaxed_out,
        rebase_search_tsv=rebase_search,
        rebase_candidate_max_evalue=1e-5,
        rebase_candidate_min_pident=60.0,
        rebase_candidate_min_qcov=70.0,
        rebase_candidate_min_tcov=70.0,
    )

    assert {row["candidate_id"] for row in _candidate_rows(relaxed_out)} == {
        "evalue_only",
        "pident_only",
        "qcov_only",
        "tcov_only",
    }


def test_build_candidates_uses_neighborhood_context_for_rebase_only_candidate(
    tmp_path: Path,
) -> None:
    pfam_domtbl = tmp_path / "pfam.domtblout"
    tigr_domtbl = tmp_path / "tigr.domtblout"
    gff = tmp_path / "genes.gff"
    rebase_search = tmp_path / "rebase_all_search.tsv"
    out_tsv = tmp_path / "mtase_candidates.tsv"

    pfam_domtbl.write_text("")
    tigr_domtbl.write_text(
        "ctg1_10 - 300 HsdS TIGR00010 100 1e-30 200.0 0.0 1 1 1e-45 1e-45 200.0 0.0 1 100 1 100 1 100 0.99 Type I specificity subunit\n"
        "ctg1_11 - 300 HsdR TIGR00011 100 1e-30 200.0 0.0 1 1 1e-45 1e-45 200.0 0.0 1 100 1 100 1 100 0.99 Type I restriction subunit\n"
    )
    gff.write_text(
        "ctg1\tProdigal:2.6\tCDS\t100\t900\t.\t+\t0\tID=1_9;partial=00;start_type=ATG;\n"
        "ctg1\tProdigal:2.6\tCDS\t1200\t1800\t.\t+\t0\tID=1_10;partial=00;start_type=ATG;\n"
        "ctg1\tProdigal:2.6\tCDS\t2200\t3000\t.\t+\t0\tID=1_11;partial=00;start_type=ATG;\n"
    )
    rebase_search.write_text(
        "query\ttarget\tevalue\tbits\tpident\tqcov\ttcov\n"
        "ctg1_9\tM.AatII\t1e-80\t300\t95\t100\t99\n"
    )

    build_candidates(
        pfam_domtbl_path=pfam_domtbl,
        tigr_domtbl_path=tigr_domtbl,
        gff_path=gff,
        out_path=out_tsv,
        rebase_search_tsv=rebase_search,
    )

    row = _candidate_rows(out_tsv)[0]
    assert row["candidate_id"] == "ctg1_9"
    assert row["candidate_type_hint"] == "type_I_like"
    assert "near_typeI_S=ctg1_10" in row["neighborhood_features"]
    assert "near_typeI_R=ctg1_11" in row["neighborhood_features"]
    assert "rebase_full_proteome=1" in row["neighborhood_features"]
    assert row["locus_group_id"] == "ctg1:ctg1_10+ctg1_11"


def test_locus_group_id_handles_no_partners_and_missing_coordinates() -> None:
    coord = GeneCoord(contig="ctg1", start=10, end=100, strand="+")
    assert locus_group_id_for("cand1", coord, empty_neighborhood_summary()) == "ctg1:cand1"
    assert locus_group_id_for("cand1", None, empty_neighborhood_summary()) == ""


def test_locus_group_id_groups_shared_neighbors_stably() -> None:
    coord = GeneCoord(contig="ctg1", start=10, end=100, strand="+")
    neighborhood = NeighborhoodSummary(
        type_i_s_ids=("ctg1_10",),
        type_i_r_ids=("ctg1_11", "ctg1_10"),
        type_iii_res_ids=(),
        rease_ids=("ctg1_12",),
        min_type_i_s_dist=100,
        min_type_i_r_dist=200,
        min_type_iii_res_dist=None,
        min_rease_dist=300,
    )

    assert locus_group_id_for("cand1", coord, neighborhood) == "ctg1:ctg1_10+ctg1_11+ctg1_12"


@pytest.mark.parametrize("hmm_evalue", ["1e-50", "1.1e-6"])
def test_build_candidates_merges_pfam_and_rebase_provenance(
    tmp_path: Path,
    hmm_evalue: str,
) -> None:
    pfam_domtbl = tmp_path / "pfam.domtblout"
    tigr_domtbl = tmp_path / "tigr.domtblout"
    gff = tmp_path / "genes.gff"
    rebase_search = tmp_path / "rebase_all_search.tsv"
    out_tsv = tmp_path / "mtase_candidates.tsv"

    pfam_domtbl.write_text(
        f"N6_N4_Mtase PF01555.25 100 ctg1_9 - 300 1e-30 200.0 0.0 1 1 {hmm_evalue} {hmm_evalue} 200.0 0.0 1 100 1 100 1 100 0.99 DNA methylase\n"
    )
    tigr_domtbl.write_text("")
    gff.write_text(
        "ctg1\tProdigal:2.6\tCDS\t100\t900\t.\t+\t0\tID=1_9;partial=00;start_type=ATG;\n"
    )
    rebase_search.write_text(
        "query\ttarget\tevalue\tbits\tpident\tqcov\ttcov\n"
        "ctg1_9\tM.AatII\t1e-80\t300\t95\t100\t99\n"
    )

    build_candidates(
        pfam_domtbl_path=pfam_domtbl,
        tigr_domtbl_path=tigr_domtbl,
        gff_path=gff,
        out_path=out_tsv,
        rebase_search_tsv=rebase_search,
    )

    row = _candidate_rows(out_tsv)[0]
    assert row["candidate_id"] == "ctg1_9"
    assert row["candidate_sources"] == "pfam;rebase"
    assert row["source_combo"] == "pfam+rebase"
    assert row["best_rebase_hit"] == "M.AatII"
    assert row["domains"].startswith("pfam:PF01555")
    assert float(row["candidate_evidence_score"]) == 1.0


def test_build_candidates_keeps_protein_hits_without_gff_coords(tmp_path: Path) -> None:
    pfam_domtbl = tmp_path / "pfam.domtblout"
    tigr_domtbl = tmp_path / "tigr.domtblout"
    gff = tmp_path / "genes.gff"
    out_tsv = tmp_path / "mtase_candidates.tsv"

    pfam_domtbl.write_text(
        "N6_N4_Mtase PF01555.25 100 prot1 - 300 1e-30 200.0 0.0 1 1 1e-50 1e-50 200.0 0.0 1 100 1 100 1 100 0.99 DNA methylase\n"
    )
    tigr_domtbl.write_text("")
    gff.write_text("# No gene calls produced (proteins were provided via --proteins)\n")

    build_candidates(
        pfam_domtbl_path=pfam_domtbl,
        tigr_domtbl_path=tigr_domtbl,
        gff_path=gff,
        out_path=out_tsv,
        pfam_evalue_thresh=1e-5,
        tigr_evalue_thresh=1e-5,
        max_domains=5,
    )

    lines = out_tsv.read_text().splitlines()
    assert len(lines) == 2
    header = lines[0].split("\t")
    row = dict(zip(header, lines[1].split("\t")))
    assert row["candidate_id"] == "prot1"
    assert row["contig"] == ""
    assert row["start_1based"] == ""
    assert row["end_1based"] == ""
    assert row["strand"] == ""
    assert row["candidate_type_hint"] == "type_II_or_orphan_like"
    assert "coord_source=unavailable" in row["neighborhood_features"]


def test_build_candidates_uses_hmmsearch_orientation_for_tigrfams(tmp_path: Path) -> None:
    pfam_domtbl = tmp_path / "pfam.domtblout"
    tigr_domtbl = tmp_path / "tigr.domtblout"
    gff = tmp_path / "genes.gff"
    out_tsv = tmp_path / "mtase_candidates.tsv"

    pfam_domtbl.write_text("")
    tigr_domtbl.write_text(
        "ctg1_9 - 300 Dam_methyltransferase TIGR04167 100 1e-30 200.0 0.0 1 1 1e-50 1e-50 200.0 0.0 1 100 1 100 1 100 0.99 Dam methyltransferase\n"
    )
    gff.write_text(
        "ctg1\tProdigal:2.6\tCDS\t100\t900\t.\t+\t0\tID=1_9;partial=00;start_type=ATG;\n"
    )

    build_candidates(
        pfam_domtbl_path=pfam_domtbl,
        tigr_domtbl_path=tigr_domtbl,
        gff_path=gff,
        out_path=out_tsv,
        pfam_evalue_thresh=1e-5,
        tigr_evalue_thresh=1e-5,
        max_domains=5,
    )

    lines = out_tsv.read_text().splitlines()
    assert len(lines) == 2
    header = lines[0].split("\t")
    row = dict(zip(header, lines[1].split("\t")))
    assert row["candidate_id"] == "ctg1_9"
    assert row["contig"] == "ctg1"
    assert row["methylation_hint"] == "m6A"


def test_build_candidates_ignores_hmmsearch_target_description_for_model_identity(
    tmp_path: Path,
) -> None:
    rows = _build_candidate_rows(
        tmp_path,
        tigr_text=(
            "ctg1_9 - 300 Unrelated_model TIGR99999 100 1e-30 200.0 0.0 1 1 "
            "1e-45 1e-45 200.0 0.0 1 100 1 100 1 100 0.99 "
            "HsdM Type I methyltransferase\n"
        ),
    )

    assert rows == []


def test_build_candidates_uses_hmmsearch_query_hmm_accession_without_target_description(
    tmp_path: Path,
) -> None:
    rows = _build_candidate_rows(
        tmp_path,
        tigr_text=(
            "ctg1_9 - 300 ShortName TIGR00497.1 100 1e-30 200.0 0.0 1 1 "
            "1e-45 1e-45 200.0 0.0 1 100 1 100 1 100 0.99 "
            "hypothetical protein\n"
        ),
    )

    assert len(rows) == 1
    assert rows[0]["candidate_type_hint"] == "type_I_like"
    assert rows[0]["methylation_hint"] == "m6A"


@pytest.mark.parametrize(
    "model_name",
    [
        "SAM-dependent_methyltransferase",
        "rRNA_methyltransferase",
        "tRNA_methyltransferase",
        "protein_methyltransferase",
        "small-molecule_methyltransferase",
    ],
)
def test_build_candidates_rejects_generic_tigrfam_methyltransferase_text(
    tmp_path: Path,
    model_name: str,
) -> None:
    rows = _build_candidate_rows(
        tmp_path,
        tigr_text=(
            f"ctg1_9 - 300 {model_name} TIGR99999 100 1e-30 200.0 0.0 1 1 "
            "1e-45 1e-45 200.0 0.0 1 100 1 100 1 100 0.99 "
            "hypothetical protein\n"
        ),
    )

    assert rows == []


@pytest.mark.parametrize(
    "model_name",
    [
        "DNA_adenine_methyltransferase",
        "restriction-modification_methyltransferase",
    ],
)
def test_build_candidates_accepts_dna_or_rm_specific_tigrfam_methyltransferase_text(
    tmp_path: Path,
    model_name: str,
) -> None:
    rows = _build_candidate_rows(
        tmp_path,
        tigr_text=(
            f"ctg1_9 - 300 {model_name} TIGR99999 100 1e-30 200.0 0.0 1 1 "
            "1e-45 1e-45 200.0 0.0 1 100 1 100 1 100 0.99 "
            "hypothetical protein\n"
        ),
    )

    assert len(rows) == 1


def test_build_candidates_keeps_type_i_hsdm_hint_without_neighbor_context(tmp_path: Path) -> None:
    pfam_domtbl = tmp_path / "pfam.domtblout"
    tigr_domtbl = tmp_path / "tigr.domtblout"
    gff = tmp_path / "genes.gff"
    out_tsv = tmp_path / "mtase_candidates.tsv"

    pfam_domtbl.write_text(
        "N6_N4_Mtase PF01555.25 100 ctg1_9 - 300 1e-30 200.0 0.0 1 1 1e-50 1e-50 200.0 0.0 1 100 1 100 1 100 0.99 DNA methylase\n"
    )
    tigr_domtbl.write_text(
        "ctg1_9 - 300 HsdM TIGR00001 100 1e-30 200.0 0.0 1 1 1e-45 1e-45 200.0 0.0 1 100 1 100 1 100 0.99 Type I restriction enzyme M subunit\n"
    )
    gff.write_text(
        "ctg1\tProdigal:2.6\tCDS\t100\t900\t.\t+\t0\tID=1_9;partial=00;start_type=ATG;\n"
    )

    build_candidates(
        pfam_domtbl_path=pfam_domtbl,
        tigr_domtbl_path=tigr_domtbl,
        gff_path=gff,
        out_path=out_tsv,
        pfam_evalue_thresh=1e-5,
        tigr_evalue_thresh=1e-5,
        max_domains=5,
    )

    lines = out_tsv.read_text().splitlines()
    assert len(lines) == 2
    header = lines[0].split("\t")
    row = dict(zip(header, lines[1].split("\t")))
    assert row["candidate_type_hint"] == "type_I_like"
    assert row["methylation_hint"] == "m6A"
    assert "cand_typeI_M" in row["neighborhood_features"]


def test_build_candidates_recovers_pf02384_n6_mtase_candidate(tmp_path: Path) -> None:
    pfam_domtbl = tmp_path / "pfam.domtblout"
    tigr_domtbl = tmp_path / "tigr.domtblout"
    gff = tmp_path / "genes.gff"
    out_tsv = tmp_path / "mtase_candidates.tsv"

    pfam_domtbl.write_text(
        "N6_Mtase PF02384.9 100 ctg1_9 - 300 1e-30 200.0 0.0 1 1 1e-50 1e-50 200.0 0.0 1 100 1 100 1 100 0.99 N-6 DNA methylase\n"
    )
    tigr_domtbl.write_text("")
    gff.write_text(
        "ctg1\tProdigal:2.6\tCDS\t100\t900\t.\t+\t0\tID=1_9;partial=00;start_type=ATG;\n"
    )

    build_candidates(
        pfam_domtbl_path=pfam_domtbl,
        tigr_domtbl_path=tigr_domtbl,
        gff_path=gff,
        out_path=out_tsv,
        pfam_evalue_thresh=1e-5,
        tigr_evalue_thresh=1e-5,
        max_domains=5,
    )

    rows = _candidate_rows(out_tsv)
    assert len(rows) == 1
    assert rows[0]["candidate_id"] == "ctg1_9"
    assert rows[0]["candidate_type_hint"] == "type_II_or_orphan_like"
    assert rows[0]["methylation_hint"] == "m6A"


def test_build_candidates_uses_versioned_pf02384_as_type_i_core_evidence(
    tmp_path: Path,
) -> None:
    rows = _build_candidate_rows(
        tmp_path,
        pfam_text=(
            "N6_Mtase PF02384.18 100 ctg1_9 - 300 1e-30 200.0 0.0 1 1 "
            "1e-50 1e-50 200.0 0.0 1 100 1 100 1 100 0.99 "
            "N-6 DNA methylase\n"
        ),
    )

    assert len(rows) == 1
    assert rows[0]["methylation_hint"] == "m6A"
    assert "cand_typeI_M_core_pfam" in rows[0]["neighborhood_features"]


@pytest.mark.parametrize(
    ("model_name", "model_acc", "expected_methylation"),
    [
        ("N6_N4_Mtase", "PF01555.99", "m6A/m4C"),
        ("DNA_methylase", "PF00145.99", "m5C"),
        ("Eco57I", "PF07669.18", "unknown"),
    ],
)
def test_build_candidates_normalizes_versioned_pfam_candidate_accessions(
    tmp_path: Path,
    model_name: str,
    model_acc: str,
    expected_methylation: str,
) -> None:
    rows = _build_candidate_rows(
        tmp_path,
        pfam_text=(
            f"{model_name} {model_acc} 100 ctg1_9 - 300 1e-30 200.0 0.0 1 1 "
            "1e-50 1e-50 200.0 0.0 1 100 1 100 1 100 0.99 "
            "DNA methylase\n"
        ),
    )

    assert len(rows) == 1
    assert rows[0]["methylation_hint"] == expected_methylation


@pytest.mark.parametrize(("i_evalue", "expected_count"), [("1e-10", 1), ("1e-3", 0)])
def test_eco57i_candidate_uses_existing_domain_threshold(
    tmp_path: Path, i_evalue: str, expected_count: int,
) -> None:
    rows = _build_candidate_rows(
        tmp_path,
        pfam_text=(
            "Eco57I PF07669.18 170 ctg1_9 - 1379 1e-18 52.1 0.0 1 1 "
            f"{i_evalue} {i_evalue} 29.6 0.0 2 87 681 868 680 884 0.76 "
            "Eco57I restriction-modification methylase\n"
        ),
    )
    assert len(rows) == expected_count
    if rows:
        assert rows[0]["candidate_sources"] == "pfam"
        assert rows[0]["candidate_type_hint"] == "type_II_or_orphan_like"
        assert rows[0]["methylation_hint"] == "unknown"


def test_build_candidates_pf02384_plus_pf12161_is_type_i_like(tmp_path: Path) -> None:
    pfam_domtbl = tmp_path / "pfam.domtblout"
    tigr_domtbl = tmp_path / "tigr.domtblout"
    gff = tmp_path / "genes.gff"
    out_tsv = tmp_path / "mtase_candidates.tsv"

    pfam_domtbl.write_text(
        "N6_Mtase PF02384.9 100 ctg1_9 - 300 1e-30 200.0 0.0 1 1 1e-50 1e-50 200.0 0.0 1 100 1 100 1 100 0.99 N-6 DNA methylase\n"
        "HsdM_N PF12161.2 100 ctg1_9 - 300 1e-20 100.0 0.0 1 1 1e-40 1e-40 100.0 0.0 1 80 1 80 1 80 0.99 HsdM N-terminal domain\n"
    )
    tigr_domtbl.write_text("")
    gff.write_text(
        "ctg1\tProdigal:2.6\tCDS\t100\t900\t.\t+\t0\tID=1_9;partial=00;start_type=ATG;\n"
    )

    build_candidates(
        pfam_domtbl_path=pfam_domtbl,
        tigr_domtbl_path=tigr_domtbl,
        gff_path=gff,
        out_path=out_tsv,
        pfam_evalue_thresh=1e-5,
        tigr_evalue_thresh=1e-5,
        max_domains=5,
    )

    row = _candidate_rows(out_tsv)[0]
    assert row["candidate_type_hint"] == "type_I_like"
    assert row["methylation_hint"] == "m6A"
    assert "cand_typeI_M_core_pfam" in row["neighborhood_features"]
    assert "cand_typeI_M_support_pfam" in row["neighborhood_features"]


def test_build_candidates_pf01555_plus_pf12161_is_type_i_like_with_m6a_hint(
    tmp_path: Path,
) -> None:
    rows = _build_candidate_rows(
        tmp_path,
        pfam_text=(
            "N6_N4_Mtase PF01555.25 100 ctg1_9 - 300 1e-30 200.0 0.0 1 1 "
            "1e-50 1e-50 200.0 0.0 1 100 1 100 1 100 0.99 DNA methylase\n"
            "HsdM_N PF12161.2 100 ctg1_9 - 300 1e-20 100.0 0.0 1 1 "
            "1e-40 1e-40 100.0 0.0 1 80 1 80 1 80 0.99 HsdM N-terminal domain\n"
        ),
    )

    assert len(rows) == 1
    assert rows[0]["candidate_type_hint"] == "type_I_like"
    assert rows[0]["methylation_hint"] == "m6A"


def test_build_candidates_pf12161_alone_not_strong_mtase_candidate(tmp_path: Path) -> None:
    pfam_domtbl = tmp_path / "pfam.domtblout"
    tigr_domtbl = tmp_path / "tigr.domtblout"
    gff = tmp_path / "genes.gff"
    out_tsv = tmp_path / "mtase_candidates.tsv"

    pfam_domtbl.write_text(
        "HsdM_N PF12161.2 100 ctg1_9 - 300 1e-20 100.0 0.0 1 1 1e-40 1e-40 100.0 0.0 1 80 1 80 1 80 0.99 HsdM N-terminal domain\n"
    )
    tigr_domtbl.write_text("")
    gff.write_text(
        "ctg1\tProdigal:2.6\tCDS\t100\t900\t.\t+\t0\tID=1_9;partial=00;start_type=ATG;\n"
    )

    build_candidates(
        pfam_domtbl_path=pfam_domtbl,
        tigr_domtbl_path=tigr_domtbl,
        gff_path=gff,
        out_path=out_tsv,
        pfam_evalue_thresh=1e-5,
        tigr_evalue_thresh=1e-5,
        max_domains=5,
    )

    assert _candidate_rows(out_tsv) == []


def test_build_candidates_versioned_pf12161_alone_not_strong_mtase_candidate(
    tmp_path: Path,
) -> None:
    rows = _build_candidate_rows(
        tmp_path,
        pfam_text=(
            "HsdM_N PF12161.99 100 ctg1_9 - 300 1e-20 100.0 0.0 1 1 "
            "1e-40 1e-40 100.0 0.0 1 80 1 80 1 80 0.99 HsdM N-terminal domain\n"
        ),
    )

    assert rows == []


def test_build_candidates_versioned_type_i_context_pfams_alone_are_not_candidates(
    tmp_path: Path,
) -> None:
    rows = _build_candidate_rows(
        tmp_path,
        pfam_text=(
            "Methylase_S PF01420.99 100 ctg1_10 - 300 1e-30 200.0 0.0 1 1 "
            "1e-45 1e-45 200.0 0.0 1 100 1 100 1 100 0.99 "
            "Type I restriction modification DNA specificity domain\n"
            "HSDR_N PF04313.99 100 ctg1_11 - 300 1e-30 200.0 0.0 1 1 "
            "1e-45 1e-45 200.0 0.0 1 100 1 100 1 100 0.99 "
            "Type I restriction enzyme R protein N terminus\n"
        ),
        gff_text=(
            "ctg1\tProdigal:2.6\tCDS\t1200\t1800\t.\t+\t0\tID=1_10;partial=00;start_type=ATG;\n"
            "ctg1\tProdigal:2.6\tCDS\t2200\t3000\t.\t+\t0\tID=1_11;partial=00;start_type=ATG;\n"
        ),
    )

    assert rows == []


def test_build_candidates_recovers_tigr00497_accession_only_hsdm(tmp_path: Path) -> None:
    pfam_domtbl = tmp_path / "pfam.domtblout"
    tigr_domtbl = tmp_path / "tigr.domtblout"
    gff = tmp_path / "genes.gff"
    out_tsv = tmp_path / "mtase_candidates.tsv"

    pfam_domtbl.write_text("")
    tigr_domtbl.write_text(
        "ctg1_9 - 300 ShortName TIGR00497.1 100 1e-30 200.0 0.0 1 1 1e-45 1e-45 200.0 0.0 1 100 1 100 1 100 0.99 uninformative\n"
    )
    gff.write_text(
        "ctg1\tProdigal:2.6\tCDS\t100\t900\t.\t+\t0\tID=1_9;partial=00;start_type=ATG;\n"
    )

    build_candidates(
        pfam_domtbl_path=pfam_domtbl,
        tigr_domtbl_path=tigr_domtbl,
        gff_path=gff,
        out_path=out_tsv,
        pfam_evalue_thresh=1e-5,
        tigr_evalue_thresh=1e-5,
        max_domains=5,
    )

    row = _candidate_rows(out_tsv)[0]
    assert row["candidate_type_hint"] == "type_I_like"
    assert row["methylation_hint"] == "m6A"


def test_build_candidates_recovers_tigr00497_model_name_when_accession_missing(
    tmp_path: Path,
) -> None:
    pfam_domtbl = tmp_path / "pfam.domtblout"
    tigr_domtbl = tmp_path / "tigr.domtblout"
    gff = tmp_path / "genes.gff"
    out_tsv = tmp_path / "mtase_candidates.tsv"

    pfam_domtbl.write_text("")
    tigr_domtbl.write_text(
        "ctg1_9 - 300 TIGR00497 - 100 1e-30 200.0 0.0 1 1 1e-45 1e-45 200.0 0.0 1 100 1 100 1 100 0.99 uninformative\n"
    )
    gff.write_text(
        "ctg1\tProdigal:2.6\tCDS\t100\t900\t.\t+\t0\tID=1_9;partial=00;start_type=ATG;\n"
    )

    build_candidates(
        pfam_domtbl_path=pfam_domtbl,
        tigr_domtbl_path=tigr_domtbl,
        gff_path=gff,
        out_path=out_tsv,
        pfam_evalue_thresh=1e-5,
        tigr_evalue_thresh=1e-5,
        max_domains=5,
    )

    assert _candidate_rows(out_tsv)[0]["candidate_type_hint"] == "type_I_like"


def test_build_candidates_promotes_pf02384_with_type_i_neighbors(tmp_path: Path) -> None:
    pfam_domtbl = tmp_path / "pfam.domtblout"
    tigr_domtbl = tmp_path / "tigr.domtblout"
    gff = tmp_path / "genes.gff"
    out_tsv = tmp_path / "mtase_candidates.tsv"

    pfam_domtbl.write_text(
        "N6_Mtase PF02384.9 100 ctg1_9 - 300 1e-30 200.0 0.0 1 1 1e-50 1e-50 200.0 0.0 1 100 1 100 1 100 0.99 N-6 DNA methylase\n"
    )
    tigr_domtbl.write_text(
        "ctg1_10 - 300 HsdS TIGR00010 100 1e-30 200.0 0.0 1 1 1e-45 1e-45 200.0 0.0 1 100 1 100 1 100 0.99 Type I specificity subunit\n"
        "ctg1_11 - 300 HsdR TIGR00011 100 1e-30 200.0 0.0 1 1 1e-45 1e-45 200.0 0.0 1 100 1 100 1 100 0.99 Type I restriction subunit\n"
    )
    gff.write_text(
        "ctg1\tProdigal:2.6\tCDS\t100\t900\t.\t+\t0\tID=1_9;partial=00;start_type=ATG;\n"
        "ctg1\tProdigal:2.6\tCDS\t1200\t1800\t.\t+\t0\tID=1_10;partial=00;start_type=ATG;\n"
        "ctg1\tProdigal:2.6\tCDS\t2200\t3000\t.\t+\t0\tID=1_11;partial=00;start_type=ATG;\n"
    )

    build_candidates(
        pfam_domtbl_path=pfam_domtbl,
        tigr_domtbl_path=tigr_domtbl,
        gff_path=gff,
        out_path=out_tsv,
        pfam_evalue_thresh=1e-5,
        tigr_evalue_thresh=1e-5,
        max_domains=5,
    )

    rows = _candidate_rows(out_tsv)
    assert [row["candidate_id"] for row in rows] == ["ctg1_9"]
    row = rows[0]
    assert row["candidate_type_hint"] == "type_I_like"
    assert "near_typeI_S=ctg1_10" in row["neighborhood_features"]
    assert "near_typeI_R=ctg1_11" in row["neighborhood_features"]


def test_build_candidates_uses_pfam_type_i_context_neighbors(tmp_path: Path) -> None:
    pfam_domtbl = tmp_path / "pfam.domtblout"
    tigr_domtbl = tmp_path / "tigr.domtblout"
    gff = tmp_path / "genes.gff"
    out_tsv = tmp_path / "mtase_candidates.tsv"

    pfam_domtbl.write_text(
        "N6_Mtase PF02384.9 100 ctg1_9 - 300 1e-30 200.0 0.0 1 1 1e-50 1e-50 200.0 0.0 1 100 1 100 1 100 0.99 N-6 DNA methylase\n"
        "Methylase_S PF01420.23 100 ctg1_10 - 300 1e-30 200.0 0.0 1 1 1e-45 1e-45 200.0 0.0 1 100 1 100 1 100 0.99 Type I restriction modification DNA specificity domain\n"
        "HSDR_N PF04313.17 100 ctg1_11 - 300 1e-30 200.0 0.0 1 1 1e-45 1e-45 200.0 0.0 1 100 1 100 1 100 0.99 Type I restriction enzyme R protein N terminus\n"
    )
    tigr_domtbl.write_text("")
    gff.write_text(
        "ctg1\tProdigal:2.6\tCDS\t100\t900\t.\t+\t0\tID=1_9;partial=00;start_type=ATG;\n"
        "ctg1\tProdigal:2.6\tCDS\t1200\t1800\t.\t+\t0\tID=1_10;partial=00;start_type=ATG;\n"
        "ctg1\tProdigal:2.6\tCDS\t2200\t3000\t.\t+\t0\tID=1_11;partial=00;start_type=ATG;\n"
    )

    build_candidates(
        pfam_domtbl_path=pfam_domtbl,
        tigr_domtbl_path=tigr_domtbl,
        gff_path=gff,
        out_path=out_tsv,
        pfam_evalue_thresh=1e-5,
        tigr_evalue_thresh=1e-5,
        max_domains=5,
    )

    rows = _candidate_rows(out_tsv)
    assert [row["candidate_id"] for row in rows] == ["ctg1_9"]
    row = rows[0]
    assert row["candidate_type_hint"] == "type_I_like"
    assert "near_typeI_S=ctg1_10" in row["neighborhood_features"]
    assert "near_typeI_R=ctg1_11" in row["neighborhood_features"]


def test_build_candidates_promotes_pf01555_with_strong_type_i_neighborhood(
    tmp_path: Path,
) -> None:
    pfam_domtbl = tmp_path / "pfam.domtblout"
    tigr_domtbl = tmp_path / "tigr.domtblout"
    gff = tmp_path / "genes.gff"
    out_tsv = tmp_path / "mtase_candidates.tsv"

    pfam_domtbl.write_text(
        "N6_N4_Mtase PF01555.25 100 ctg1_9 - 300 1e-30 200.0 0.0 1 1 1e-50 1e-50 200.0 0.0 1 100 1 100 1 100 0.99 DNA methylase\n"
    )
    tigr_domtbl.write_text(
        "ctg1_10 - 300 HsdS TIGR00010 100 1e-30 200.0 0.0 1 1 1e-45 1e-45 200.0 0.0 1 100 1 100 1 100 0.99 Type I specificity subunit\n"
        "ctg1_11 - 300 HsdR TIGR00011 100 1e-30 200.0 0.0 1 1 1e-45 1e-45 200.0 0.0 1 100 1 100 1 100 0.99 Type I restriction subunit\n"
    )
    gff.write_text(
        "ctg1\tProdigal:2.6\tCDS\t100\t900\t.\t+\t0\tID=1_9;partial=00;start_type=ATG;\n"
        "ctg1\tProdigal:2.6\tCDS\t1200\t1800\t.\t+\t0\tID=1_10;partial=00;start_type=ATG;\n"
        "ctg1\tProdigal:2.6\tCDS\t2200\t3000\t.\t+\t0\tID=1_11;partial=00;start_type=ATG;\n"
    )

    build_candidates(
        pfam_domtbl_path=pfam_domtbl,
        tigr_domtbl_path=tigr_domtbl,
        gff_path=gff,
        out_path=out_tsv,
        pfam_evalue_thresh=1e-5,
        tigr_evalue_thresh=1e-5,
        max_domains=5,
    )

    row = _candidate_rows(out_tsv)[0]
    assert row["candidate_type_hint"] == "type_I_like"
    assert row["methylation_hint"] == "m6A"
    assert "near_typeI_S=ctg1_10" in row["neighborhood_features"]
    assert "near_typeI_R=ctg1_11" in row["neighborhood_features"]


def test_build_candidates_does_not_promote_pf01555_with_only_weak_hsdr_neighbor(
    tmp_path: Path,
) -> None:
    pfam_domtbl = tmp_path / "pfam.domtblout"
    tigr_domtbl = tmp_path / "tigr.domtblout"
    gff = tmp_path / "genes.gff"
    out_tsv = tmp_path / "mtase_candidates.tsv"

    pfam_domtbl.write_text(
        "N6_N4_Mtase PF01555.25 100 ctg1_9 - 300 1e-30 200.0 0.0 1 1 "
        "1e-50 1e-50 200.0 0.0 1 100 1 100 1 100 0.99 DNA methylase\n"
    )
    tigr_domtbl.write_text(
        "ctg1_11 - 300 HsdR_like TIGR00011 100 1e-30 200.0 0.0 1 1 "
        "1e-45 1e-45 200.0 0.0 1 100 1 100 1 100 0.99 generic restriction protein\n"
    )
    gff.write_text(
        "ctg1\tProdigal:2.6\tCDS\t100\t900\t.\t+\t0\tID=1_9;partial=00;start_type=ATG;\n"
        "ctg1\tProdigal:2.6\tCDS\t2200\t3000\t.\t+\t0\tID=1_11;partial=00;start_type=ATG;\n"
    )

    build_candidates(
        pfam_domtbl_path=pfam_domtbl,
        tigr_domtbl_path=tigr_domtbl,
        gff_path=gff,
        out_path=out_tsv,
        pfam_evalue_thresh=1e-5,
        tigr_evalue_thresh=1e-5,
        max_domains=5,
    )

    row = _candidate_rows(out_tsv)[0]
    assert row["candidate_type_hint"] == "type_II_rm_like"
    assert row["methylation_hint"] == "m6A/m4C"
    assert "near_typeI_R=ctg1_11" in row["neighborhood_features"]


def test_build_candidates_does_not_report_hsds_or_hsdr_as_mtase_candidates(
    tmp_path: Path,
) -> None:
    pfam_domtbl = tmp_path / "pfam.domtblout"
    tigr_domtbl = tmp_path / "tigr.domtblout"
    gff = tmp_path / "genes.gff"
    out_tsv = tmp_path / "mtase_candidates.tsv"

    pfam_domtbl.write_text("")
    tigr_domtbl.write_text(
        "ctg1_10 - 300 HsdS TIGR00010 100 1e-30 200.0 0.0 1 1 1e-45 1e-45 200.0 0.0 1 100 1 100 1 100 0.99 Type I specificity subunit\n"
        "ctg1_11 - 300 HsdR TIGR00011 100 1e-30 200.0 0.0 1 1 1e-45 1e-45 200.0 0.0 1 100 1 100 1 100 0.99 Type I restriction subunit\n"
    )
    gff.write_text(
        "ctg1\tProdigal:2.6\tCDS\t1200\t1800\t.\t+\t0\tID=1_10;partial=00;start_type=ATG;\n"
        "ctg1\tProdigal:2.6\tCDS\t2200\t3000\t.\t+\t0\tID=1_11;partial=00;start_type=ATG;\n"
    )

    build_candidates(
        pfam_domtbl_path=pfam_domtbl,
        tigr_domtbl_path=tigr_domtbl,
        gff_path=gff,
        out_path=out_tsv,
        pfam_evalue_thresh=1e-5,
        tigr_evalue_thresh=1e-5,
        max_domains=5,
    )

    assert _candidate_rows(out_tsv) == []


def test_build_candidates_does_not_treat_type_iig_as_type_i(tmp_path: Path) -> None:
    pfam_domtbl = tmp_path / "pfam.domtblout"
    tigr_domtbl = tmp_path / "tigr.domtblout"
    gff = tmp_path / "genes.gff"
    out_tsv = tmp_path / "mtase_candidates.tsv"

    pfam_domtbl.write_text(
        "N6_N4_Mtase PF01555.25 100 ctg1_9 - 300 1e-30 200.0 0.0 1 1 1e-50 1e-50 200.0 0.0 1 100 1 100 1 100 0.99 DNA methylase\n"
    )
    tigr_domtbl.write_text(
        "ctg1_9 - 300 Type_IIG_MTase TIGR00002 100 1e-30 200.0 0.0 1 1 1e-45 1e-45 200.0 0.0 1 100 1 100 1 100 0.99 Type IIG methyltransferase\n"
    )
    gff.write_text(
        "ctg1\tProdigal:2.6\tCDS\t100\t900\t.\t+\t0\tID=1_9;partial=00;start_type=ATG;\n"
    )

    build_candidates(
        pfam_domtbl_path=pfam_domtbl,
        tigr_domtbl_path=tigr_domtbl,
        gff_path=gff,
        out_path=out_tsv,
        pfam_evalue_thresh=1e-5,
        tigr_evalue_thresh=1e-5,
        max_domains=5,
    )

    lines = out_tsv.read_text().splitlines()
    assert len(lines) == 2
    header = lines[0].split("\t")
    row = dict(zip(header, lines[1].split("\t")))
    assert row["candidate_type_hint"] == "type_II_or_orphan_like"


def test_build_candidates_blocks_pf02384_type_iig_from_type_i_classification(
    tmp_path: Path,
) -> None:
    rows = _build_candidate_rows(
        tmp_path,
        pfam_text=(
            "N6_Mtase PF02384.9 100 ctg1_9 - 300 1e-30 200.0 0.0 1 1 "
            "1e-50 1e-50 200.0 0.0 1 100 1 100 1 100 0.99 "
            "Type IIG restriction-modification methyltransferase\n"
        ),
    )

    assert len(rows) == 1
    assert rows[0]["candidate_type_hint"] != "type_I_like"
    assert "cand_typeIIG" in rows[0]["neighborhood_features"]


def test_build_candidates_blocks_type_iig_even_with_hsds_hsdr_context(
    tmp_path: Path,
) -> None:
    rows = _build_candidate_rows(
        tmp_path,
        pfam_text=(
            "N6_Mtase PF02384.9 100 ctg1_9 - 300 1e-30 200.0 0.0 1 1 "
            "1e-50 1e-50 200.0 0.0 1 100 1 100 1 100 0.99 "
            "Type IIG restriction-modification methyltransferase\n"
        ),
        tigr_text=(
            "ctg1_10 - 300 HsdS TIGR00010 100 1e-30 200.0 0.0 1 1 "
            "1e-45 1e-45 200.0 0.0 1 100 1 100 1 100 0.99 Type I specificity subunit\n"
            "ctg1_11 - 300 HsdR TIGR00011 100 1e-30 200.0 0.0 1 1 "
            "1e-45 1e-45 200.0 0.0 1 100 1 100 1 100 0.99 Type I restriction subunit\n"
        ),
        gff_text=(
            "ctg1\tProdigal:2.6\tCDS\t100\t900\t.\t+\t0\tID=1_9;partial=00;start_type=ATG;\n"
            "ctg1\tProdigal:2.6\tCDS\t1200\t1800\t.\t+\t0\tID=1_10;partial=00;start_type=ATG;\n"
            "ctg1\tProdigal:2.6\tCDS\t2200\t3000\t.\t+\t0\tID=1_11;partial=00;start_type=ATG;\n"
        ),
    )

    assert len(rows) == 1
    assert rows[0]["candidate_type_hint"] != "type_I_like"
    assert "near_typeI_S=ctg1_10" in rows[0]["neighborhood_features"]
    assert "near_typeI_R=ctg1_11" in rows[0]["neighborhood_features"]


def test_build_candidates_blocks_type_iig_rease_mtase_fusion_text_from_type_i(
    tmp_path: Path,
) -> None:
    rows = _build_candidate_rows(
        tmp_path,
        pfam_text=(
            "N6_Mtase PF02384.9 100 ctg1_9 - 300 1e-30 200.0 0.0 1 1 "
            "1e-50 1e-50 200.0 0.0 1 100 1 100 1 100 0.99 "
            "Type IIG restriction endonuclease methyltransferase fusion\n"
        ),
    )

    assert len(rows) == 1
    assert rows[0]["candidate_type_hint"] != "type_I_like"


def test_build_candidates_uses_best_candidate_hit_not_stronger_support_hit(
    tmp_path: Path,
) -> None:
    rows = _build_candidate_rows(
        tmp_path,
        pfam_text=(
            "HsdM_N PF12161.2 100 ctg1_9 - 300 1e-80 300.0 0.0 1 1 "
            "1e-80 1e-80 300.0 0.0 1 80 1 80 1 80 0.99 HsdM N-terminal domain\n"
            "N6_N4_Mtase PF01555.25 100 ctg1_9 - 300 1e-20 100.0 0.0 1 1 "
            "1e-20 1e-20 100.0 0.0 1 100 1 100 1 100 0.99 DNA methylase\n"
        ),
    )

    assert len(rows) == 1
    assert rows[0]["candidate_type_hint"] == "type_I_like"
    assert rows[0]["methylation_hint"] == "m6A"
    assert "pfam_hit PF01555(N6_N4_Mtase)" in rows[0]["rationale"]


def test_build_candidates_context_domains_and_generic_tigr_hit_do_not_make_candidate(
    tmp_path: Path,
) -> None:
    rows = _build_candidate_rows(
        tmp_path,
        pfam_text=(
            "Methylase_S PF01420.23 100 ctg1_9 - 300 1e-80 300.0 0.0 1 1 "
            "1e-80 1e-80 300.0 0.0 1 100 1 100 1 100 0.99 "
            "Type I restriction modification DNA specificity domain\n"
            "HSDR_N PF04313.17 100 ctg1_9 - 300 1e-70 280.0 0.0 1 1 "
            "1e-70 1e-70 280.0 0.0 1 100 1 100 1 100 0.99 "
            "Type I restriction enzyme R protein N terminus\n"
        ),
        tigr_text=(
            "ctg1_9 - 300 SAM-dependent_methyltransferase TIGR99999 100 1e-20 100.0 "
            "0.0 1 1 1e-20 1e-20 100.0 0.0 1 100 1 100 1 100 0.99 "
            "hypothetical protein\n"
        ),
    )

    assert rows == []


def test_extract_candidate_proteins_strips_terminal_stop_codons(tmp_path: Path) -> None:
    proteins = tmp_path / "proteins.faa"
    candidates = tmp_path / "candidates.tsv"
    out_faa = tmp_path / "mtase_candidates.faa"

    proteins.write_text(">cand1\nMPEPTIDE*\n>other\nMOTHER*\n")
    candidates.write_text(
        "candidate_id\tcontig\tstart\tend\tstrand\tdomains\ttype_hint\tmethylation_hint\tneighborhood_features\tconfidence\trationale\n"
        "cand1\tctg1\t1\t10\t+\tpfam:PF01555(N6_N4_Mtase):1e-50\ttype_II_or_orphan_like\tm6A/m4C\twindow_bp=10000\t1.0\tpfam_hit\n"
    )

    extract_candidate_proteins(proteins_faa=proteins, candidates_tsv=candidates, out_faa=out_faa)

    text = out_faa.read_text()
    assert ">cand1\nMPEPTIDE\n" == text


def test_rebase_search_parses_blast_output_with_length_based_target_coverage(
    tmp_path: Path,
    monkeypatch,
) -> None:
    query = tmp_path / "candidates.faa"
    out_tsv = tmp_path / "rebase_search.tsv"
    blast_prefix = tmp_path / "blast" / "rebase_proteins"

    query.write_text(">cand1\nMPEPTIDE\n")
    blast_prefix.parent.mkdir(parents=True)
    for ext in (".pin", ".psq", ".phr"):
        Path(str(blast_prefix) + ext).write_text("")

    captured: dict[str, list[str]] = {}

    def fake_run(argv, capture_output, text):
        captured["argv"] = argv
        assert "qcovs slen length" in argv[-1]
        return subprocess.CompletedProcess(
            argv,
            0,
            stdout="cand1\tM.EcoDcm\t0.0\t987\t100.000\t100\t472\t472\n",
            stderr="",
        )

    monkeypatch.setattr(shutil, "which", lambda name: "/usr/bin/blastp" if name == "blastp" else None)
    monkeypatch.setattr(subprocess, "run", fake_run)

    search_rebase(
        query_faa=query,
        out_tsv=out_tsv,
        threads=1,
        mmseqs_db=tmp_path / "missing_mmseqs",
        blast_db=blast_prefix,
        max_evalue=1e-20,
    )

    argv = captured["argv"]
    assert argv[argv.index("-evalue") + 1] == "1e-20"
    lines = out_tsv.read_text().splitlines()
    assert lines == [
        "query\ttarget\tevalue\tbits\tpident\tqcov\ttcov",
        "cand1\tM.EcoDcm\t0.0\t987\t100.000\t100\t100",
    ]


def test_rebase_search_normalizes_mmseqs_fractional_coverage_metrics(
    tmp_path: Path,
    monkeypatch,
) -> None:
    query = tmp_path / "candidates.faa"
    out_tsv = tmp_path / "rebase_search.tsv"

    query.write_text(">cand1\nMPEPTIDE\n")

    def fake_run(argv, capture_output=True, text=True):
        if argv[1] == "convertalis":
            raw_out = Path(argv[5])
            raw_out.parent.mkdir(parents=True, exist_ok=True)
            raw_out.write_text("cand1\tM.AatII\t1e-40\t100\t1\t1\t0.5\n")
        return subprocess.CompletedProcess(argv, 0, stdout="", stderr="")

    monkeypatch.setattr(shutil, "which", lambda name: "/usr/bin/mmseqs" if name == "mmseqs" else None)
    monkeypatch.setattr(subprocess, "run", fake_run)

    run_mmseqs(
        query_faa=query,
        target_db=tmp_path / "mmseqs" / "rebase_proteins",
        out_tsv=out_tsv,
        header="query\ttarget\tevalue\tbits\tpident\tqcov\ttcov\n",
        threads=1,
    )

    lines = out_tsv.read_text().splitlines()
    assert lines == [
        "query\ttarget\tevalue\tbits\tpident\tqcov\ttcov",
        "cand1\tM.AatII\t1e-40\t100\t1\t100\t50",
    ]


def _run_motif_calls(
    tmp_path: Path,
    *,
    search_rows: list[str],
    locus_search_rows: Optional[list[str]] = None,
    min_pident: float = 30.0,
    min_qcov: float = 50.0,
    min_tcov: float = 50.0,
    protein_map_rows: Optional[list[str]] = None,
    cluster_label_rows: Optional[list[str]] = None,
    candidate_type_hint: str = "type_II_or_orphan_like",
    candidate_methylation_hint: str = "m6A/m4C",
    candidate_neighborhood_features: str = "window_bp=10000",
) -> tuple[Path, Path, Path]:
    candidates = tmp_path / "candidates.tsv"
    search = tmp_path / "search.tsv"
    locus_search = tmp_path / "locus_search.tsv"
    enzymes = tmp_path / "enzymes.tsv"
    protein_map = tmp_path / "rebase_protein_map.tsv"
    cluster_labels = tmp_path / "rebase_cluster_labels.tsv"
    call_tsv = tmp_path / "cand1.tsv"
    consensus = tmp_path / "consensus.txt"
    pwm = tmp_path / "pwm.meme"

    candidates.write_text(
        "candidate_id\tcontig\tstart\tend\tstrand\tdomains\ttype_hint\tmethylation_hint\tneighborhood_features\tconfidence\trationale\n"
        "cand1\tctg1\t1\t100\t+\tpfam:PF01555(N6_N4_Mtase):1e-40\t"
        f"{candidate_type_hint}\t{candidate_methylation_hint}\t{candidate_neighborhood_features}\t0.9\tpfam_hit\n"
    )
    search.write_text("query\ttarget\tevalue\tbits\tpident\tqcov\ttcov\n" + "".join(search_rows))
    if locus_search_rows is not None:
        locus_search.write_text(
            "query\ttarget\tevalue\tbits\tpident\tqcov\ttcov\n" + "".join(locus_search_rows)
        )
    _enzymes_tsv(enzymes)
    if protein_map_rows is not None:
        protein_map.write_text(
            "protein_id\tenzyme_id\tmatched_name\tmotif_iupac\tmethylation\tmapping_method\t"
            "methylation_raw\tmethylation_source\tmethylation_conflict\n"
            + "".join(protein_map_rows)
        )
    if cluster_label_rows is not None:
        cluster_labels.write_text(
            "protein_id\tcluster_id\trepresentative_id\tcluster_size\tmotif_iupac\tmethylation\tconfidence\tlabel_method\tbest_subject_id\tbest_evalue\tbest_bits\tbest_pident\tbest_qcov\tbest_tcov\tsupport_count\n"
            + "".join(cluster_label_rows)
        )

    infer_motifs(
        candidates_tsv=candidates,
        search_tsv=search,
        enzymes_tsv=enzymes,
        out_calls=call_tsv,
        candidate_id="cand1",
        consensus_out=consensus,
        pwm_out=pwm,
        locus_search_tsv=locus_search if locus_search_rows is not None else None,
        protein_map_tsv=protein_map if protein_map_rows is not None else None,
        cluster_labels_tsv=cluster_labels if cluster_label_rows is not None else None,
        max_evalue=1e-5,
        min_pident=min_pident,
        min_qcov=min_qcov,
        min_tcov=min_tcov,
    )
    return call_tsv, consensus, pwm


def _run_scan_and_qc(
    *,
    genome: Path,
    candidates: Path,
    call_tsv: Path,
    pwm: Path,
    fimo_tsv: Path,
    qc_json: Path,
    summary_tsv: Path,
) -> None:
    scan_and_summarize(
        genome_fa=genome,
        candidates_tsv=candidates,
        candidate_id="cand1",
        call_tsv=call_tsv,
        pwm_path=pwm,
        out_fimo=fimo_tsv,
        out_qc=qc_json,
        out_summary=summary_tsv,
        fimo_thresh=1e-4,
        bg_order=0,
    )


def test_consensus_hit_collapses_reverse_complement_motifs() -> None:
    resolved_hits = [
        motif_inference.ResolvedHit(
            hit=motif_inference.Hit("M.Forward", 1e-20, 100.0, 80.0, 90.0, 90.0),
            motif_iupac="GACC",
            methylation="m6A",
            method="rebase_homology",
        ),
        motif_inference.ResolvedHit(
            hit=motif_inference.Hit("M.Reverse", 1e-15, 95.0, 78.0, 88.0, 88.0),
            motif_iupac="GGTC",
            methylation="m6A",
            method="rebase_homology",
        ),
    ]

    consensus = motif_inference.choose_consensus_hit(resolved_hits)

    assert consensus is not None
    assert consensus.motif_iupac == "GACC"
    assert consensus.methylation == "m6A"
    assert consensus.method == "rebase_consensus"


def test_assignment_rows_merge_equivalent_and_redundant_alternate_motifs() -> None:
    row = {
        "candidate_id": "cand1",
        "assignment_state": "linked",
        "motif_iupac": "GAATTC",
        "methylation": "m6A",
        "confidence": "high",
        "method": "rebase_homology",
        "hit_id": "M.Primary",
        "related_motif_iupac": "GAATTC",
        "related_methylation": "m6A",
        "related_confidence": "medium",
        "related_method": "candidate_homology_family",
        "related_candidate_id": "cand2",
        "hint_motif_iupac": "AATT",
        "hint_methylation": "m6A",
        "hint_confidence": "low",
        "hint_method": "rebase_family_hint",
        "hint_hit_id": "M.Hint",
    }

    rows = motif_inference.build_assignment_rows(row)

    assert len(rows) == 1
    assert rows[0]["assignment_role"] == "primary"
    assert rows[0]["motif_iupac"] == "GAATTC"


def test_motif_calls_candidate_mode_uses_rebase_cluster_transfer(tmp_path: Path) -> None:
    call_tsv, consensus, _pwm = _run_motif_calls(
        tmp_path,
        search_rows=["cand1\tM.OrfCluster1P\t0\t600\t100\t100\t100\n"],
        cluster_label_rows=[
            "M.OrfCluster1P\tcluster1\tM.OrfCluster1P\t18\tATGCAT\tm6A\thigh\tneighbor_duplicate_consensus\tM.AvaIII\t7.9e-108\t311\t55.435\t93\t93.5593\t1\n"
        ],
    )

    lines = call_tsv.read_text().splitlines()
    header = lines[0].split("\t")
    row = dict(zip(header, lines[1].split("\t")))
    assert row["hit_id"] == "M.AvaIII"
    assert row["motif_iupac"] == "ATGCAT"
    assert row["methylation"] == "m6A"
    assert row["mod_position"] == ""
    assert row["motif_class"] == "palindromic"
    assert row["motif_canonical_iupac"] == "ATGCAT"
    assert row["motif_reverse_complement_iupac"] == "ATGCAT"
    assert row["assignment_state"] == "linked"
    assert row["confidence"] == "high"
    assert row["method"] == "rebase_cluster_transfer"
    assert row["transfer_source_id"] == "M.OrfCluster1P"
    assert consensus.read_text() == "ATGCAT\n"


def test_motif_calls_candidate_mode_reports_no_motif(tmp_path: Path) -> None:
    call_tsv, consensus, pwm = _run_motif_calls(tmp_path, search_rows=[])

    lines = call_tsv.read_text().splitlines()
    header = lines[0].split("\t")
    row = dict(zip(header, lines[1].split("\t")))
    assert row["candidate_id"] == "cand1"
    assert row["motif_iupac"] == ""
    assert row["assignment_state"] == "unresolved"
    assert row["confidence"] == ""
    assert row["method"] == "no_motif"
    assert consensus.read_text() == "\n"
    assert "# No motif inferred for cand1" in pwm.read_text()


def test_motif_calls_candidate_mode_scales_fractional_mmseqs_metrics(tmp_path: Path) -> None:
    call_tsv, consensus, _pwm = _run_motif_calls(
        tmp_path,
        search_rows=["cand1\tEcoRI\t1e-40\t200\t0.55\t0.80\t0.75\n"],
        min_pident=50.0,
        min_qcov=50.0,
        min_tcov=50.0,
    )

    lines = call_tsv.read_text().splitlines()
    header = lines[0].split("\t")
    row = dict(zip(header, lines[1].split("\t")))
    assert row["hit_pident"] == "55"
    assert row["hit_qcov"] == "80"
    assert row["hit_tcov"] == "75"
    assert row["motif_iupac"] == "GAATTC"
    assert row["confidence"] == "medium"
    assert row["method"] == "rebase_homology"
    assert consensus.read_text() == "GAATTC\n"


def test_motif_calls_candidate_mode_uses_named_rebase_fallback_for_dcm(tmp_path: Path) -> None:
    call_tsv, consensus, _pwm = _run_motif_calls(
        tmp_path,
        search_rows=["cand1\tM.EcoPE144Dcm3P\t0\t987\t100\t100\t100\n"],
    )

    lines = call_tsv.read_text().splitlines()
    header = lines[0].split("\t")
    row = dict(zip(header, lines[1].split("\t")))
    assert row["motif_iupac"] == "CCWGG"
    assert row["methylation"] == "m5C"
    assert row["mod_position"] == "2"
    assert row["mod_position_source"] == "named_enzyme_fallback"
    assert row["confidence"] == "high"
    assert row["method"] == "rebase_name_fallback"
    assert consensus.read_text() == "CCWGG\n"


def test_motif_calls_candidate_mode_uses_named_rebase_fallback_for_dam(tmp_path: Path) -> None:
    call_tsv, consensus, _pwm = _run_motif_calls(
        tmp_path,
        search_rows=["cand1\tM.EcoY204DamP\t0\t579\t99.64\t100\t100\n"],
    )

    lines = call_tsv.read_text().splitlines()
    header = lines[0].split("\t")
    row = dict(zip(header, lines[1].split("\t")))
    assert row["motif_iupac"] == "GATC"
    assert row["methylation"] == "m6A"
    assert row["confidence"] == "high"
    assert row["method"] == "rebase_name_fallback"
    assert consensus.read_text() == "GATC\n"


def test_motif_calls_candidate_mode_uses_rebase_protein_map(tmp_path: Path) -> None:
    call_tsv, consensus, _pwm = _run_motif_calls(
        tmp_path,
        search_rows=["cand1\tM.AatII\t1e-50\t300\t90\t100\t100\n"],
        protein_map_rows=["M.AatII\tAatII\tAatII\tGACGTC\tm6A\talias_strip_prefix\n"],
    )

    lines = call_tsv.read_text().splitlines()
    header = lines[0].split("\t")
    row = dict(zip(header, lines[1].split("\t")))
    assert row["motif_iupac"] == "GACGTC"
    assert row["methylation"] == "m6A"
    assert row["confidence"] == "high"
    assert row["method"] == "rebase_protein_map"
    assert consensus.read_text() == "GACGTC\n"


def test_motif_calls_fills_dam_type_only_when_name_and_motif_agree(tmp_path: Path) -> None:
    call_tsv, _consensus, _pwm = _run_motif_calls(
        tmp_path,
        search_rows=["cand1\tM.EcoEc67Dam\t0\t579\t100\t100\t100\n"],
        protein_map_rows=[
            "M.EcoEc67Dam\tM.EcoEc67Dam\tM.EcoEc67Dam\tGATC\t\tprotein_header\t\t\t\n"
        ],
    )

    lines = call_tsv.read_text().splitlines()
    row = dict(zip(lines[0].split("\t"), lines[1].split("\t")))
    assert row["methylation"] == "m6A"
    assert row["methylation_source"] == "named_enzyme_fallback"
    assert row["mod_position"] == "2"
    assert row["mod_position_source"] == "named_enzyme_fallback"
    assert row["method"] == "rebase_protein_map"
    assignment = motif_inference.build_assignment_rows(row)[0]
    assert assignment["methylation"] == "m6A"
    assert assignment["methylation_source"] == "named_enzyme_fallback"
    assert assignment["mod_position"] == "2"
    assert assignment["mod_position_source"] == "named_enzyme_fallback"


def test_motif_calls_does_not_infer_type_from_gatc_alone(tmp_path: Path) -> None:
    call_tsv, _consensus, _pwm = _run_motif_calls(
        tmp_path,
        search_rows=["cand1\tM.Generic\t0\t579\t100\t100\t100\n"],
        protein_map_rows=[
            "M.Generic\tM.Generic\tM.Generic\tGATC\t\tprotein_header\t\t\t\n"
        ],
    )

    lines = call_tsv.read_text().splitlines()
    row = dict(zip(lines[0].split("\t"), lines[1].split("\t")))
    assert row["motif_iupac"] == "GATC"
    assert row["methylation"] == ""
    assert row["methylation_source"] == ""


def test_motif_calls_preserves_explicit_type_and_provenance(tmp_path: Path) -> None:
    call_tsv, _consensus, _pwm = _run_motif_calls(
        tmp_path,
        search_rows=["cand1\tM.FakeDam\t0\t579\t100\t100\t100\n"],
        protein_map_rows=[
            "M.FakeDam\tM.FakeDam\tM.FakeDam\tGATC\tm5C\texact\t2(5)\t"
            "rebase_withref_exact\t\n"
        ],
    )

    lines = call_tsv.read_text().splitlines()
    row = dict(zip(lines[0].split("\t"), lines[1].split("\t")))
    assert row["methylation"] == "m5C"
    assert row["methylation_raw"] == "2(5)"
    assert row["methylation_source"] == "rebase_withref_exact"


def test_motif_calls_candidate_mode_resolves_header_only_rebase_protein_map(tmp_path: Path) -> None:
    cases = [
        ("M.Kpn443I", "GTGANNNNNNNTGG"),
        ("M.SenTFI", "CAGAG"),
    ]

    for protein_id, motif in cases:
        case_dir = tmp_path / protein_id
        case_dir.mkdir()
        call_tsv, consensus, _pwm = _run_motif_calls(
            case_dir,
            search_rows=[f"cand1\t{protein_id}\t0\t1000\t100\t100\t100\n"],
            protein_map_rows=[f"{protein_id}\t{protein_id}\t{protein_id}\t{motif}\t\tprotein_header\n"],
        )

        lines = call_tsv.read_text().splitlines()
        header = lines[0].split("\t")
        row = dict(zip(header, lines[1].split("\t")))
        assert row["hit_id"] == protein_id
        assert row["motif_iupac"] == motif
        assert row["assignment_state"] == "linked"
        assert row["confidence"] == "high"
        assert row["method"] == "rebase_protein_map"
        assert consensus.read_text() == f"{motif}\n"


def test_motif_calls_type_i_subexact_rebase_hit_is_hint_not_primary(tmp_path: Path) -> None:
    call_tsv, consensus, _pwm = _run_motif_calls(
        tmp_path,
        search_rows=["cand1\tM.SauTCHI\t0\t1068\t99.807\t100\t100\n"],
        protein_map_rows=["M.SauTCHI\tM.SauTCHI\tM.SauTCHI\tCCAYNNNNNNTGT\t\tprotein_header\n"],
        candidate_type_hint="type_I_like",
        candidate_methylation_hint="m6A",
        candidate_neighborhood_features="window_bp=10000;cand_typeI_M;near_typeI_S=candS;dist_typeI_S=0",
    )

    lines = call_tsv.read_text().splitlines()
    header = lines[0].split("\t")
    row = dict(zip(header, lines[1].split("\t")))
    assert row["motif_iupac"] == ""
    assert row["assignment_state"] == "ambiguous"
    assert row["method"] == "rebase_type_i_homology_ambiguous"
    assert row["hint_motif_iupac"] == "CCAYNNNNNNTGT"
    assert row["hint_method"] == "rebase_type_i_homology_hint"
    assert row["hint_confidence"] == "medium"
    assert "type_i_rebase_motif_ambiguous" in row["degraded_features"].split(";")
    assert consensus.read_text() == "\n"


def test_motif_calls_type_i_uses_nearby_specificity_subunit(tmp_path: Path) -> None:
    call_tsv, consensus, _pwm = _run_motif_calls(
        tmp_path,
        search_rows=["cand1\tM.SauTCHI\t0\t1068\t99.807\t100\t100\n"],
        locus_search_rows=["candS\tS.Lbr124I\t2.3e-108\t323\t75.243\t98\t48.4706\n"],
        protein_map_rows=[
            "M.SauTCHI\tM.SauTCHI\tM.SauTCHI\tCCAYNNNNNNTGT\t\tprotein_header\n",
            "S.Lbr124I\tS.Lbr124I\tS.Lbr124I\tYTCANNNNNNNTTRG\t\tprotein_header\n",
        ],
        candidate_type_hint="type_I_like",
        candidate_methylation_hint="m6A",
        candidate_neighborhood_features="window_bp=10000;cand_typeI_M;near_typeI_S=candS;dist_typeI_S=0",
    )

    lines = call_tsv.read_text().splitlines()
    header = lines[0].split("\t")
    row = dict(zip(header, lines[1].split("\t")))
    assert row["motif_iupac"] == "YTCANNNNNNNTTRG"
    assert row["assignment_state"] == "linked"
    assert row["method"] == "type_i_specificity_subunit"
    assert row["confidence"] == "medium"
    assert row["hit_id"] == "S.Lbr124I"
    assert row["transfer_source_id"] == "candS"
    assert row["hint_motif_iupac"] == "CCAYNNNNNNTGT"
    assert row["hint_method"] == "rebase_type_i_homology_hint"
    assert consensus.read_text() == "YTCANNNNNNNTTRG\n"


def test_motif_calls_type_i_exact_rebase_hit_remains_primary(tmp_path: Path) -> None:
    call_tsv, consensus, _pwm = _run_motif_calls(
        tmp_path,
        search_rows=["cand1\tM.Kpn443I\t0\t1046\t100\t100\t100\n"],
        protein_map_rows=[
            "M.Kpn443I\tM.Kpn443I\tM.Kpn443I\tGTGANNNNNNNTGG\t\tprotein_header\n"
        ],
        candidate_type_hint="type_I_like",
        candidate_methylation_hint="m6A",
        candidate_neighborhood_features="window_bp=10000;cand_typeI_M;near_typeI_S=candS;dist_typeI_S=0",
    )

    lines = call_tsv.read_text().splitlines()
    header = lines[0].split("\t")
    row = dict(zip(header, lines[1].split("\t")))
    assert row["motif_iupac"] == "GTGANNNNNNNTGG"
    assert row["assignment_state"] == "linked"
    assert row["method"] == "rebase_protein_map"
    assert row["hint_motif_iupac"] == ""
    assert consensus.read_text() == "GTGANNNNNNNTGG\n"


def test_motif_calls_type_i_subexact_rebase_consensus_is_hint_not_primary(tmp_path: Path) -> None:
    call_tsv, consensus, _pwm = _run_motif_calls(
        tmp_path,
        search_rows=[
            "cand1\tM.UnmappedTop\t0\t1200\t100\t100\t100\n",
            "cand1\tM.SauTCHI\t0\t1068\t99.807\t100\t100\n",
            "cand1\tM.Sau55I\t0\t1068\t99.807\t100\t100\n",
        ],
        protein_map_rows=[
            "M.SauTCHI\tM.SauTCHI\tM.SauTCHI\tCCAYNNNNNNTGT\t\tprotein_header\n",
            "M.Sau55I\tM.Sau55I\tM.Sau55I\tCCAYNNNNNNTGT\t\tprotein_header\n",
        ],
        candidate_type_hint="type_I_like",
        candidate_methylation_hint="m6A",
        candidate_neighborhood_features="window_bp=10000;cand_typeI_M;near_typeI_S=candS;dist_typeI_S=0",
    )

    lines = call_tsv.read_text().splitlines()
    header = lines[0].split("\t")
    row = dict(zip(header, lines[1].split("\t")))
    assert row["motif_iupac"] == ""
    assert row["assignment_state"] == "ambiguous"
    assert row["method"] == "rebase_type_i_homology_ambiguous"
    assert row["hit_id"] == "M.SauTCHI"
    assert row["hint_motif_iupac"] == "ACANNNNNNRTGG"
    assert row["hint_method"] == "rebase_type_i_homology_hint"
    assert consensus.read_text() == "\n"


def test_motif_calls_adds_methylation_support_and_upgrades_confidence(tmp_path: Path) -> None:
    candidates = tmp_path / "candidates.tsv"
    search = tmp_path / "search.tsv"
    enzymes = tmp_path / "enzymes.tsv"
    support = tmp_path / "methylation_support.tsv"
    call_tsv = tmp_path / "cand1.tsv"
    consensus = tmp_path / "consensus.txt"
    pwm = tmp_path / "pwm.meme"

    _candidate_tsv(candidates)
    search.write_text(
        "query\ttarget\tevalue\tbits\tpident\tqcov\ttcov\n"
        "cand1\tEcoRI\t1e-10\t80\t40\t60\t60\n"
    )
    _enzymes_tsv(enzymes)
    support.write_text(
        "candidate_id\tmotif_iupac\tmethylation\tmethylated_instances\tunmethylated_instances\n"
        "cand1\tGAATTC\tm6A\t12\t3\n"
    )

    infer_motifs(
        candidates_tsv=candidates,
        search_tsv=search,
        enzymes_tsv=enzymes,
        out_calls=call_tsv,
        candidate_id="cand1",
        consensus_out=consensus,
        pwm_out=pwm,
        methylation_support_tsv=support,
        max_evalue=1e-5,
        min_pident=30.0,
        min_qcov=50.0,
        min_tcov=50.0,
    )

    lines = call_tsv.read_text().splitlines()
    header = lines[0].split("\t")
    row = dict(zip(header, lines[1].split("\t")))
    assert row["motif_iupac"] == "GAATTC"
    assert row["confidence"] == "medium"
    assert row["methylation_support_state"] == "supported"
    assert row["methylation_support_methylated_instances"] == "12"
    assert row["methylation_support_unmethylated_instances"] == "3"
    assert row["methylation_support_covered_instances"] == "15"
    assert row["methylation_support_fraction"] == "0.800"
    assert row["confidence_before_methylation"] == "low"
    assert row["methylation_confidence_update"] == "upgraded"


def test_motif_calls_downgrades_confidence_when_methylation_support_contradicts(
    tmp_path: Path,
) -> None:
    candidates = tmp_path / "candidates.tsv"
    search = tmp_path / "search.tsv"
    enzymes = tmp_path / "enzymes.tsv"
    support = tmp_path / "methylation_support.tsv"
    call_tsv = tmp_path / "cand1.tsv"
    consensus = tmp_path / "consensus.txt"
    pwm = tmp_path / "pwm.meme"

    _candidate_tsv(candidates)
    search.write_text(
        "query\ttarget\tevalue\tbits\tpident\tqcov\ttcov\n"
        "cand1\tEcoRI\t1e-80\t300\t90\t100\t100\n"
    )
    _enzymes_tsv(enzymes)
    support.write_text(
        "candidate_id\tmotif_iupac\tmethylation\tmethylated_instances\tunmethylated_instances\n"
        "cand1\tGAATTC\tm6A\t0\t20\n"
    )

    infer_motifs(
        candidates_tsv=candidates,
        search_tsv=search,
        enzymes_tsv=enzymes,
        out_calls=call_tsv,
        candidate_id="cand1",
        consensus_out=consensus,
        pwm_out=pwm,
        methylation_support_tsv=support,
        max_evalue=1e-5,
        min_pident=30.0,
        min_qcov=50.0,
        min_tcov=50.0,
    )

    lines = call_tsv.read_text().splitlines()
    header = lines[0].split("\t")
    row = dict(zip(header, lines[1].split("\t")))
    assert row["confidence"] == "low"
    assert row["methylation_support_state"] == "contradicted"
    assert row["confidence_before_methylation"] == "high"
    assert row["methylation_confidence_update"] == "downgraded"
    assert "methylation_support_contradiction" in row["degraded_features"]


def test_motif_calls_scores_architecture_agreement_and_downgrades_conflict(
    tmp_path: Path,
) -> None:
    candidates = tmp_path / "candidates.tsv"
    search = tmp_path / "search.tsv"
    enzymes = tmp_path / "enzymes.tsv"
    call_tsv = tmp_path / "cand1.tsv"
    consensus = tmp_path / "consensus.txt"
    pwm = tmp_path / "pwm.meme"

    candidates.write_text(
        "candidate_id\tcontig\tstart\tend\tstrand\tdomains\ttype_hint\tmethylation_hint\tneighborhood_features\tconfidence\trationale\n"
        "cand1\tctg1\t1\t100\t+\tpfam:PF00145(DNA_methylase):1e-80\ttype_II_rm_like\tm5C\twindow_bp=10000\t1.0\tpfam_hit\n"
    )
    search.write_text(
        "query\ttarget\tevalue\tbits\tpident\tqcov\ttcov\n"
        "cand1\tNonPal\t1e-80\t300\t90\t100\t100\n"
    )
    enzymes.write_text(
        "enzyme_id\tnames\ttype\trecognition_seq_iupac\tmethylation\tevidence\n"
        "NonPal\tNonPal\tunknown\tGACC\tm6A\ttest\n"
    )

    infer_motifs(
        candidates_tsv=candidates,
        search_tsv=search,
        enzymes_tsv=enzymes,
        out_calls=call_tsv,
        candidate_id="cand1",
        consensus_out=consensus,
        pwm_out=pwm,
        max_evalue=1e-5,
        min_pident=30.0,
        min_qcov=50.0,
        min_tcov=50.0,
    )

    lines = call_tsv.read_text().splitlines()
    header = lines[0].split("\t")
    row = dict(zip(header, lines[1].split("\t")))
    assert row["motif_iupac"] == "GACC"
    assert row["motif_class"] == "non_palindromic"
    assert row["motif_architecture_agreement"] == "inconsistent"
    assert row["motif_architecture_score"] == "0.000"
    assert row["confidence_before_architecture"] == "high"
    assert row["architecture_confidence_update"] == "downgraded"
    assert row["confidence"] == "medium"
    assert "motif_architecture_inconsistent" in row["degraded_features"]


def test_motif_architecture_treats_orphan_like_type_ii_as_weak_not_conflict() -> None:
    assert motif_inference.motif_architecture_agreement(
        "type_II_or_orphan_like", "non_palindromic"
    ) == ("weak", 0.5)
    assert motif_inference.motif_architecture_agreement("type_II_rm_like", "non_palindromic") == (
        "inconsistent",
        0.0,
    )


def test_motif_calls_optionally_rescues_unresolved_from_methylation_support(
    tmp_path: Path,
) -> None:
    candidates = tmp_path / "candidates.tsv"
    search = tmp_path / "search.tsv"
    enzymes = tmp_path / "enzymes.tsv"
    support = tmp_path / "methylation_support.tsv"
    call_tsv = tmp_path / "cand1.tsv"
    consensus = tmp_path / "consensus.txt"
    pwm = tmp_path / "pwm.meme"

    _candidate_tsv(candidates)
    search.write_text("query\ttarget\tevalue\tbits\tpident\tqcov\ttcov\n")
    _enzymes_tsv(enzymes)
    support.write_text(
        "candidate_id\tmotif_iupac\tmethylation\tmethylated_instances\tunmethylated_instances\n"
        "cand1\tGATC\tm6A\t10\t0\n"
    )

    infer_motifs(
        candidates_tsv=candidates,
        search_tsv=search,
        enzymes_tsv=enzymes,
        out_calls=call_tsv,
        candidate_id="cand1",
        consensus_out=consensus,
        pwm_out=pwm,
        methylation_support_tsv=support,
        methylation_rescue_unresolved=True,
    )

    lines = call_tsv.read_text().splitlines()
    header = lines[0].split("\t")
    row = dict(zip(header, lines[1].split("\t")))
    assert row["motif_iupac"] == "GATC"
    assert row["method"] == "methylation_support_rescue"
    assert row["methylation_support_state"] == "supported"
    assert row["confidence"] == "medium"


def test_motif_calls_does_not_use_methylation_rescue_by_default(
    tmp_path: Path,
) -> None:
    candidates = tmp_path / "candidates.tsv"
    search = tmp_path / "search.tsv"
    enzymes = tmp_path / "enzymes.tsv"
    support = tmp_path / "methylation_support.tsv"
    call_tsv = tmp_path / "cand1.tsv"
    consensus = tmp_path / "consensus.txt"
    pwm = tmp_path / "pwm.meme"

    _candidate_tsv(candidates)
    search.write_text("query\ttarget\tevalue\tbits\tpident\tqcov\ttcov\n")
    _enzymes_tsv(enzymes)
    support.write_text(
        "candidate_id\tmotif_iupac\tmethylation\tmethylated_instances\tunmethylated_instances\n"
        "cand1\tGATC\tm6A\t10\t0\n"
    )

    infer_motifs(
        candidates_tsv=candidates,
        search_tsv=search,
        enzymes_tsv=enzymes,
        out_calls=call_tsv,
        candidate_id="cand1",
        consensus_out=consensus,
        pwm_out=pwm,
        methylation_support_tsv=support,
    )

    lines = call_tsv.read_text().splitlines()
    header = lines[0].split("\t")
    row = dict(zip(header, lines[1].split("\t")))
    assert row["motif_iupac"] == ""
    assert row["method"] == "no_motif"


def test_motif_calls_marks_direct_rebase_discovered_candidate(tmp_path: Path) -> None:
    candidates = tmp_path / "candidates.tsv"
    search = tmp_path / "search.tsv"
    enzymes = tmp_path / "enzymes.tsv"
    protein_map = tmp_path / "rebase_protein_map.tsv"
    call_tsv = tmp_path / "cand1.tsv"
    consensus = tmp_path / "consensus.txt"
    pwm = tmp_path / "pwm.meme"

    candidates.write_text(
        "candidate_id\tcontig\tstart\tend\tstrand\tdomains\ttype_hint\tmethylation_hint\tneighborhood_features\tconfidence\trationale\tcandidate_sources\tsource_combo\tbest_rebase_hit\tbest_rebase_pident\tbest_rebase_qcov\tbest_rebase_tcov\n"
        "cand1\tctg1\t1\t100\t+\trebase:M.AatII:1e-90\ttype_II_or_orphan_like\tunknown\twindow_bp=10000;rebase_full_proteome=1\t1.0\trebase_full_proteome\trebase\trebase_only\tM.AatII\t96\t100\t98\n"
    )
    search.write_text(
        "query\ttarget\tevalue\tbits\tpident\tqcov\ttcov\n"
        "cand1\tM.AatII\t1e-50\t300\t90\t100\t100\n"
    )
    _enzymes_tsv(enzymes)
    protein_map.write_text(
        "protein_id\tenzyme_id\tmatched_name\tmotif_iupac\tmethylation\tmapping_method\n"
        "M.AatII\tAatII\tAatII\tGACGTC\tm6A\talias_strip_prefix\n"
    )

    infer_motifs(
        candidates_tsv=candidates,
        search_tsv=search,
        enzymes_tsv=enzymes,
        out_calls=call_tsv,
        candidate_id="cand1",
        consensus_out=consensus,
        pwm_out=pwm,
        protein_map_tsv=protein_map,
        max_evalue=1e-5,
        min_pident=30.0,
        min_qcov=50.0,
        min_tcov=50.0,
    )

    lines = call_tsv.read_text().splitlines()
    header = lines[0].split("\t")
    row = dict(zip(header, lines[1].split("\t")))
    assert row["motif_iupac"] == "GACGTC"
    assert row["method"] == "rebase_direct_candidate"


def test_db_contribution_summarizes_candidate_source_groups(tmp_path: Path) -> None:
    candidates = tmp_path / "candidates.tsv"
    motif_calls = tmp_path / "motif_calls.tsv"
    out_tsv = tmp_path / "db_contribution.tsv"
    metrics_json = tmp_path / "run_manifest.json"

    candidates.write_text(
        "candidate_id\tcandidate_sources\tsource_combo\n"
        "cand1\tpfam\tpfam_only\n"
        "cand2\trebase\trebase_only\n"
        "cand3\tpfam;rebase\tpfam+rebase\n"
    )
    motif_calls.write_text(
        "candidate_id\tmotif_iupac\thint_motif_iupac\tassignment_state\n"
        "cand1\tGATC\t\tlinked\n"
        "cand2\t\tCCWGG\tambiguous\n"
        "cand3\t\t\tunresolved\n"
    )

    rows = write_db_contribution(
        candidates_tsv=candidates,
        motif_calls_tsv=motif_calls,
        out_tsv=out_tsv,
        metrics_json=metrics_json,
    )

    rows_by_combo = {row["source_combo"]: row for row in rows}
    assert rows_by_combo["pfam_only"]["linked"] == "1"
    assert rows_by_combo["pfam_only"]["primary_motif_calls"] == "1"
    assert rows_by_combo["rebase_only"]["ambiguous"] == "1"
    assert rows_by_combo["rebase_only"]["hint_only_motif_calls"] == "1"
    assert rows_by_combo["pfam+rebase"]["unresolved"] == "1"
    metrics = json.loads(metrics_json.read_text())
    assert metrics["total_candidates"] == 3
    assert metrics["db_contribution"][0]["candidates"] == 1
    assert isinstance(metrics["db_contribution"][0]["candidates"], int)


def test_motif_calls_candidate_mode_uses_rebase_consensus_when_best_hit_is_unmapped(tmp_path: Path) -> None:
    call_tsv, consensus, _pwm = _run_motif_calls(
        tmp_path,
        search_rows=[
            "cand1\tUnknownTop\t1e-80\t500\t95\t100\t100\n",
            "cand1\tM.AatII\t1e-60\t300\t90\t100\t100\n",
            "cand1\tM.BspRI\t1e-55\t280\t90\t100\t100\n",
        ],
        protein_map_rows=[
            "M.AatII\tAatII\tAatII\tGACGTC\tm6A\talias_strip_prefix\n",
            "M.BspRI\tBspRI\tBspRI\tGACGTC\tm6A\talias_strip_prefix\n",
        ],
    )

    lines = call_tsv.read_text().splitlines()
    header = lines[0].split("\t")
    row = dict(zip(header, lines[1].split("\t")))
    assert row["hit_id"] == "M.AatII"
    assert row["motif_iupac"] == "GACGTC"
    assert row["methylation"] == "m6A"
    assert row["confidence"] == "high"
    assert row["method"] == "rebase_consensus"
    assert consensus.read_text() == "GACGTC\n"


def test_motif_calls_candidate_mode_uses_rebase_family_transfer_for_orf_hits(
    tmp_path: Path,
    monkeypatch,
) -> None:
    candidates = tmp_path / "candidates.tsv"
    search = tmp_path / "search.tsv"
    enzymes = tmp_path / "enzymes.tsv"
    protein_map = tmp_path / "rebase_protein_map.tsv"
    rebase_proteins = tmp_path / "rebase_proteins.faa"
    rebase_motif_proteins = tmp_path / "rebase_motif_proteins.faa"
    call_tsv = tmp_path / "cand1.tsv"
    consensus = tmp_path / "consensus.txt"
    pwm = tmp_path / "pwm.meme"

    _candidate_tsv(candidates)
    search.write_text(
        "query\ttarget\tevalue\tbits\tpident\tqcov\ttcov\n"
        "cand1\tM.Orf1P\t0\t600\t100\t100\t100\n"
        "cand1\tM.Orf2P\t0\t600\t100\t100\t100\n"
    )
    _enzymes_tsv(enzymes)
    protein_map.write_text(
        "protein_id\tenzyme_id\tmatched_name\tmotif_iupac\tmethylation\tmapping_method\n"
        "M.AvaIII\tAvaIII\tAvaIII\tATGCAT\t5(6)\talias_strip_prefix\n"
    )
    rebase_proteins.write_text(
        ">M.Orf1P\nMPEPTIDE\n"
        ">M.Orf2P\nMPEPTIDE\n"
    )
    rebase_motif_proteins.write_text(
        ">M.AvaIII\nMPEPTIDE\n"
    )

    call_count = {"n": 0}

    def fake_run_counting(argv, capture_output, text):
        if argv[0] == "/usr/bin/blastp" and "-subject" in argv:
            call_count["n"] += 1
            query_path = Path(argv[argv.index("-query") + 1])
            query_text = query_path.read_text()
            query_id = query_text.splitlines()[0][1:]
            return subprocess.CompletedProcess(
                argv,
                0,
                stdout=f"{query_id}\tM.AvaIII\t1e-80\t250\t55\t95\t295\t280\n",
                stderr="",
            )
        return subprocess.CompletedProcess(argv, 0, stdout="", stderr="")

    monkeypatch.setattr(shutil, "which", lambda name: "/usr/bin/blastp" if name == "blastp" else None)
    monkeypatch.setattr(subprocess, "run", fake_run_counting)

    infer_motifs(
        candidates_tsv=candidates,
        search_tsv=search,
        enzymes_tsv=enzymes,
        out_calls=call_tsv,
        candidate_id="cand1",
        consensus_out=consensus,
        pwm_out=pwm,
        protein_map_tsv=protein_map,
        rebase_proteins=rebase_proteins,
        rebase_motif_proteins=rebase_motif_proteins,
        max_evalue=1e-5,
        min_pident=30.0,
        min_qcov=50.0,
        min_tcov=50.0,
    )

    lines = call_tsv.read_text().splitlines()
    header = lines[0].split("\t")
    row = dict(zip(header, lines[1].split("\t")))
    assert row["hit_id"] == "M.AvaIII"
    assert row["motif_iupac"] == "ATGCAT"
    assert row["methylation"] == "m6A"
    assert row["confidence"] == "medium"
    assert row["method"] == "rebase_family_transfer"
    assert row["transfer_source_id"] == "M.Orf1P"
    assert row["transfer_source_pident"] == "100"
    assert consensus.read_text() == "ATGCAT\n"
    assert call_count["n"] == 2


def test_rebase_family_subject_search_uses_temp_blast_db(tmp_path: Path, monkeypatch) -> None:
    subject = tmp_path / "rebase_motif_proteins.faa"
    subject.write_text(">M.AvaIII\nMPEPTIDE\n")
    calls: list[list[str]] = []

    def fake_run(argv, capture_output, text):
        calls.append(argv)
        if argv[0] == "/usr/bin/blastp":
            return subprocess.CompletedProcess(
                argv,
                0,
                stdout="M.Orf1P\tM.AvaIII\t1e-80\t250\t55\t95\t295\t280\n",
                stderr="",
            )
        return subprocess.CompletedProcess(argv, 0, stdout="", stderr="")

    monkeypatch.setenv("MTASE_MOTIF_REBASE_FAMILY_BLAST_THREADS", "5")
    monkeypatch.setattr(
        shutil,
        "which",
        lambda name: "/usr/bin/makeblastdb" if name == "makeblastdb" else None,
    )
    monkeypatch.setattr(subprocess, "run", fake_run)

    hits = motif_inference.run_blast_to_subject_fasta(
        blastp_exe="/usr/bin/blastp",
        query_id="M.Orf1P",
        query_seq="MPEPTIDE",
        subject_faa=subject,
        max_target_seqs=10,
        max_evalue=1e-50,
    )

    assert len(hits) == 1
    assert hits[0].subject_id == "M.AvaIII"
    assert len(calls) == 2
    assert calls[0][0] == "/usr/bin/makeblastdb"
    argv = calls[1]
    assert argv[0] == "/usr/bin/blastp"
    assert "-db" in argv
    assert "-subject" not in argv
    assert argv[argv.index("-num_threads") + 1] == "5"
    assert argv[argv.index("-evalue") + 1] == "1e-50"


def test_rebase_family_subject_search_can_reuse_cached_blast_db(
    tmp_path: Path, monkeypatch
) -> None:
    subject = tmp_path / "rebase_motif_proteins.faa"
    subject.write_text(">M.AvaIII\nMPEPTIDE\n")
    cache_dir = tmp_path / "blast_cache"
    calls: list[list[str]] = []

    def fake_run(argv, capture_output, text):
        calls.append(argv)
        if argv[0] == "/usr/bin/makeblastdb":
            db_prefix = Path(argv[argv.index("-out") + 1])
            Path(str(db_prefix) + ".pin").write_text("index\n")
            return subprocess.CompletedProcess(argv, 0, stdout="", stderr="")
        return subprocess.CompletedProcess(
            argv,
            0,
            stdout="M.Orf1P\tM.AvaIII\t1e-80\t250\t55\t95\t295\t280\n",
            stderr="",
        )

    monkeypatch.setenv("MTASE_MOTIF_REBASE_FAMILY_BLAST_DB_DIR", str(cache_dir))
    monkeypatch.setattr(
        shutil,
        "which",
        lambda name: "/usr/bin/makeblastdb" if name == "makeblastdb" else None,
    )
    monkeypatch.setattr(subprocess, "run", fake_run)

    for _ in range(2):
        hits = motif_inference.run_blast_to_subject_fasta(
            blastp_exe="/usr/bin/blastp",
            query_id="M.Orf1P",
            query_seq="MPEPTIDE",
            subject_faa=subject,
            max_target_seqs=10,
            max_evalue=1e-50,
        )
        assert hits[0].subject_id == "M.AvaIII"

    makeblastdb_calls = [argv for argv in calls if argv[0] == "/usr/bin/makeblastdb"]
    blastp_calls = [argv for argv in calls if argv[0] == "/usr/bin/blastp"]
    assert len(makeblastdb_calls) == 1
    assert len(blastp_calls) == 2
    assert all("-db" in argv for argv in blastp_calls)
    assert all(str(cache_dir / "rebase_motif_proteins") in argv for argv in blastp_calls)


def test_sensitive_thresholds_allow_single_rebase_family_rescue(
    tmp_path: Path,
    monkeypatch,
) -> None:
    candidates = tmp_path / "candidates.tsv"
    search = tmp_path / "search.tsv"
    enzymes = tmp_path / "enzymes.tsv"
    protein_map = tmp_path / "rebase_protein_map.tsv"
    rebase_proteins = tmp_path / "rebase_proteins.faa"
    rebase_motif_proteins = tmp_path / "rebase_motif_proteins.faa"
    call_tsv = tmp_path / "cand1.tsv"
    consensus = tmp_path / "consensus.txt"
    pwm = tmp_path / "pwm.meme"
    thresholds = resolve_motif_thresholds("sensitive")

    _candidate_tsv(candidates)
    search.write_text(
        "query\ttarget\tevalue\tbits\tpident\tqcov\ttcov\n"
        "cand1\tM.RemoteOrfP\t1e-4\t110\t26\t40\t35\n"
    )
    _enzymes_tsv(enzymes)
    protein_map.write_text(
        "protein_id\tenzyme_id\tmatched_name\tmotif_iupac\tmethylation\tmapping_method\n"
        "M.AvaIII\tAvaIII\tAvaIII\tATGCAT\t5(6)\talias_strip_prefix\n"
    )
    rebase_proteins.write_text(">M.RemoteOrfP\nMPEPTIDE\n")
    rebase_motif_proteins.write_text(">M.AvaIII\nMPEPTIDE\n")

    def fake_run(argv, capture_output, text):
        if argv[0] == "/usr/bin/blastp" and "-subject" in argv:
            query_path = Path(argv[argv.index("-query") + 1])
            query_id = query_path.read_text().splitlines()[0][1:]
            return subprocess.CompletedProcess(
                argv,
                0,
                stdout=f"{query_id}\tM.AvaIII\t1e-25\t82\t40\t65\t295\t148\n",
                stderr="",
            )
        return subprocess.CompletedProcess(argv, 0, stdout="", stderr="")

    monkeypatch.setattr(shutil, "which", lambda name: "/usr/bin/blastp" if name == "blastp" else None)
    monkeypatch.setattr(subprocess, "run", fake_run)

    infer_motifs(
        candidates_tsv=candidates,
        search_tsv=search,
        enzymes_tsv=enzymes,
        out_calls=call_tsv,
        candidate_id="cand1",
        consensus_out=consensus,
        pwm_out=pwm,
        protein_map_tsv=protein_map,
        rebase_proteins=rebase_proteins,
        rebase_motif_proteins=rebase_motif_proteins,
        max_evalue=thresholds.max_evalue,
        min_pident=thresholds.min_pident,
        min_qcov=thresholds.min_qcov,
        min_tcov=thresholds.min_tcov,
        family_transfer_max_evalue=thresholds.family_transfer_max_evalue,
        family_transfer_min_pident=thresholds.family_transfer_min_pident,
        family_transfer_min_qcov=thresholds.family_transfer_min_qcov,
        family_transfer_min_tcov=thresholds.family_transfer_min_tcov,
        family_transfer_min_support=thresholds.family_transfer_min_support,
    )

    lines = call_tsv.read_text().splitlines()
    header = lines[0].split("\t")
    row = dict(zip(header, lines[1].split("\t")))
    assert row["motif_iupac"] == "ATGCAT"
    assert row["confidence"] == "low"
    assert row["method"] == "rebase_family_transfer"
    assert row["transfer_source_id"] == "M.RemoteOrfP"
    assert consensus.read_text() == "ATGCAT\n"


def test_motif_calls_candidate_mode_promotes_related_candidate_motif_for_unresolved_hit(
    tmp_path: Path,
    monkeypatch,
) -> None:
    candidates = tmp_path / "candidates.tsv"
    search = tmp_path / "search.tsv"
    enzymes = tmp_path / "enzymes.tsv"
    proteins = tmp_path / "mtase_candidates.faa"
    support = tmp_path / "methylation_support.tsv"
    call_tsv = tmp_path / "cand1.tsv"
    consensus = tmp_path / "consensus.txt"
    pwm = tmp_path / "pwm.meme"

    candidates.write_text(
        "candidate_id\tcontig\tstart\tend\tstrand\tdomains\ttype_hint\tmethylation_hint\tneighborhood_features\tconfidence\trationale\n"
        "cand1\tctg1\t1\t100\t+\tpfam:PF00145(DNA_methylase):1e-80\ttype_II_or_orphan_like\tm5C\twindow_bp=10000\t1.0\tpfam_hit\n"
        "cand2\tctg1\t200\t300\t+\tpfam:PF00145(DNA_methylase):1e-80\ttype_II_or_orphan_like\tm5C\twindow_bp=10000\t1.0\tpfam_hit\n"
    )
    search.write_text(
        "query\ttarget\tevalue\tbits\tpident\tqcov\ttcov\n"
        "cand1\tM.SenDORF2P\t0\t994\t100\t100\t84.2756\n"
        "cand2\tM.EcoPE144Dcm3P\t0\t987\t100\t100\t100\n"
    )
    _enzymes_tsv(enzymes)
    proteins.write_text(">cand1\nMPEPTIDE\n>cand2\nMPEPTIDE\n")
    support.write_text(
        "candidate_id\tmotif_iupac\tmethylation\tmethylated_instances\tunmethylated_instances\n"
        "cand1\tCCWGG\tm5C\t15\t0\n"
    )

    def fake_run(argv, capture_output, text):
        assert argv[0] == "/usr/bin/blastp"
        return subprocess.CompletedProcess(
            argv,
            0,
            stdout="cand1\tcand2\t0.0\t640\t68.707\t93\t477\t441\n",
            stderr="",
        )

    monkeypatch.setattr(shutil, "which", lambda name: "/usr/bin/blastp" if name == "blastp" else None)
    monkeypatch.setattr(subprocess, "run", fake_run)

    infer_motifs(
        candidates_tsv=candidates,
        search_tsv=search,
        enzymes_tsv=enzymes,
        out_calls=call_tsv,
        candidate_id="cand1",
        consensus_out=consensus,
        pwm_out=pwm,
        candidate_proteins=proteins,
        methylation_support_tsv=support,
        max_evalue=1e-5,
        min_pident=30.0,
        min_qcov=50.0,
        min_tcov=50.0,
    )

    lines = call_tsv.read_text().splitlines()
    header = lines[0].split("\t")
    row = dict(zip(header, lines[1].split("\t")))
    assert row["motif_iupac"] == "CCWGG"
    assert row["methylation"] == "m5C"
    assert row["confidence"] == "high"
    assert row["method"] == "candidate_homology_transfer"
    assert row["related_candidate_id"] == "cand2"
    assert row["related_motif_iupac"] == "CCWGG"
    assert row["related_methylation"] == "m5C"
    assert row["related_confidence"] == "medium"
    assert row["related_method"] == "candidate_homology_family"
    assert row["methylation_support_state"] == "supported"
    assert row["confidence_before_methylation"] == "medium"
    assert row["methylation_confidence_update"] == "upgraded"
    assert consensus.read_text() == "CCWGG\n"


def test_motif_calls_candidate_mode_keeps_related_candidate_annotation_only_when_methylation_conflicts(
    tmp_path: Path,
    monkeypatch,
) -> None:
    candidates = tmp_path / "candidates.tsv"
    search = tmp_path / "search.tsv"
    enzymes = tmp_path / "enzymes.tsv"
    proteins = tmp_path / "mtase_candidates.faa"
    call_tsv = tmp_path / "cand1.tsv"
    consensus = tmp_path / "consensus.txt"
    pwm = tmp_path / "pwm.meme"

    candidates.write_text(
        "candidate_id\tcontig\tstart\tend\tstrand\tdomains\ttype_hint\tmethylation_hint\tneighborhood_features\tconfidence\trationale\n"
        "cand1\tctg1\t1\t100\t+\tpfam:PF01555(N6_N4_Mtase):1e-80\ttype_II_or_orphan_like\tm6A/m4C\twindow_bp=10000\t1.0\tpfam_hit\n"
        "cand2\tctg1\t200\t300\t+\tpfam:PF00145(DNA_methylase):1e-80\ttype_II_or_orphan_like\tm5C\twindow_bp=10000\t1.0\tpfam_hit\n"
    )
    search.write_text(
        "query\ttarget\tevalue\tbits\tpident\tqcov\ttcov\n"
        "cand1\tM.SenDORF2P\t0\t994\t100\t100\t84.2756\n"
        "cand2\tM.EcoPE144Dcm3P\t0\t987\t100\t100\t100\n"
    )
    _enzymes_tsv(enzymes)
    proteins.write_text(">cand1\nMPEPTIDE\n>cand2\nMPEPTIDE\n")

    def fake_run(argv, capture_output, text):
        assert argv[0] == "/usr/bin/blastp"
        return subprocess.CompletedProcess(
            argv,
            0,
            stdout="cand1\tcand2\t0.0\t640\t68.707\t93\t477\t441\n",
            stderr="",
        )

    monkeypatch.setattr(shutil, "which", lambda name: "/usr/bin/blastp" if name == "blastp" else None)
    monkeypatch.setattr(subprocess, "run", fake_run)

    infer_motifs(
        candidates_tsv=candidates,
        search_tsv=search,
        enzymes_tsv=enzymes,
        out_calls=call_tsv,
        candidate_id="cand1",
        consensus_out=consensus,
        pwm_out=pwm,
        candidate_proteins=proteins,
        max_evalue=1e-5,
        min_pident=30.0,
        min_qcov=50.0,
        min_tcov=50.0,
    )

    lines = call_tsv.read_text().splitlines()
    header = lines[0].split("\t")
    row = dict(zip(header, lines[1].split("\t")))
    assert row["motif_iupac"] == ""
    assert row["method"] == "rebase_hit_unmapped"
    assert row["related_candidate_id"] == "cand2"
    assert row["related_motif_iupac"] == "CCWGG"
    assert consensus.read_text() == "\n"


def test_motif_calls_candidate_mode_records_hint_for_weak_rebase_neighbor(
    tmp_path: Path,
    monkeypatch,
) -> None:
    candidates = tmp_path / "candidates.tsv"
    search = tmp_path / "search.tsv"
    enzymes = tmp_path / "enzymes.tsv"
    protein_map = tmp_path / "rebase_protein_map.tsv"
    rebase_proteins = tmp_path / "rebase_proteins.faa"
    rebase_motif_proteins = tmp_path / "rebase_motif_proteins.faa"
    call_tsv = tmp_path / "cand1.tsv"
    assignment_tsv = tmp_path / "assignments.tsv"
    consensus = tmp_path / "consensus.txt"
    pwm = tmp_path / "pwm.meme"

    _candidate_tsv(candidates)
    search.write_text(
        "query\ttarget\tevalue\tbits\tpident\tqcov\ttcov\n"
        "cand1\tM.SenWT5ORFDP\t3.64e-173\t478\t100\t100\t100\n"
    )
    _enzymes_tsv(enzymes)
    protein_map.write_text(
        "protein_id\tenzyme_id\tmatched_name\tmotif_iupac\tmethylation\tmapping_method\n"
        "M.NciI\tNciI\tNciI\tCCSGG\tm4C\talias_strip_prefix\n"
        "M.HinfI\tHinfI\tHinfI\tGANTC\tm6A\talias_strip_prefix\n"
    )
    rebase_proteins.write_text(">M.SenWT5ORFDP\nMPEPTIDE\n")
    rebase_motif_proteins.write_text(">M.NciI\nMPEPTIDE\n>M.HinfI\nMPEPTIDQ\n")

    def fake_run(argv, capture_output, text):
        if argv[0] == "/usr/bin/blastp" and "-subject" in argv:
            query_path = Path(argv[argv.index("-query") + 1])
            query_id = query_path.read_text().splitlines()[0][1:]
            return subprocess.CompletedProcess(
                argv,
                0,
                stdout=(
                    f"{query_id}\tM.NciI\t1.59e-18\t79.3\t25.738\t92\t462\t213\n"
                    f"{query_id}\tM.HinfI\t3.22e-17\t75.1\t24.231\t92\t424\t307\n"
                ),
                stderr="",
            )
        return subprocess.CompletedProcess(argv, 0, stdout="", stderr="")

    monkeypatch.setattr(shutil, "which", lambda name: "/usr/bin/blastp" if name == "blastp" else None)
    monkeypatch.setattr(subprocess, "run", fake_run)

    infer_motifs(
        candidates_tsv=candidates,
        search_tsv=search,
        enzymes_tsv=enzymes,
        out_calls=call_tsv,
        assignment_out=assignment_tsv,
        candidate_id="cand1",
        consensus_out=consensus,
        pwm_out=pwm,
        protein_map_tsv=protein_map,
        rebase_proteins=rebase_proteins,
        rebase_motif_proteins=rebase_motif_proteins,
        max_evalue=1e-5,
        min_pident=30.0,
        min_qcov=50.0,
        min_tcov=50.0,
    )

    lines = call_tsv.read_text().splitlines()
    header = lines[0].split("\t")
    row = dict(zip(header, lines[1].split("\t")))
    assert row["motif_iupac"] == ""
    assert row["assignment_state"] == "ambiguous"
    assert row["method"] == "rebase_hit_unmapped"
    assert row["hint_motif_iupac"] == "CCSGG"
    assert row["hint_methylation"] == "m4C"
    assert row["hint_confidence"] == "low"
    assert row["hint_method"] == "rebase_family_hint"
    assert row["hint_hit_id"] == "M.NciI"
    assert consensus.read_text() == "\n"

    assignment_lines = assignment_tsv.read_text().splitlines()
    assignment_header = assignment_lines[0].split("\t")
    assignment_row = dict(zip(assignment_header, assignment_lines[1].split("\t")))
    assert assignment_row["assignment_state"] == "ambiguous"
    assert assignment_row["assignment_role"] == "hint"
    assert assignment_row["motif_iupac"] == "CCSGG"
    assert assignment_row["motif_canonical_iupac"] == "CCSGG"
    assert assignment_row["mod_position"] == ""
    assert assignment_row["assignment_method"] == "rebase_family_hint"


def test_scan_and_qc_candidate_mode_no_motif_writes_placeholder_outputs(
    tmp_path: Path,
    monkeypatch,
) -> None:
    genome = tmp_path / "genome.fna"
    candidates = tmp_path / "candidates.tsv"
    call_tsv = tmp_path / "cand1.tsv"
    pwm = tmp_path / "pwm.meme"
    fimo_tsv = tmp_path / "fimo" / "fimo.tsv"
    qc_json = tmp_path / "qc" / "qc.json"
    summary_tsv = tmp_path / "summary" / "cand1.tsv"

    genome.write_text(">ctg1\nACGTACGTACGTACGT\n")
    _candidate_tsv(candidates)
    call_tsv.write_text(
        "candidate_id\thit_id\thit_evalue\thit_bits\thit_pident\thit_qcov\thit_tcov\tmotif_iupac\tmethylation\tconfidence\tmethod\trelated_candidate_id\trelated_motif_iupac\trelated_methylation\trelated_confidence\trelated_method\trelated_pident\trelated_qcov\trelated_tcov\n"
        "cand1\t\t\t\t\t\t\t\t\t\tno_motif\tcand2\tCCWGG\tm5C\tmedium\tcandidate_homology_family\t68.707\t93\t92.4539\n"
    )
    pwm.write_text("MEME version 4\n")

    monkeypatch.setattr(
        shutil,
        "which",
        lambda name: "/usr/bin/fimo" if name == "fimo" else None,
    )

    _run_scan_and_qc(
        genome=genome,
        candidates=candidates,
        call_tsv=call_tsv,
        pwm=pwm,
        fimo_tsv=fimo_tsv,
        qc_json=qc_json,
        summary_tsv=summary_tsv,
    )

    assert fimo_tsv.read_text().startswith("motif_id\tmotif_alt_id\tsequence_name")
    qc = json.loads(qc_json.read_text())
    assert qc["warnings"] == ["no_motif"]
    lines = summary_tsv.read_text().splitlines()
    header = lines[0].split("\t")
    row = dict(zip(header, lines[1].split("\t")))
    assert row["candidate_methylation_hint"] == "m6A/m4C"
    assert row["candidate_confidence"] == "0.9"
    assert row["predicted_motif"] == ""
    assert row["predicted_motif_canonical"] == ""
    assert row["mod_position"] == ""
    assert row["motif_class"] == ""
    assert row["related_motif"] == "CCWGG"
    assert row["related_candidate_id"] == "cand2"
    assert row["related_method"] == "candidate_homology_family"
    assert row["assignment_state"] == "ambiguous"
    assert row["warnings"] == "no_motif"
    assert row["evidence_method"] == "no_motif"


def test_scan_and_qc_candidate_mode_uses_exact_iupac_fallback_when_fimo_returns_no_hits(
    tmp_path: Path,
    monkeypatch,
) -> None:
    genome = tmp_path / "genome.fna"
    candidates = tmp_path / "candidates.tsv"
    call_tsv = tmp_path / "cand1.tsv"
    pwm = tmp_path / "pwm.meme"
    fimo_tsv = tmp_path / "fimo" / "fimo.tsv"
    qc_json = tmp_path / "qc" / "qc.json"
    summary_tsv = tmp_path / "summary" / "cand1.tsv"

    genome.write_text(">ctg1\n" + ("A" * 2000) + "ACCAGG" + ("A" * 2000) + "CCTGG" + ("A" * 2000) + "\n")
    candidates.write_text(
        "candidate_id\tcontig\tstart\tend\tstrand\tdomains\ttype_hint\tmethylation_hint\tneighborhood_features\tconfidence\trationale\tlocus_group_id\n"
        "cand1\tctg1\t1\t100\t+\tpfam:PF01555(N6_N4_Mtase):1e-40\ttype_II_or_orphan_like\tm6A/m4C\twindow_bp=10000\t0.9\tpfam_hit\tctg1:cand1\n"
    )
    call_tsv.write_text(
        "candidate_id\thit_id\thit_evalue\thit_bits\thit_pident\thit_qcov\thit_tcov\tmotif_iupac\tmethylation\tconfidence\tmethod\tdegraded_features\tmethylation_support_state\tmethylation_support_methylated_instances\tmethylation_support_unmethylated_instances\tmethylation_support_covered_instances\tmethylation_support_fraction\tconfidence_before_methylation\tmethylation_confidence_update\n"
        "cand1\tM.EcoDcm\t0\t987\t100\t100\t100\tCCWGG\tm5C\thigh\trebase_name_fallback\t\tsupported\t12\t3\t15\t0.800\tmedium\tupgraded\n"
    )
    pwm.write_text(
        "MEME version 4\n\n"
        "ALPHABET= ACGT\n\n"
        "strands: + -\n\n"
        "Background letter frequencies (from uniform background):\n"
        "A 0.25 C 0.25 G 0.25 T 0.25\n\n"
        "MOTIF cand1\n"
        "letter-probability matrix: alength= 4 w= 5 nsites= 20 E= 0\n"
        "0.000000 1.000000 0.000000 0.000000\n"
        "0.000000 1.000000 0.000000 0.000000\n"
        "0.500000 0.000000 0.000000 0.500000\n"
        "0.000000 0.000000 1.000000 0.000000\n"
        "0.000000 0.000000 1.000000 0.000000\n"
    )

    def fake_run(argv, capture_output, text):
        out_dir = Path(argv[argv.index("--oc") + 1])
        out_dir.mkdir(parents=True, exist_ok=True)
        (out_dir / "fimo.tsv").write_text("# FIMO produced no rows at this threshold\n")
        return subprocess.CompletedProcess(argv, 0, stdout="", stderr="")

    monkeypatch.setattr(
        shutil,
        "which",
        lambda name: "/usr/bin/fimo" if name == "fimo" else None,
    )
    monkeypatch.setattr(subprocess, "run", fake_run)

    _run_scan_and_qc(
        genome=genome,
        candidates=candidates,
        call_tsv=call_tsv,
        pwm=pwm,
        fimo_tsv=fimo_tsv,
        qc_json=qc_json,
        summary_tsv=summary_tsv,
    )

    fimo_rows = [line for line in fimo_tsv.read_text().splitlines() if line and not line.startswith("#")]
    assert len(fimo_rows) == 5

    qc = json.loads(qc_json.read_text())
    assert qc["motif_iupac"] == "CCWGG"
    assert qc["num_sites"] == 2
    assert qc["warnings"] == []

    lines = summary_tsv.read_text().splitlines()
    header = lines[0].split("\t")
    row = dict(zip(header, lines[1].split("\t")))
    assert row["predicted_motif"] == "CCWGG"
    assert row["predicted_motif_canonical"] == "CCWGG"
    assert row["predicted_motif_reverse_complement"] == "CCWGG"
    assert row["mod_position"] == ""
    assert row["motif_class"] == "palindromic"
    assert row["assignment_state"] == "linked"
    assert row["num_sites"] == "2"
    assert row["warnings"] == ""
    assert row["methylation_support_state"] == "supported"
    assert row["methylation_support_methylated_instances"] == "12"
    assert row["methylation_support_unmethylated_instances"] == "3"
    assert row["methylation_support_covered_instances"] == "15"
    assert row["confidence_before_methylation"] == "medium"
    assert row["methylation_confidence_update"] == "upgraded"
    assert row["locus_group_id"] == "ctg1:cand1"


def test_scan_and_qc_propagates_architecture_warning(
    tmp_path: Path,
    monkeypatch,
) -> None:
    genome = tmp_path / "genome.fna"
    candidates = tmp_path / "candidates.tsv"
    call_tsv = tmp_path / "cand1.tsv"
    pwm = tmp_path / "pwm.meme"
    fimo_tsv = tmp_path / "fimo" / "fimo.tsv"
    qc_json = tmp_path / "qc" / "qc.json"
    summary_tsv = tmp_path / "summary" / "cand1.tsv"

    genome.write_text(">ctg1\nAAAAGACCAAAA\n")
    candidates.write_text(
        "candidate_id\tcontig\tstart\tend\tstrand\tdomains\ttype_hint\tmethylation_hint\tneighborhood_features\tconfidence\trationale\n"
        "cand1\tctg1\t1\t100\t+\tpfam:PF00145(DNA_methylase):1e-80\ttype_II_rm_like\tm5C\twindow_bp=10000\t1.0\tpfam_hit\n"
    )
    call_tsv.write_text(
        "candidate_id\tmotif_iupac\tmethylation\tconfidence\tmethod\tmotif_architecture_agreement\tmotif_architecture_score\tconfidence_before_architecture\tarchitecture_confidence_update\n"
        "cand1\tGACC\tm6A\tmedium\trebase_homology\tinconsistent\t0.000\thigh\tdowngraded\n"
    )
    pwm.write_text("MEME version 4\n")

    def fake_run(argv, capture_output, text):
        out_dir = Path(argv[argv.index("--oc") + 1])
        out_dir.mkdir(parents=True, exist_ok=True)
        (out_dir / "fimo.tsv").write_text("# no fimo rows\n")
        return subprocess.CompletedProcess(argv, 0, stdout="", stderr="")

    monkeypatch.setattr(shutil, "which", lambda name: "/usr/bin/fimo" if name == "fimo" else None)
    monkeypatch.setattr(subprocess, "run", fake_run)

    _run_scan_and_qc(
        genome=genome,
        candidates=candidates,
        call_tsv=call_tsv,
        pwm=pwm,
        fimo_tsv=fimo_tsv,
        qc_json=qc_json,
        summary_tsv=summary_tsv,
    )

    lines = summary_tsv.read_text().splitlines()
    row = dict(zip(lines[0].split("\t"), lines[1].split("\t")))
    assert row["motif_architecture_agreement"] == "inconsistent"
    assert "type_ii_non_palindromic" in row["warnings"]
    assert "motif_architecture_inconsistent" in row["warnings"]


def test_scan_and_qc_candidate_mode_propagates_hint_fields_for_unresolved_candidate(
    tmp_path: Path,
    monkeypatch,
) -> None:
    genome = tmp_path / "genome.fna"
    candidates = tmp_path / "candidates.tsv"
    call_tsv = tmp_path / "cand1.tsv"
    pwm = tmp_path / "pwm.meme"
    fimo_tsv = tmp_path / "fimo" / "fimo.tsv"
    qc_json = tmp_path / "qc" / "qc.json"
    summary_tsv = tmp_path / "summary" / "cand1.tsv"

    genome.write_text(">ctg1\nACGTACGTACGTACGT\n")
    _candidate_tsv(candidates)
    call_tsv.write_text(
        "candidate_id\thit_id\thit_evalue\thit_bits\thit_pident\thit_qcov\thit_tcov\tmotif_iupac\tmethylation\tconfidence\tmethod\trelated_candidate_id\trelated_motif_iupac\trelated_methylation\trelated_confidence\trelated_method\trelated_pident\trelated_qcov\trelated_tcov\ttransfer_source_id\ttransfer_source_evalue\ttransfer_source_bits\ttransfer_source_pident\ttransfer_source_qcov\ttransfer_source_tcov\thint_motif_iupac\thint_methylation\thint_confidence\thint_method\thint_hit_id\thint_evalue\thint_bits\thint_pident\thint_qcov\thint_tcov\n"
        "cand1\tM.SenWT5ORFDP\t3.64e-173\t478\t100\t100\t100\t\t\t\trebase_hit_unmapped\t\t\t\t\t\t\t\t\t\t\t\t\t\t\tCCSGG\tm4C\tlow\trebase_family_hint\tM.NciI\t1.59e-18\t79.3\t25.738\t92\t46.2\n"
    )
    pwm.write_text("MEME version 4\n")

    monkeypatch.setattr(
        shutil,
        "which",
        lambda name: "/usr/bin/fimo" if name == "fimo" else None,
    )

    _run_scan_and_qc(
        genome=genome,
        candidates=candidates,
        call_tsv=call_tsv,
        pwm=pwm,
        fimo_tsv=fimo_tsv,
        qc_json=qc_json,
        summary_tsv=summary_tsv,
    )

    lines = summary_tsv.read_text().splitlines()
    header = lines[0].split("\t")
    row = dict(zip(header, lines[1].split("\t")))
    assert row["predicted_motif"] == ""
    assert row["candidate_confidence"] == "0.9"
    assert row["hint_motif"] == "CCSGG"
    assert row["hint_methylation"] == "m4C"
    assert row["hint_hit_id"] == "M.NciI"
    assert row["hint_confidence"] == "low"
    assert row["hint_method"] == "rebase_family_hint"
    assert row["assignment_state"] == "ambiguous"
    assert row["warnings"] == "no_motif;hint_only"
    assert row["evidence_method"] == "rebase_hit_unmapped"


def test_scan_and_qc_candidate_mode_marks_low_support_unresolved_candidate(
    tmp_path: Path,
    monkeypatch,
) -> None:
    genome = tmp_path / "genome.fna"
    candidates = tmp_path / "candidates.tsv"
    call_tsv = tmp_path / "cand1.tsv"
    pwm = tmp_path / "pwm.meme"
    fimo_tsv = tmp_path / "fimo" / "fimo.tsv"
    qc_json = tmp_path / "qc" / "qc.json"
    summary_tsv = tmp_path / "summary" / "cand1.tsv"

    genome.write_text(">ctg1\nACGTACGTACGTACGT\n")
    candidates.write_text(
        "candidate_id\tcontig\tstart\tend\tstrand\tdomains\ttype_hint\tmethylation_hint\tneighborhood_features\tconfidence\trationale\n"
        "cand1\tctg1\t1\t100\t+\tpfam:PF01555(N6_N4_Mtase):4.1e-08\ttype_II_or_orphan_like\tm6A/m4C\twindow_bp=10000\t0.05\tpfam_hit\n"
    )
    call_tsv.write_text(
        "candidate_id\thit_id\thit_evalue\thit_bits\thit_pident\thit_qcov\thit_tcov\tmotif_iupac\tmethylation\tconfidence\tmethod\n"
        "cand1\t\t\t\t\t\t\t\t\t\tno_motif\n"
    )
    pwm.write_text("MEME version 4\n")

    monkeypatch.setattr(
        shutil,
        "which",
        lambda name: "/usr/bin/fimo" if name == "fimo" else None,
    )

    _run_scan_and_qc(
        genome=genome,
        candidates=candidates,
        call_tsv=call_tsv,
        pwm=pwm,
        fimo_tsv=fimo_tsv,
        qc_json=qc_json,
        summary_tsv=summary_tsv,
    )

    qc = json.loads(qc_json.read_text())
    assert qc["warnings"] == ["no_motif", "low_candidate_support"]

    lines = summary_tsv.read_text().splitlines()
    header = lines[0].split("\t")
    row = dict(zip(header, lines[1].split("\t")))
    assert row["candidate_confidence"] == "0.05"
    assert row["assignment_state"] == "unresolved"
    assert row["warnings"] == "no_motif;low_candidate_support"
    assert row["evidence_method"] == "no_motif"


def test_rebase_search_requires_blastp_for_blast_mode(tmp_path: Path, monkeypatch) -> None:
    query = tmp_path / "query.faa"
    out_tsv = tmp_path / "rebase.tsv"
    blast_prefix = tmp_path / "blast" / "rebase_proteins"

    query.write_text(">cand1\nMPEPTIDE\n")
    blast_prefix.parent.mkdir(parents=True)
    for ext in (".pin", ".psq", ".phr"):
        Path(str(blast_prefix) + ext).write_text("")

    monkeypatch.setattr(shutil, "which", lambda name: None if name == "blastp" else None)

    with pytest.raises(MtaseMotifError, match="blastp not found"):
        run_blast(
            query_faa=query,
            blast_db=blast_prefix,
            out_tsv=out_tsv,
            header="query\ttarget\tevalue\tbits\tpident\tqcov\ttcov\n",
            threads=1,
            max_target_seqs=10,
        )


def test_rebase_search_requires_mmseqs_for_mmseqs_mode(tmp_path: Path, monkeypatch) -> None:
    query = tmp_path / "query.faa"
    out_tsv = tmp_path / "rebase.tsv"

    query.write_text(">cand1\nMPEPTIDE\n")
    monkeypatch.setattr(shutil, "which", lambda name: None if name == "mmseqs" else None)

    with pytest.raises(MtaseMotifError, match="mmseqs not found"):
        run_mmseqs(
            query_faa=query,
            target_db=tmp_path / "mmseqs" / "rebase_proteins",
            out_tsv=out_tsv,
            header="query\ttarget\tevalue\tbits\tpident\tqcov\ttcov\n",
            threads=1,
        )


def test_scan_and_qc_rejects_malformed_candidates_tsv(
    tmp_path: Path,
    monkeypatch,
) -> None:
    genome = tmp_path / "genome.fna"
    candidates = tmp_path / "candidates.tsv"
    call_tsv = tmp_path / "cand1.tsv"
    pwm = tmp_path / "pwm.meme"
    fimo_tsv = tmp_path / "fimo" / "fimo.tsv"
    qc_json = tmp_path / "qc" / "qc.json"
    summary_tsv = tmp_path / "summary" / "cand1.tsv"

    genome.write_text(">ctg1\nACGTACGTACGTACGT\n")
    candidates.write_text("contig\tstart\tend\nctg1\t1\t100\n")
    call_tsv.write_text("candidate_id\tmotif_iupac\n")
    pwm.write_text("MEME version 4\n")

    monkeypatch.setattr(shutil, "which", lambda name: "/usr/bin/fimo" if name == "fimo" else None)

    with pytest.raises(MtaseMotifError, match="Malformed candidates TSV"):
        scan_and_summarize(
            genome_fa=genome,
            candidates_tsv=candidates,
            candidate_id="cand1",
            call_tsv=call_tsv,
            pwm_path=pwm,
            out_fimo=fimo_tsv,
            out_qc=qc_json,
            out_summary=summary_tsv,
            fimo_thresh=1e-4,
            bg_order=0,
        )


def test_scan_and_qc_requires_candidate_mode_artifacts(
    tmp_path: Path,
    monkeypatch,
) -> None:
    genome = tmp_path / "genome.fna"
    candidates = tmp_path / "candidates.tsv"
    summary_tsv = tmp_path / "summary" / "cand1.tsv"

    genome.write_text(">ctg1\nACGTACGTACGTACGT\n")
    _candidate_tsv(candidates)
    monkeypatch.setattr(shutil, "which", lambda name: "/usr/bin/fimo" if name == "fimo" else None)

    with pytest.raises(MtaseMotifError, match="candidate_id mode requires"):
        scan_and_summarize(
            genome_fa=genome,
            candidates_tsv=candidates,
            candidate_id="cand1",
            call_tsv=None,
            pwm_path=None,
            out_fimo=None,
            out_qc=None,
            out_summary=summary_tsv,
            fimo_thresh=1e-4,
            bg_order=0,
        )
