from __future__ import annotations

import subprocess
from pathlib import Path

from mtase_motif import motif_inference


def _write_minimal_motif_inputs(tmp_path: Path, search_rows: str) -> tuple[Path, ...]:
    candidates = tmp_path / "candidates.tsv"
    search = tmp_path / "search.tsv"
    enzymes = tmp_path / "enzymes.tsv"
    calls = tmp_path / "calls.tsv"
    consensus = tmp_path / "consensus.txt"
    pwm = tmp_path / "pwm.meme"
    candidates.write_text(
        "candidate_id\ttype_hint\tmethylation_hint\tneighborhood_features\n"
        "cand1\ttype_II_or_orphan_like\tm6A\twindow_bp=10000\n"
    )
    search.write_text(
        "query\ttarget\tevalue\tbits\tpident\tqcov\ttcov\n" + search_rows
    )
    enzymes.write_text(
        "enzyme_id\trecognition_seq_iupac\tmethylation\n"
        "EcoRI\tGAATTC\tm6A\n"
    )
    return candidates, search, enzymes, calls, consensus, pwm


def test_candidate_mode_only_builds_requested_candidate_when_related_transfer_is_unavailable(
    tmp_path: Path,
    monkeypatch,
) -> None:
    candidates = tmp_path / "candidates.tsv"
    search = tmp_path / "search.tsv"
    enzymes = tmp_path / "enzymes.tsv"
    calls = tmp_path / "calls.tsv"
    consensus = tmp_path / "consensus.txt"
    pwm = tmp_path / "pwm.meme"

    candidates.write_text(
        "candidate_id\tcontig\tstart\tend\tstrand\tdomains\ttype_hint\tmethylation_hint\tneighborhood_features\tconfidence\trationale\n"
        "cand1\tctg1\t1\t100\t+\tpfam\torphan_like\tm6A\twindow_bp=10000\t1.0\ttest\n"
        "cand2\tctg1\t200\t300\t+\tpfam\torphan_like\tm6A\twindow_bp=10000\t1.0\ttest\n"
    )
    search.write_text("query\ttarget\tevalue\tbits\tpident\tqcov\ttcov\n")
    enzymes.write_text("enzyme_id\trecognition_seq_iupac\tmethylation\n")

    seen: list[str] = []

    def fake_build_candidate_call(candidate_id: str, **_kwargs):
        seen.append(candidate_id)
        return {
            "candidate_id": candidate_id,
            "motif_iupac": "",
            "methylation": "",
            "confidence": "",
            "method": "no_motif",
            "degraded_features": "",
        }

    monkeypatch.setattr(motif_inference, "build_candidate_call", fake_build_candidate_call)
    monkeypatch.setattr(motif_inference, "annotate_related_candidate_calls", lambda *args, **kwargs: None)
    monkeypatch.setattr(motif_inference, "promote_related_candidate_calls", lambda *args, **kwargs: None)

    motif_inference.infer_motifs(
        candidates_tsv=candidates,
        search_tsv=search,
        enzymes_tsv=enzymes,
        out_calls=calls,
        candidate_id="cand1",
        consensus_out=consensus,
        pwm_out=pwm,
    )

    assert seen == ["cand1"]


def test_related_candidate_transfer_batches_blast_queries(tmp_path: Path, monkeypatch) -> None:
    results_by_id = {
        "cand1": {
            "candidate_id": "cand1",
            "motif_iupac": "",
            "methylation": "",
            "degraded_features": "",
        },
        "cand2": {
            "candidate_id": "cand2",
            "motif_iupac": "",
            "methylation": "",
            "degraded_features": "",
        },
        "cand3": {
            "candidate_id": "cand3",
            "motif_iupac": "CCWGG",
            "methylation": "m5C",
            "confidence": "high",
            "method": "rebase_homology",
            "degraded_features": "",
        },
    }
    candidate_sequences = {
        "cand1": "MPEPTIDE",
        "cand2": "MPEPTIDQ",
        "cand3": "MPEPTIDE",
    }
    calls: list[list[str]] = []

    def fake_run(argv, capture_output, text):
        calls.append(argv)
        return subprocess.CompletedProcess(
            argv,
            0,
            stdout=(
                "cand1\tcand3\t0.0\t600\t70\t90\t100\t100\n"
                "cand2\tcand3\t0.0\t610\t72\t91\t100\t100\n"
            ),
            stderr="",
        )

    monkeypatch.setattr(subprocess, "run", fake_run)

    motif_inference.annotate_related_candidate_calls(
        results_by_id,
        candidate_sequences,
        blastp_exe="/usr/bin/blastp",
    )

    assert len(calls) == 1
    assert results_by_id["cand1"]["related_candidate_id"] == "cand3"
    assert results_by_id["cand2"]["related_candidate_id"] == "cand3"


def test_candidate_mode_records_degraded_feature_when_related_transfer_is_skipped(
    tmp_path: Path,
    monkeypatch,
) -> None:
    candidates = tmp_path / "candidates.tsv"
    search = tmp_path / "search.tsv"
    enzymes = tmp_path / "enzymes.tsv"
    proteins = tmp_path / "proteins.faa"
    calls = tmp_path / "calls.tsv"
    consensus = tmp_path / "consensus.txt"
    pwm = tmp_path / "pwm.meme"

    candidates.write_text(
        "candidate_id\tcontig\tstart\tend\tstrand\tdomains\ttype_hint\tmethylation_hint\tneighborhood_features\tconfidence\trationale\n"
        "cand1\tctg1\t1\t100\t+\tpfam\torphan_like\tm5C\twindow_bp=10000\t1.0\ttest\n"
        "cand2\tctg1\t200\t300\t+\tpfam\torphan_like\tm5C\twindow_bp=10000\t1.0\ttest\n"
    )
    search.write_text("query\ttarget\tevalue\tbits\tpident\tqcov\ttcov\n")
    enzymes.write_text("enzyme_id\trecognition_seq_iupac\tmethylation\n")
    proteins.write_text(">cand1\nMPEPTIDE\n>cand2\nMPEPTIDQ\n")

    monkeypatch.setattr(motif_inference.shutil, "which", lambda name: None)

    motif_inference.infer_motifs(
        candidates_tsv=candidates,
        search_tsv=search,
        enzymes_tsv=enzymes,
        out_calls=calls,
        candidate_id="cand1",
        consensus_out=consensus,
        pwm_out=pwm,
        candidate_proteins=proteins,
    )

    lines = calls.read_text().splitlines()
    header = lines[0].split("\t")
    row = dict(zip(header, lines[1].split("\t")))
    assert "candidate_homology_transfer_skipped_blastp_missing" in row["degraded_features"]


def test_inference_uses_best_labeled_hit_when_higher_ranked_hit_is_unmapped(
    tmp_path: Path,
) -> None:
    candidates, search, enzymes, calls, consensus, pwm = _write_minimal_motif_inputs(
        tmp_path,
        "cand1\tM.Unlabeled\t1e-90\t500\t95\t100\t100\n"
        "cand1\tEcoRI\t1e-70\t400\t90\t100\t100\n",
    )

    motif_inference.infer_motifs(
        candidates_tsv=candidates,
        search_tsv=search,
        enzymes_tsv=enzymes,
        out_calls=calls,
        candidate_id="cand1",
        consensus_out=consensus,
        pwm_out=pwm,
    )

    header, values = calls.read_text().splitlines()[:2]
    row = dict(zip(header.split("\t"), values.split("\t")))
    assert row["hit_id"] == "EcoRI"
    assert row["motif_iupac"] == "GAATTC"
    assert row["method"] == "rebase_homology"
    assert "higher_ranked_rebase_hit_unmapped" in row["degraded_features"].split(";")
    assert consensus.read_text() == "GAATTC\n"


def test_inference_does_not_emit_uninformative_catalogue_motif(tmp_path: Path) -> None:
    candidates, search, enzymes, calls, consensus, pwm = _write_minimal_motif_inputs(
        tmp_path,
        "cand1\tEcoRI\t1e-70\t400\t90\t100\t100\n",
    )
    enzymes.write_text(
        "enzyme_id\trecognition_seq_iupac\tmethylation\n"
        "EcoRI\tNNNN\tm6A\n"
    )

    motif_inference.infer_motifs(
        candidates_tsv=candidates,
        search_tsv=search,
        enzymes_tsv=enzymes,
        out_calls=calls,
        candidate_id="cand1",
        consensus_out=consensus,
        pwm_out=pwm,
    )

    header, values = calls.read_text().splitlines()[:2]
    row = dict(zip(header.split("\t"), values.split("\t")))
    assert row["motif_iupac"] == ""
    assert row["assignment_state"] == "unresolved"
    assert consensus.read_text() == "\n"
