from __future__ import annotations

import shutil
import subprocess
from pathlib import Path

import pytest

from mtase_motif.rebase_search import (
    _normalize_mmseqs_search_row,
    pick_db,
    run_blast,
    run_mmseqs,
    search_rebase,
)
from mtase_motif.util import MtaseMotifError


def _write_mmseqs_db(prefix: Path) -> None:
    Path(str(prefix) + ".dbtype").parent.mkdir(parents=True, exist_ok=True)
    Path(str(prefix) + ".dbtype").write_text("")


def _write_blast_db(prefix: Path) -> None:
    prefix.parent.mkdir(parents=True, exist_ok=True)
    Path(str(prefix) + ".pin").write_text("")


def test_pick_db_explicit_blastp_overrides_auto_preference(tmp_path: Path, monkeypatch) -> None:
    mmseqs_db = tmp_path / "mmseqs" / "rebase_proteins"
    blast_db = tmp_path / "blast" / "rebase_proteins"
    _write_mmseqs_db(mmseqs_db)
    _write_blast_db(blast_db)
    monkeypatch.setattr(shutil, "which", lambda name: f"/usr/bin/{name}")

    automatic = pick_db(mmseqs_db=mmseqs_db, blast_db=blast_db)
    explicit_mmseqs = pick_db(mmseqs_db=mmseqs_db, blast_db=blast_db, backend="mmseqs")
    explicit = pick_db(mmseqs_db=mmseqs_db, blast_db=blast_db, backend="blastp")

    assert automatic.kind == "mmseqs"
    assert explicit_mmseqs.kind == "mmseqs"
    assert explicit.kind == "blast"
    assert explicit.db_prefix == blast_db


@pytest.mark.parametrize(
    ("backend", "expected"),
    [
        ("mmseqs", "mmseqs executable not found in PATH"),
        ("blastp", "blastp executable not found in PATH"),
    ],
)
def test_pick_db_reports_requested_backend_is_unavailable(
    tmp_path: Path,
    monkeypatch,
    backend: str,
    expected: str,
) -> None:
    monkeypatch.setattr(shutil, "which", lambda _name: None)

    with pytest.raises(MtaseMotifError, match=expected):
        pick_db(
            mmseqs_db=tmp_path / "missing_mmseqs",
            blast_db=tmp_path / "missing_blast",
            backend=backend,
        )


def test_search_rebase_rejects_unknown_backend_even_for_empty_query(tmp_path: Path) -> None:
    with pytest.raises(MtaseMotifError, match="Choose one of: auto, mmseqs, blastp"):
        search_rebase(
            query_faa=tmp_path / "missing.faa",
            out_tsv=tmp_path / "out.tsv",
            mmseqs_db=tmp_path / "mmseqs",
            blast_db=tmp_path / "blast",
            backend="diamond",
        )


def test_search_rebase_explicit_blastp_uses_matched_limits(tmp_path: Path, monkeypatch) -> None:
    query = tmp_path / "query.faa"
    query.write_text(">query\nMPEPTIDE\n")
    mmseqs_db = tmp_path / "mmseqs" / "rebase_proteins"
    blast_db = tmp_path / "blast" / "rebase_proteins"
    _write_mmseqs_db(mmseqs_db)
    _write_blast_db(blast_db)
    monkeypatch.setattr(shutil, "which", lambda name: f"/usr/bin/{name}")

    captured: list[list[str]] = []

    def fake_run(argv, capture_output, text):
        captured.append(argv)
        return subprocess.CompletedProcess(argv, 0, stdout="", stderr="")

    monkeypatch.setattr(subprocess, "run", fake_run)

    search_rebase(
        query_faa=query,
        out_tsv=tmp_path / "out.tsv",
        mmseqs_db=mmseqs_db,
        blast_db=blast_db,
        backend="blastp",
        max_target_seqs=17,
        max_evalue=1e-25,
    )

    assert len(captured) == 1
    argv = captured[0]
    assert argv[0] == "/usr/bin/blastp"
    assert argv[argv.index("-max_target_seqs") + 1] == "17"
    assert argv[argv.index("-evalue") + 1] == "1e-25"


def test_run_mmseqs_uses_matched_evalue_and_target_limit(tmp_path: Path, monkeypatch) -> None:
    query = tmp_path / "query.faa"
    query.write_text(">query\nMPEPTIDE\n")
    out_tsv = tmp_path / "out.tsv"
    captured: list[list[str]] = []

    def fake_run(argv, capture_output=True, text=True):
        captured.append(argv)
        if argv[1] == "convertalis":
            Path(argv[5]).write_text("query\ttarget\t1e-20\t100\t150\t-5\t2\n")
        return subprocess.CompletedProcess(argv, 0, stdout="", stderr="")

    monkeypatch.setattr(shutil, "which", lambda name: "/usr/bin/mmseqs" if name == "mmseqs" else None)
    monkeypatch.setattr(subprocess, "run", fake_run)

    run_mmseqs(
        query_faa=query,
        target_db=tmp_path / "target_db",
        out_tsv=out_tsv,
        header="query\ttarget\tevalue\tbits\tpident\tqcov\ttcov\n",
        threads=3,
        max_target_seqs=23,
        max_evalue=2e-30,
    )

    search_argv = next(argv for argv in captured if argv[1] == "search")
    assert search_argv[search_argv.index("--max-seqs") + 1] == "23"
    assert search_argv[search_argv.index("-e") + 1] == "2e-30"
    assert search_argv[search_argv.index("--threads") + 1] == "3"
    assert out_tsv.read_text().splitlines()[1] == "query\ttarget\t1e-20\t100\t100\t0\t2"


@pytest.mark.parametrize(
    ("pident", "qcov", "tcov", "expected"),
    [
        ("0.8", "0.9", "0.9", "0.8\t90\t90"),
        ("1.0", "1.0", "1.0", "1\t100\t100"),
    ],
)
def test_mmseqs_normalization_keeps_identity_as_percent_but_scales_coverage(
    pident: str,
    qcov: str,
    tcov: str,
    expected: str,
) -> None:
    row = f"query\ttarget\t1e-20\t100\t{pident}\t{qcov}\t{tcov}"

    assert _normalize_mmseqs_search_row(row) == f"query\ttarget\t1e-20\t100\t{expected}"


def test_run_blast_clamps_percentage_columns(tmp_path: Path, monkeypatch) -> None:
    query = tmp_path / "query.faa"
    query.write_text(">query\nMPEPTIDE\n")
    out_tsv = tmp_path / "out.tsv"

    def fake_run(argv, capture_output, text):
        return subprocess.CompletedProcess(
            argv,
            0,
            stdout="query\ttarget\t1e-20\t100\t105\t120\t100\t110\n",
            stderr="",
        )

    monkeypatch.setattr(shutil, "which", lambda name: "/usr/bin/blastp" if name == "blastp" else None)
    monkeypatch.setattr(subprocess, "run", fake_run)

    run_blast(
        query_faa=query,
        blast_db=tmp_path / "target_db",
        out_tsv=out_tsv,
        header="query\ttarget\tevalue\tbits\tpident\tqcov\ttcov\n",
        threads=1,
        max_target_seqs=5,
    )

    assert out_tsv.read_text().splitlines()[1] == "query\ttarget\t1e-20\t100\t100\t100\t100"
