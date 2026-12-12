from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import pytest
from typer.testing import CliRunner

import mtase_motif.cli as cli_module
import mtase_motif.candidate_discovery as candidate_discovery_module
import mtase_motif.runner as runner_module
from mtase_motif.cli import (
    FetchTarget,
    collect_doctor_report,
    db_fetch,
    validate_pressed_hmm_db,
    validate_runtime_dependencies,
)
from mtase_motif.config import RunConfig
from mtase_motif.db.manifest import DbManifest, write_manifest
from mtase_motif.methylation_support import load_methylation_support
from mtase_motif.runner import build_run_plan, resolve_run_context
from mtase_motif.util import MtaseMotifError


def _seed_rebase_db(db_dir: Path) -> None:
    version_dir = db_dir / "rebase" / "20260317"
    version_dir.mkdir(parents=True)
    (version_dir / "rebase_enzymes.tsv").write_text(
        "enzyme_id\tnames\ttype\trecognition_seq_iupac\tmethylation\tevidence\n"
    )
    (version_dir / "rebase_proteins.faa").write_text(">M.Test\nMPEPTIDE\n")


def _seed_ready_runtime_db(db_dir: Path) -> None:
    layout = cli_module.DbLayout(db_dir=db_dir)
    layout.ensure_dirs()
    write_manifest(
        layout.manifest_path,
        DbManifest(providers={"pfam": {}, "rebase": {}}),
    )
    pfam_subset = layout.pfam_dir / "subset.hmm"
    pfam_subset.write_text("HMMER3/f\n//\n")
    for ext in (".h3f", ".h3i", ".h3m", ".h3p"):
        Path(str(pfam_subset) + ext).write_text("")

    version_dir = layout.rebase_dir / "20260317"
    version_dir.mkdir(parents=True)
    (version_dir / "rebase_enzymes.tsv").write_text(
        "enzyme_id\tnames\ttype\trecognition_seq_iupac\tmethylation\tevidence\n"
        "EcoRI\tEcoRI\tII\tGATC\tm6A\trebase\n"
    )
    (version_dir / "rebase_proteins.faa").write_text(">EcoRI\nMAAAAAAAAAA\n")
    blast_db = version_dir / "blast" / "rebase_proteins"
    blast_db.parent.mkdir(parents=True)
    for ext in (".pin", ".psq", ".phr"):
        Path(str(blast_db) + ext).write_text("")


def test_build_run_plan_uses_native_steps(tmp_path: Path) -> None:
    db_dir = tmp_path / "db"
    _seed_rebase_db(db_dir)
    (db_dir / "hmms" / "pfam").mkdir(parents=True)
    (db_dir / "hmms" / "pfam" / "subset.hmm").write_text("HMMER3/f\n")

    ctx = resolve_run_context(
        RunConfig(
            genome_fasta=tmp_path / "genome.fa",
            db_dir=db_dir,
            out_dir=tmp_path / "out",
        )
    )

    plan = build_run_plan(ctx)

    assert plan[0] == "Call genes with Prodigal (genetic code 11)"
    assert "Search whole proteome against the REBASE protein index" in plan
    assert "Search candidates against the REBASE protein index" in plan
    assert all("locus" not in step.lower() for step in plan)
    assert all("workflow engine" not in step.lower() for step in plan)


def test_build_run_plan_lists_locus_scan_when_enabled(tmp_path: Path) -> None:
    db_dir = tmp_path / "db"
    _seed_rebase_db(db_dir)
    (db_dir / "hmms" / "pfam").mkdir(parents=True)
    (db_dir / "hmms" / "pfam" / "subset.hmm").write_text("HMMER3/f\n")

    ctx = resolve_run_context(
        RunConfig(
            genome_fasta=tmp_path / "genome.fa",
            db_dir=db_dir,
            out_dir=tmp_path / "out",
            list_loci=True,
        )
    )

    plan = build_run_plan(ctx)

    assert "Scan assigned motifs across the genome with FIMO and write locus/QC outputs" in plan


def test_build_run_plan_lists_optional_known_motif_linking(tmp_path: Path) -> None:
    db_dir = tmp_path / "db"
    _seed_rebase_db(db_dir)
    (db_dir / "hmms" / "pfam").mkdir(parents=True)
    (db_dir / "hmms" / "pfam" / "subset.hmm").write_text("HMMER3/f\n")
    known = tmp_path / "known.tsv"
    known.write_text("motif_iupac\nGATC\n")

    ctx = resolve_run_context(
        RunConfig(
            genome_fasta=tmp_path / "genome.fa",
            db_dir=db_dir,
            out_dir=tmp_path / "out",
            known_motifs_tsv=known,
        )
    )
    plan = build_run_plan(ctx)

    assert "Search candidates against characterized REBASE MTases" in plan
    assert "Search Type III M proteins and neighboring Type III R partners" in plan
    assert "Reverse-link known motifs to ranked enzyme candidates" in plan
    assert plan.index("Reverse-link known motifs to ranked enzyme candidates") < plan.index(
        "Infer motifs from REBASE and optional methylation evidence"
    )


def test_validate_fasta_file_reports_records_and_rejects_unsafe_ids(tmp_path: Path) -> None:
    genome = tmp_path / "genome.fa"
    genome.write_text(">contig_1 description\nACGTNN\n>contig_2\nTGCA\n")

    stats = runner_module.validate_fasta_file(genome, label="Genome FASTA")

    assert stats.records == 2
    assert stats.residues == 10

    genome.write_text(">../outside\nACGT\n")
    with pytest.raises(MtaseMotifError, match="not path-safe"):
        runner_module.validate_fasta_file(genome, label="Genome FASTA")


def test_validate_fasta_file_rejects_sequence_before_header(tmp_path: Path) -> None:
    genome = tmp_path / "genome.fa"
    genome.write_text("ACGT\n")

    with pytest.raises(MtaseMotifError, match="before the first FASTA header"):
        runner_module.validate_fasta_file(genome, label="Genome FASTA")


def test_convert_hammerhead_support_command_writes_normalized_tsv(tmp_path: Path) -> None:
    motifs = tmp_path / "motifs.tsv"
    motifs.write_text(
        "motif_id\tcenter_base\tiupac\tanchor_1based\tcenter_offset_called_1based\t"
        "center_base_called\tx_high\tx_low\n"
        "C_1\tC\tCCCGACGG\t3\t3\tC\t644\t30\n"
    )
    out_tsv = tmp_path / "support" / "methylation_support.tsv"

    cli_module.convert_hammerhead_support(
        motifs_tsv=motifs,
        out_tsv=out_tsv,
        candidate_id="cand1",
        min_methylated=1,
        min_fraction=0.8,
        top_n=None,
        adenine_methylation="m6A",
        cytosine_methylation="m5C",
    )

    records = load_methylation_support(out_tsv)
    assert len(records) == 1
    assert records[0].candidate_id == "cand1"
    assert records[0].motif_iupac == "CCCGACGG"
    assert records[0].methylation == "m5C"


def test_validate_runtime_dependencies_skips_binary_checks_for_dry_run(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    cfg = RunConfig(
        genome_fasta=tmp_path / "genome.fa",
        db_dir=tmp_path / "db",
        out_dir=tmp_path / "out",
    )
    monkeypatch.setattr("mtase_motif.cli.which", lambda name: None)

    validate_runtime_dependencies(cfg, dry_run=True)


def test_validate_runtime_dependencies_requires_prodigal_for_real_run(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    cfg = RunConfig(
        genome_fasta=tmp_path / "genome.fa",
        db_dir=tmp_path / "db",
        out_dir=tmp_path / "out",
    )
    monkeypatch.setattr("mtase_motif.cli.which", lambda name: None)

    with pytest.raises(MtaseMotifError, match="prodigal not found"):
        validate_runtime_dependencies(cfg, dry_run=False)


def test_validate_runtime_dependencies_does_not_require_fimo_by_default(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    cfg = RunConfig(
        genome_fasta=tmp_path / "genome.fa",
        db_dir=tmp_path / "db",
        out_dir=tmp_path / "out",
    )

    def fake_which(name: str):
        if name == "fimo":
            return None
        return f"/usr/bin/{name}"

    monkeypatch.setattr("mtase_motif.cli.which", fake_which)

    validate_runtime_dependencies(cfg, dry_run=False)


def test_validate_runtime_dependencies_requires_fimo_for_locus_listing(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    cfg = RunConfig(
        genome_fasta=tmp_path / "genome.fa",
        db_dir=tmp_path / "db",
        out_dir=tmp_path / "out",
        list_loci=True,
    )

    def fake_which(name: str):
        if name == "fimo":
            return None
        return f"/usr/bin/{name}"

    monkeypatch.setattr("mtase_motif.cli.which", fake_which)

    with pytest.raises(MtaseMotifError, match="--list-loci"):
        validate_runtime_dependencies(cfg, dry_run=False)


def test_validate_pressed_hmm_db_requires_hmmpress_outputs(tmp_path: Path) -> None:
    hmm = tmp_path / "subset.hmm"
    hmm.write_text("HMMER3/f\n")

    with pytest.raises(MtaseMotifError, match="missing hmmpress index files"):
        validate_pressed_hmm_db(hmm, label="Pfam subset HMM")


def test_validate_pressed_hmm_db_accepts_pressed_hmm(tmp_path: Path) -> None:
    hmm = tmp_path / "subset.hmm"
    hmm.write_text("HMMER3/f\n")
    for ext in (".h3f", ".h3i", ".h3m", ".h3p"):
        (tmp_path / f"subset.hmm{ext}").write_text("")

    validate_pressed_hmm_db(hmm, label="Pfam subset HMM")


def test_run_config_resolves_motif_sensitivity_and_overrides(tmp_path: Path) -> None:
    cfg = RunConfig(
        genome_fasta=tmp_path / "genome.fa",
        db_dir=tmp_path / "db",
        out_dir=tmp_path / "out",
        motif_sensitivity="sensitive",
        motif_min_qcov=45.0,
        rebase_family_min_support=2,
    ).normalized()

    thresholds = cfg.motif_thresholds()

    assert cfg.motif_sensitivity == "sensitive"
    assert thresholds.max_evalue == 1e-3
    assert thresholds.min_pident == 25.0
    assert thresholds.min_qcov == 45.0
    assert thresholds.related_min_pident == 50.0
    assert thresholds.family_transfer_min_support == 2


def test_run_config_normalizes_rebase_search_backend(tmp_path: Path) -> None:
    cfg = RunConfig(
        genome_fasta=tmp_path / "genome.fa",
        db_dir=tmp_path / "db",
        out_dir=tmp_path / "out",
        rebase_search_backend=" BLASTP ",
    ).normalized()

    assert cfg.rebase_search_backend == "blastp"


def test_run_config_rejects_unknown_rebase_search_backend(tmp_path: Path) -> None:
    cfg = RunConfig(
        genome_fasta=tmp_path / "genome.fa",
        db_dir=tmp_path / "db",
        out_dir=tmp_path / "out",
        rebase_search_backend="diamond",
    )

    with pytest.raises(MtaseMotifError, match="Choose one of: auto, mmseqs, blastp"):
        cfg.normalized()


def test_run_config_normalizes_methylation_support_path(tmp_path: Path) -> None:
    support = tmp_path / "support.tsv"
    cfg = RunConfig(
        genome_fasta=tmp_path / "genome.fa",
        db_dir=tmp_path / "db",
        out_dir=tmp_path / "out",
        methylation_support_tsv=support,
    ).normalized()

    assert cfg.methylation_support_tsv == support.resolve()


def test_cleanup_work_dir_respects_keep_work(tmp_path: Path) -> None:
    db_dir = tmp_path / "db"
    _seed_rebase_db(db_dir)

    removable_ctx = resolve_run_context(
        RunConfig(
            genome_fasta=tmp_path / "genome.fa",
            db_dir=db_dir,
            out_dir=tmp_path / "remove",
        ).normalized()
    )
    removable_ctx.work_dir.mkdir(parents=True)
    (removable_ctx.work_dir / "intermediate.txt").write_text("temporary\n")
    assert runner_module.cleanup_work_dir(removable_ctx)
    assert not removable_ctx.work_dir.exists()

    retained_ctx = resolve_run_context(
        RunConfig(
            genome_fasta=tmp_path / "genome.fa",
            db_dir=db_dir,
            out_dir=tmp_path / "retain",
            keep_work=True,
        ).normalized()
    )
    retained_ctx.work_dir.mkdir(parents=True)
    assert not runner_module.cleanup_work_dir(retained_ctx)
    assert retained_ctx.work_dir.is_dir()


def test_manifest_tool_record_keeps_version_but_not_executable_path(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.setattr(
        runner_module,
        "which",
        lambda _name: "/Users/example/miniconda/bin/hmmscan",
    )
    monkeypatch.setattr(
        runner_module.subprocess,
        "run",
        lambda *_args, **_kwargs: subprocess.CompletedProcess(
            [],
            0,
            stdout=(
                "# hmmscan :: search sequence(s) against a profile database\n"
                "# HMMER 3.4 (Aug 2023); http://hmmer.org/\n"
            ),
            stderr="",
        ),
    )

    record = runner_module._tool_record("hmmscan")

    assert record == {
        "available": True,
        "version": "# HMMER 3.4 (Aug 2023); http://hmmer.org/",
    }
    assert "/Users/" not in str(record)


def test_validate_runtime_dependencies_requires_support_for_methylation_rescue(tmp_path: Path) -> None:
    cfg = RunConfig(
        genome_fasta=tmp_path / "genome.fa",
        db_dir=tmp_path / "db",
        out_dir=tmp_path / "out",
        methylation_rescue_unresolved=True,
    )

    with pytest.raises(MtaseMotifError, match="methylation-rescue"):
        validate_runtime_dependencies(cfg, dry_run=True)


def test_run_config_rejects_unknown_motif_sensitivity(tmp_path: Path) -> None:
    cfg = RunConfig(
        genome_fasta=tmp_path / "genome.fa",
        db_dir=tmp_path / "db",
        out_dir=tmp_path / "out",
        motif_sensitivity="loose",
    )

    with pytest.raises(MtaseMotifError, match="Unknown motif sensitivity"):
        cfg.normalized()


def test_run_help_documents_known_motif_input_contract() -> None:
    result = CliRunner().invoke(cli_module.app, ["run", "--help"])

    assert result.exit_code == 0, result.output
    assert "tab-delimited" in result.output
    assert "motif-first table" in result.output
    assert "with one motif per" in result.output
    assert "observed_motif_iupac" in result.output
    assert "motif_id" in result.output


@pytest.mark.parametrize("policy", ["evidence-weighted", "motif-aware", None])
def test_run_cli_parses_rebase_search_backend(tmp_path: Path, monkeypatch, policy) -> None:
    genome = tmp_path / "genome.fa"
    genome.write_text(">contig\nACGT\n")
    db_dir = tmp_path / "db"
    db_dir.mkdir()
    write_manifest(db_dir / "manifest.json", DbManifest())
    _seed_rebase_db(db_dir)
    pfam_subset = db_dir / "hmms" / "pfam" / "subset.hmm"
    pfam_subset.parent.mkdir(parents=True)
    pfam_subset.write_text("HMMER3/f\n")
    captured: dict[str, RunConfig] = {}
    original_resolve_run_context = cli_module.resolve_run_context

    def capture_config(cfg: RunConfig):
        captured["cfg"] = cfg
        return original_resolve_run_context(cfg)

    monkeypatch.setattr(cli_module, "resolve_run_context", capture_config)

    result = CliRunner().invoke(
        cli_module.app,
        [
            "run",
            "--genome",
            str(genome),
            "--db-dir",
            str(db_dir),
            "--out",
            str(tmp_path / "out"),
            "--rebase-search-backend",
            "blastp",
            *(["--known-motif-policy", policy] if policy else []),
            *(["--known-motif-max-depth", "5"] if policy is None else []),
            "--dry-run",
        ],
    )

    assert result.exit_code == 0, result.output
    assert captured["cfg"].rebase_search_backend == "blastp"
    assert captured["cfg"].known_motif_policy == (policy or "motif-aware")
    assert captured["cfg"].known_motif_max_depth == (5 if policy is None else None)


def test_run_config_rejects_unknown_known_motif_policy(tmp_path: Path) -> None:
    with pytest.raises(MtaseMotifError, match="known-motif policy"):
        RunConfig(tmp_path / "genome.fa", tmp_path / "db", tmp_path / "out",
                  known_motif_policy="unsupported").normalized()


@pytest.mark.parametrize("genetic_code,provided_proteins", [(11, False), (4, False), (4, True)])
def test_run_cli_from_genome_writes_mtase_and_motif_results(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    genetic_code: int,
    provided_proteins: bool,
) -> None:
    genome = tmp_path / "genome.fa"
    genome.write_text(">contig\n" + "ATG" * 500 + "\n")
    db_dir = tmp_path / "db"
    out_dir = tmp_path / "results"
    _seed_ready_runtime_db(db_dir)
    expected_code = genetic_code
    proteins = tmp_path / "provided.faa"
    proteins.write_text(">contig_1\nMAAAAAAAAAA\n")

    def fake_prodigal(*, genome: Path, proteins_out: Path, gff_out: Path, genetic_code: int) -> None:
        assert not provided_proteins
        assert genetic_code == expected_code
        assert genome == tmp_path / "genome.fa"
        proteins_out.parent.mkdir(parents=True, exist_ok=True)
        proteins_out.write_text(">contig_1\nMAAAAAAAAAA\n")
        gff_out.write_text(
            "contig\tProdigal\tCDS\t1\t33\t.\t+\t0\tID=1_1;partial=00;start_type=ATG;\n"
        )

    def fake_hmmscan(**kwargs) -> None:
        kwargs["domtbl_out"].parent.mkdir(parents=True, exist_ok=True)
        kwargs["domtbl_out"].write_text(
            "N6_N4_Mtase PF01555.25 100 contig_1 - 300 1e-60 250.0 0.0 "
            "1 1 1e-60 1e-60 250.0 0.0 1 100 1 100 1 100 0.99 DNA methylase\n"
        )
        kwargs["log_out"].write_text("hmmscan complete\n")

    def fake_search_rebase(**kwargs) -> None:
        query_id = next(
            line[1:].split()[0]
            for line in kwargs["query_faa"].read_text().splitlines()
            if line.startswith(">")
        )
        kwargs["out_tsv"].parent.mkdir(parents=True, exist_ok=True)
        kwargs["out_tsv"].write_text(
            "query\ttarget\tevalue\tbits\tpident\tqcov\ttcov\n"
            f"{query_id}\tEcoRI\t1e-80\t300\t99\t100\t100\n"
        )

    monkeypatch.setattr(cli_module, "which", lambda name: f"/fake/{name}")
    monkeypatch.setattr(candidate_discovery_module.shutil, "which", lambda _name: None)
    monkeypatch.setattr(runner_module, "_run_prodigal", fake_prodigal)
    monkeypatch.setattr(runner_module, "_run_hmmscan", fake_hmmscan)
    monkeypatch.setattr(runner_module, "search_rebase", fake_search_rebase)

    result = CliRunner().invoke(
        cli_module.app,
        [
            "run",
            "--genome",
            str(genome),
            "--db-dir",
            str(db_dir),
            "--out",
            str(out_dir),
            "--rebase-search-backend",
            "blastp",
            *(["--genetic-code", str(genetic_code)] if genetic_code != 11 else []),
            *(["--proteins", str(proteins)] if provided_proteins else []),
        ],
    )

    assert result.exit_code == 0, result.output
    assert "Completed: 1 MTase candidate(s), 1 primary motif call(s)" in result.output
    candidate_lines = (out_dir / "details" / "mtase_candidates.tsv").read_text().splitlines()
    candidate_row = dict(zip(candidate_lines[0].split("\t"), candidate_lines[1].split("\t")))
    assert candidate_row["candidate_id"] == "contig_1"
    assert candidate_row["candidate_type_hint"] == "type_II_or_orphan_like"
    assert candidate_row["candidate_evidence_score"]
    assert "confidence" not in candidate_lines[0].split("\t")
    assert "pfam" in candidate_row["candidate_sources"]
    motif_lines = (out_dir / "results.tsv").read_text().splitlines()
    motif_row = dict(zip(motif_lines[0].split("\t"), motif_lines[1].split("\t")))
    assert motif_row["candidate_id"] == "contig_1"
    assert motif_row["motif_iupac"] == "GATC"
    assert motif_row["methylation"] == "m6A"
    assert motif_row["mod_position"] == "2"
    assert motif_row["mod_position_source"] == "motif_unique_base"
    assert motif_row["assignment_state"] == "linked"
    assert (out_dir / "artifacts" / "contig_1" / "motif" / "pwm.meme").is_file()
    assert not (out_dir / "work").exists()
    manifest = json.loads((out_dir / "run_manifest.json").read_text())
    assert manifest["total_candidates"] == 1
    assert manifest["schema_version"] == "mtase-motif-results-v2"
    assert manifest["inputs"]["genome"]["sha256"]
    assert manifest["inputs"]["genome"]["name"] == "genome.fa"
    assert "path" not in manifest["inputs"]["genome"]
    assert manifest["outputs"]["results"] == "results.tsv"
    assert manifest["parameters"]["genetic_code"] == (None if provided_proteins else expected_code)
    assert str(tmp_path) not in (out_dir / "run_manifest.json").read_text()


@pytest.mark.parametrize("genetic_code", [0, 7, 17, 26, True])
def test_run_config_rejects_unsupported_genetic_code(tmp_path: Path, genetic_code) -> None:
    with pytest.raises(MtaseMotifError, match="Unsupported Prodigal genetic code"):
        RunConfig(tmp_path / "genome.fa", tmp_path / "db", tmp_path / "out",
                  genetic_code=genetic_code).normalized()


@pytest.mark.parametrize("genetic_code", [None, 4])
def test_prodigal_command_selects_genetic_code(tmp_path: Path, monkeypatch, genetic_code) -> None:
    def fake_run(command, **kwargs):
        assert command[command.index("-g") + 1] == str(11 if genetic_code is None else genetic_code)
        assert command[command.index("-p") + 1] == "single"
        return subprocess.CompletedProcess(command, 0, "", "")

    monkeypatch.setattr(runner_module, "which", lambda name: "/fake/prodigal")
    monkeypatch.setattr(runner_module.subprocess, "run", fake_run)
    runner_module._run_prodigal(
        genome=tmp_path / "genome.fa", proteins_out=tmp_path / "proteins.faa",
        gff_out=tmp_path / "genes.gff", **({} if genetic_code is None else {"genetic_code": genetic_code}),
    )


def test_run_pipeline_passes_rebase_search_backend_to_both_searches(
    tmp_path: Path,
    monkeypatch,
) -> None:
    db_dir = tmp_path / "db"
    _seed_rebase_db(db_dir)
    pfam_subset = db_dir / "hmms" / "pfam" / "subset.hmm"
    pfam_subset.parent.mkdir(parents=True)
    pfam_subset.write_text("HMMER3/f\n")
    proteins = tmp_path / "proteins.faa"
    proteins.write_text(">query\nMPEPTIDE\n")
    cfg = RunConfig(
        genome_fasta=tmp_path / "genome.fa",
        db_dir=db_dir,
        out_dir=tmp_path / "out",
        proteins_faa=proteins,
        rebase_search_backend="blastp",
    ).normalized()
    ctx = resolve_run_context(cfg)
    search_calls: list[dict[str, object]] = []

    def fake_hmmscan(**kwargs) -> None:
        kwargs["domtbl_out"].parent.mkdir(parents=True, exist_ok=True)
        kwargs["domtbl_out"].write_text("")
        kwargs["log_out"].write_text("")

    def fake_build_candidates(**kwargs) -> None:
        kwargs["out_path"].parent.mkdir(parents=True, exist_ok=True)
        kwargs["out_path"].write_text("candidate_id\n")

    def fake_extract_candidate_proteins(**kwargs) -> None:
        kwargs["out_faa"].parent.mkdir(parents=True, exist_ok=True)
        kwargs["out_faa"].write_text("")

    def fake_search_rebase(**kwargs) -> None:
        search_calls.append(kwargs)
        kwargs["out_tsv"].parent.mkdir(parents=True, exist_ok=True)
        kwargs["out_tsv"].write_text("query\ttarget\tevalue\tbits\tpident\tqcov\ttcov\n")

    monkeypatch.setattr(runner_module, "_run_hmmscan", fake_hmmscan)
    monkeypatch.setattr(runner_module, "build_candidates", fake_build_candidates)
    monkeypatch.setattr(
        runner_module,
        "extract_candidate_proteins",
        fake_extract_candidate_proteins,
    )
    monkeypatch.setattr(runner_module, "search_rebase", fake_search_rebase)
    monkeypatch.setattr(runner_module, "infer_motifs", lambda **_kwargs: None)
    monkeypatch.setattr(runner_module, "write_db_contribution", lambda **_kwargs: None)

    runner_module.run_pipeline(ctx)

    assert [call["backend"] for call in search_calls] == ["blastp", "blastp"]
    assert [call["max_evalue"] for call in search_calls] == [1e-20, 1e-5]


def test_main_wraps_unexpected_exceptions(
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    def boom() -> None:
        raise ValueError("boom")

    monkeypatch.setattr(cli_module, "app", boom)

    with pytest.raises(SystemExit) as excinfo:
        cli_module.main()

    assert excinfo.value.code == 1
    captured = capsys.readouterr()
    assert "Unexpected error" in captured.out
    assert "boom" in captured.out


def test_main_wraps_mtase_motif_errors(
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    def boom() -> None:
        raise MtaseMotifError("bad input")

    monkeypatch.setattr(cli_module, "app", boom)

    with pytest.raises(SystemExit) as excinfo:
        cli_module.main()

    assert excinfo.value.code == 2
    captured = capsys.readouterr()
    assert "Error:" in captured.out
    assert "bad input" in captured.out


def test_cli_user_error_subprocess_has_no_traceback(tmp_path: Path) -> None:
    proc = subprocess.run(
        [
            sys.executable,
            "-m",
            "mtase_motif.cli",
            "db",
            "status",
            "--db-dir",
            str(tmp_path / "missing-db"),
        ],
        capture_output=True,
        text=True,
    )

    assert proc.returncode == 2
    combined = proc.stdout + proc.stderr
    assert "Error:" in combined
    assert "Traceback" not in combined


def test_db_fetch_help_mentions_tigrfams_local_source_only() -> None:
    proc = subprocess.run(
        [sys.executable, "-m", "mtase_motif.cli", "db", "fetch", "--help"],
        capture_output=True,
        text=True,
    )

    assert proc.returncode == 0
    assert "local-source-only" in proc.stdout


def test_db_fetch_rejects_tigrfams_without_source(tmp_path: Path) -> None:
    db_dir = tmp_path / "db"
    db_dir.mkdir()
    write_manifest(db_dir / "manifest.json", DbManifest())

    with pytest.raises(MtaseMotifError) as excinfo:
        db_fetch(FetchTarget.tigrfams, db_dir=db_dir, source=None)

    message = str(excinfo.value)
    assert "requires --source" in message
    assert "TIGRFAMs_15.0_HMM.LIB" in message
    assert "mtase-motif db index" in message
    assert "hmmpress" in message
    assert "hmmsearch" in message


def test_db_status_reports_provider_validation(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    db_dir = tmp_path / "db"
    db_dir.mkdir()
    write_manifest(db_dir / "manifest.json", DbManifest())

    cli_module.db_status(db_dir=db_dir)

    payload = json.loads(capsys.readouterr().out)
    assert payload["providers"]["pfam"]["valid"] is False
    assert payload["providers"]["tigrfams"]["valid"] is False
    assert payload["providers"]["rebase"]["valid"] is False
    assert "pfam not fetched" in payload["providers"]["pfam"]["validation_error"]


def test_doctor_report_collects_missing_database_and_executables(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.setattr(cli_module, "which", lambda name: "/usr/bin/hmmscan" if name == "hmmscan" else None)

    report = collect_doctor_report(db_dir=tmp_path / "missing_db")

    assert report["ok"] is False
    assert report["executables"]["hmmscan"]["available"] is True
    assert report["executables"]["prodigal"]["available"] is False
    assert report["database"]["manifest"]["exists"] is False
    assert "DB manifest missing" in report["issues"][0]
    assert "required executable missing: prodigal" in report["issues"]


def test_doctor_accepts_ready_basic_db_without_optional_tigrfams(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    db_dir = tmp_path / "db"
    _seed_ready_runtime_db(db_dir)
    available = {"prodigal", "hmmscan", "blastp", "makeblastdb"}
    monkeypatch.setattr(
        cli_module,
        "which",
        lambda name: f"/fake/{name}" if name in available else None,
    )

    report = collect_doctor_report(db_dir=db_dir)

    assert report["ok"] is True, report["issues"]
    assert report["database"]["runtime"]["ready"] is True
    assert report["database"]["runtime"]["rebase"]["usable_backend"] == "blastp"
    assert report["database"]["runtime"]["tigrfams"]["optional"] is True
    assert report["database"]["runtime"]["tigrfams"]["enabled"] is False
    assert report["database"]["runtime"]["rebase"]["withref_present"] is False
    assert any("withref metadata is missing" in item for item in report["advisories"])


def test_doctor_reports_unpressed_pfam_even_when_provider_directory_exists(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    db_dir = tmp_path / "db"
    _seed_ready_runtime_db(db_dir)
    Path(str(db_dir / "hmms" / "pfam" / "subset.hmm") + ".h3f").unlink()
    available = {"prodigal", "hmmscan", "blastp", "makeblastdb"}
    monkeypatch.setattr(
        cli_module,
        "which",
        lambda name: f"/fake/{name}" if name in available else None,
    )

    report = collect_doctor_report(db_dir=db_dir)

    assert report["ok"] is False
    assert report["database"]["runtime"]["pfam"]["ready"] is False
    assert any("Pfam subset HMM is not pressed" in issue for issue in report["issues"])


def test_doctor_report_counts_contradictory_assignment_signals(tmp_path: Path) -> None:
    out_dir = tmp_path / "out"
    out_dir.mkdir()
    (out_dir / "results.tsv").write_text(
        "candidate_id\twarnings\n"
        "cand1\tmethylation_support_contradiction;motif_architecture_inconsistent\n"
        "cand2\tmotif_architecture_inconsistent\n"
    )

    report = collect_doctor_report(db_dir=tmp_path / "missing_db", out_dir=out_dir)

    assert report["assignment_signals"]["methylation_contradictions"] == ["cand1"]
    assert report["assignment_signals"]["architecture_inconsistencies"] == ["cand1", "cand2"]
    assert any("architecture inconsistencies: 2" in issue for issue in report["issues"])


def test_doctor_report_flags_missing_out_dir(tmp_path: Path) -> None:
    missing_out = tmp_path / "missing_out"

    report = collect_doctor_report(db_dir=tmp_path / "missing_db", out_dir=missing_out)

    assert any(f"out_dir path missing: {missing_out.resolve()}" == issue for issue in report["issues"])


@pytest.mark.parametrize("depth,policy", [(0, "motif-aware"), (-2, "motif-aware"), (5, "evidence-weighted")])
def test_run_config_rejects_invalid_reference_depth(tmp_path, depth, policy):
    with pytest.raises(MtaseMotifError, match="known-motif-max-depth"):
        RunConfig(tmp_path / "genome", tmp_path / "db", tmp_path / "out",
                  known_motif_policy=policy, known_motif_max_depth=depth).normalized()
