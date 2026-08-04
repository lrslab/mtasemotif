from __future__ import annotations

import os
import re
import subprocess
import sys
import tarfile
from pathlib import Path

from mtase_motif import __version__
from mtase_motif.candidate_discovery import CANDIDATE_COLS
from mtase_motif.motif_inference import ASSIGNMENT_COLS
from mtase_motif.result_schema import (
    METHYLATION_SUPPORT_DETAIL_COLS,
    MOTIF_LOCI_COLS,
    RESULT_COLS,
    RESULT_SCHEMA_VERSION,
)


ROOT = Path(__file__).resolve().parents[1]


def _build_sdist(tmp_path: Path) -> Path:
    subprocess.check_call([sys.executable, "-m", "build", "--sdist", "--outdir", str(tmp_path)])
    return next(tmp_path.glob("*.tar.gz"))


def test_sdist_excludes_cache_and_macos_archive_dirs(tmp_path: Path) -> None:
    tgz = _build_sdist(tmp_path)
    with tarfile.open(tgz, "r:gz") as tf:
        names = tf.getnames()

    forbidden = [
        name
        for name in names
        if "__pycache__" in name or "__MACOSX" in name or name.endswith(".pyc")
    ]
    assert not forbidden, f"Unexpected transient files bundled in sdist: {forbidden[:20]}"


def test_sdist_excludes_local_db_and_run_artifacts(tmp_path: Path) -> None:
    tgz = _build_sdist(tmp_path)
    with tarfile.open(tgz, "r:gz") as tf:
        names = tf.getnames()

    forbidden_fragments = (
        "/real_db/",
        "/real_db_sources/",
        "/real_run_realdb",
        "/benchmarks/known_motif_panel/runs/",
        "/_db_rebase_test_",
        "/_db_test_",
        "/_rebase_src_",
        "/mtase_motif/mmcif.py",
        "/mtase_motif/panel.py",
        "/mtase_motif/structure_motif/",
    )
    forbidden = [name for name in names if any(fragment in name for fragment in forbidden_fragments)]
    assert not forbidden, f"Unexpected local data bundled in sdist: {forbidden[:20]}"


def test_module_invocation_shows_help() -> None:
    env = dict(os.environ, NO_COLOR="1", TERM="dumb")
    proc = subprocess.run(
        [sys.executable, "-m", "mtase_motif.cli", "--help"],
        capture_output=True,
        text=True,
        env=env,
    )
    stdout = re.sub(r"\x1b\[[0-9;?]*[ -/]*[@-~]", "", proc.stdout)

    assert proc.returncode == 0
    assert "Usage:" in stdout
    assert "mtase_motif.cli" in stdout
    assert "run" in stdout
    assert "db" in stdout
    assert "foldseek" not in stdout.lower()
    assert "mmcif" not in stdout.lower()


def test_documentation_matches_public_output_schema() -> None:
    schema_doc = (ROOT / "docs" / "output_schema.md").read_text()
    documented_columns = {
        *RESULT_COLS,
        *CANDIDATE_COLS,
        *ASSIGNMENT_COLS,
        *METHYLATION_SUPPORT_DETAIL_COLS,
        *MOTIF_LOCI_COLS,
    }
    missing = sorted(
        column for column in documented_columns if f"`{column}`" not in schema_doc
    )

    assert not missing, f"Public columns missing from output_schema.md: {missing}"
    assert f"`{RESULT_SCHEMA_VERSION}`" in schema_doc
    assert f"The main table contains {len(RESULT_COLS)} columns." in schema_doc


def test_readme_and_changelog_describe_current_release_contract() -> None:
    readme = (ROOT / "README.md").read_text()
    changelog = (ROOT / "CHANGELOG.md").read_text()

    assert f"one row and {len(RESULT_COLS)} analysis-ready columns" in readme
    for output_path in (
        "results.tsv",
        "details/mtase_candidates.tsv",
        "details/motif_assignments.tsv",
        "run_manifest.json",
    ):
        assert f"`{output_path}`" in readme

    assert re.search(rf"^## {re.escape(__version__)} - \d{{4}}-\d{{2}}-\d{{2}}$", changelog, re.M)
    assert "### Breaking output changes" in changelog
    for retired_path in ("motif_calls.tsv", "motif_assignment.tsv", "summary.tsv"):
        assert f"`{retired_path}`" in changelog


def test_github_release_uses_the_matching_changelog_section() -> None:
    workflow_path = ROOT / ".github" / "workflows" / "release.yml"
    if not workflow_path.exists():
        # GitHub workflow metadata is intentionally absent from the sdist.
        return
    workflow = workflow_path.read_text()

    assert "Extract release notes from changelog" in workflow
    assert "body_path: release-notes.md" in workflow
    assert "generate_release_notes: false" in workflow
