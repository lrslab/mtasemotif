from __future__ import annotations

import logging
from dataclasses import asdict
from enum import Enum
from pathlib import Path
from typing import Any, Optional

import typer
from rich.console import Console

from mtase_motif import __version__
from mtase_motif.config import DEFAULT_DB_DIR, DbLayout, RunConfig, expand_path
from mtase_motif.db.manifest import (
    DbManifest,
    load_manifest,
    load_provider_manifest,
    write_provider_manifest,
    write_manifest,
)
from mtase_motif.db.providers import get_provider_class, list_providers
from mtase_motif.logging_utils import configure_logging
from mtase_motif.methylation_support import hammerhead_motifs_to_methylation_support
from mtase_motif.runner import (
    build_run_plan,
    cleanup_work_dir,
    resolve_run_context,
    run_pipeline,
    summarize_pipeline_outputs,
    validate_fasta_file,
    validate_run_inputs,
)
from mtase_motif.util import MtaseMotifError, which


app = typer.Typer(add_completion=False)
db_app = typer.Typer(add_completion=False, no_args_is_help=True)
app.add_typer(db_app, name="db")

console = Console()
log = logging.getLogger("mtase_motif")

TIGRFAMS_SOURCE_HELP = (
    "tigrfams fetch is local-source-only and requires --source.\n"
    "Use a TIGRFAMs HMM file, or a directory containing one of: "
    "TIGRFAMs.hmm(.gz), TIGRFAMs_15.0_HMM.LIB(.gz), or *.HMM.LIB(.gz).\n"
    "Example: mtase-motif db fetch tigrfams --source /path/to/TIGRFAMs_15.0_HMM.LIB.gz\n"
    "Then run: mtase-motif db index\n"
    "HMMER tools are required: hmmpress during indexing and hmmsearch during runs."
)

DOCTOR_EXECUTABLES = (
    "prodigal",
    "hmmscan",
    "hmmsearch",
    "hmmpress",
    "mmseqs",
    "blastp",
    "makeblastdb",
    "fimo",
)


class FetchTarget(str, Enum):
    pfam = "pfam"
    tigrfams = "tigrfams"
    rebase = "rebase"


class MotifSensitivity(str, Enum):
    specific = "specific"
    balanced = "balanced"
    sensitive = "sensitive"


class RebaseSearchBackend(str, Enum):
    auto = "auto"
    mmseqs = "mmseqs"
    blastp = "blastp"


class KnownMotifPolicy(str, Enum):
    evidence_weighted = "evidence-weighted"
    motif_aware = "motif-aware"


def validate_runtime_dependencies(cfg: RunConfig, *, dry_run: bool) -> None:
    if cfg.methylation_rescue_unresolved and cfg.methylation_support_tsv is None:
        raise MtaseMotifError("--methylation-rescue-unresolved requires --methylation-support")

    if dry_run:
        return

    if cfg.proteins_faa is None and which("prodigal") is None:
        raise MtaseMotifError("prodigal not found in PATH (required unless --proteins is provided)")
    if which("hmmscan") is None:
        raise MtaseMotifError("hmmscan not found in PATH (HMMER required for candidate detection)")
    tigr_subset = cfg.db_dir / "hmms" / "tigrfams" / "subset.hmm"
    if tigr_subset.exists() and which("hmmsearch") is None:
        raise MtaseMotifError(
            f"Found TIGRFAMs subset but hmmsearch is not in PATH: {tigr_subset}\n"
            "Install HMMER tools including hmmsearch, or remove the TIGRFAMs subset."
        )
    if cfg.list_loci and which("fimo") is None:
        raise MtaseMotifError("fimo not found in PATH (MEME suite required for --list-loci)")


def validate_pressed_hmm_db(hmm_path: Path, *, label: str) -> None:
    missing = [Path(str(hmm_path) + ext) for ext in (".h3f", ".h3i", ".h3m", ".h3p")]
    missing = [p for p in missing if not p.exists()]
    if missing:
        raise MtaseMotifError(
            f"{label} is missing hmmpress index files for {hmm_path}.\n"
            "Run: mtase-motif db index"
        )


def collect_doctor_report(
    *,
    db_dir: Path = DEFAULT_DB_DIR,
    out_dir: Optional[Path] = None,
    genome: Optional[Path] = None,
    proteins: Optional[Path] = None,
    methylation_support: Optional[Path] = None,
) -> dict[str, Any]:
    db_dir = expand_path(db_dir)
    layout = DbLayout(db_dir=db_dir)
    issues: list[str] = []
    advisories: list[str] = []

    executables = {}
    for exe in DOCTOR_EXECUTABLES:
        found = which(exe)
        executables[exe] = {"available": found is not None, "path": found or ""}

    manifest_exists = layout.manifest_path.exists()
    if not manifest_exists:
        issues.append(f"DB manifest missing: {layout.manifest_path}")
    database: dict[str, Any] = {
        "db_dir": str(db_dir),
        "manifest": {"path": str(layout.manifest_path), "exists": manifest_exists},
        "providers": {},
    }
    manifest: Optional[DbManifest] = None
    configured_providers: set[str] = set()
    if manifest_exists:
        try:
            manifest = load_manifest(layout.manifest_path)
            database["manifest"]["data"] = asdict(manifest)
            configured_providers.update(manifest.providers)
        except Exception as exc:
            issues.append(f"DB manifest unreadable: {exc}")
            database["manifest"]["error"] = str(exc)
        for provider_name in list_providers():
            provider = get_provider_class(provider_name)(layout)
            info = dict(provider.status())
            configured = provider_name in configured_providers or (
                layout.manifests_dir / f"{provider_name}.json"
            ).is_file()
            if configured:
                configured_providers.add(provider_name)
            info["configured"] = configured
            info["required"] = provider_name in {"pfam", "rebase"}
            try:
                provider.validate()
                info["valid"] = True
            except MtaseMotifError as exc:
                info["valid"] = False
                info["validation_error"] = str(exc)
                if configured and provider_name not in {"pfam", "rebase"}:
                    issues.append(f"{provider_name} database invalid: {exc}")
            database["providers"][provider_name] = info

    runtime_database = _doctor_database_runtime_status(
        layout=layout,
        executables=executables,
        configured_providers=configured_providers,
    )
    database["runtime"] = runtime_database
    issues.extend(runtime_database["issues"])
    advisories.extend(runtime_database.get("advisories", []))
    issues.extend(_doctor_executable_issues(executables, proteins=proteins, database=database))

    evidence = {
        "out_dir": _path_status(out_dir, expect_dir=True),
        "genome": _path_status(genome),
        "proteins": _path_status(proteins),
        "methylation_support": _path_status(methylation_support),
    }

    for label, status in evidence.items():
        if status["provided"] and not status["exists"]:
            issues.append(f"{label} path missing: {status['path']}")
    for label, path in (("genome", genome), ("proteins", proteins)):
        if path is None:
            continue
        resolved = expand_path(path)
        if not resolved.is_file():
            continue
        try:
            stats = validate_fasta_file(
                resolved,
                label="Genome FASTA" if label == "genome" else "Proteins FASTA",
            )
            evidence[label]["fasta_records"] = stats.records
            evidence[label]["fasta_residues"] = stats.residues
            evidence[label]["fasta_valid"] = True
        except MtaseMotifError as exc:
            evidence[label]["fasta_valid"] = False
            evidence[label]["fasta_error"] = str(exc)
            issues.append(str(exc))

    weak_layers = {
        "tigrfams": bool(runtime_database["tigrfams"]["ready"]),
        "methylation_support": bool(methylation_support and methylation_support.exists()),
    }
    assignment_signals = inspect_assignment_signals(out_dir)
    issues.extend(assignment_signals.get("issues", []))

    return {
        "ok": not issues,
        "executables": executables,
        "database": database,
        "evidence": evidence,
        "weak_evidence_layers": weak_layers,
        "assignment_signals": assignment_signals,
        "advisories": advisories,
        "issues": issues,
    }


def _path_status(path: Optional[Path], *, expect_dir: bool = False) -> dict[str, Any]:
    if path is None:
        return {"provided": False, "path": "", "exists": False}
    resolved = expand_path(path)
    exists = resolved.is_dir() if expect_dir else resolved.exists()
    return {"provided": True, "path": str(resolved), "exists": exists}


def _doctor_database_runtime_status(
    *,
    layout: DbLayout,
    executables: dict[str, dict[str, Any]],
    configured_providers: set[str],
) -> dict[str, Any]:
    issues: list[str] = []
    advisories: list[str] = []

    pfam_subset = layout.pfam_dir / "subset.hmm"
    pfam_pressed = _pressed_hmm_status(pfam_subset)
    pfam_ready = bool(pfam_subset.is_file() and pfam_subset.stat().st_size > 0 and pfam_pressed["ready"])
    if not pfam_subset.is_file() or pfam_subset.stat().st_size == 0:
        issues.append(
            f"Pfam subset HMM missing or empty: {pfam_subset}. "
            "Run: mtase-motif db fetch pfam && mtase-motif db index"
        )
    elif not pfam_pressed["ready"]:
        issues.append(
            f"Pfam subset HMM is not pressed: {pfam_subset}. Run: mtase-motif db index"
        )

    tigr_subset = layout.tigrfams_dir / "subset.hmm"
    tigr_configured = "tigrfams" in configured_providers
    tigr_enabled = tigr_subset.is_file()
    tigr_pressed = _pressed_hmm_status(tigr_subset)
    tigr_ready = bool(
        tigr_enabled
        and tigr_subset.stat().st_size > 0
        and tigr_pressed["ready"]
        and executables["hmmsearch"]["available"]
    )
    if tigr_configured and not tigr_enabled:
        issues.append(
            f"TIGRFAMs was configured but its subset HMM is missing: {tigr_subset}. "
            "Run: mtase-motif db index"
        )
    elif tigr_enabled and tigr_subset.stat().st_size == 0:
        issues.append(f"TIGRFAMs subset HMM is empty: {tigr_subset}")
    elif tigr_enabled and not tigr_pressed["ready"]:
        issues.append(
            f"TIGRFAMs subset HMM is not pressed: {tigr_subset}. Run: mtase-motif db index"
        )

    rebase_versions = (
        sorted(path for path in layout.rebase_dir.iterdir() if path.is_dir())
        if layout.rebase_dir.is_dir()
        else []
    )
    rebase_version_dir = rebase_versions[-1] if rebase_versions else None
    rebase_enzymes = rebase_version_dir / "rebase_enzymes.tsv" if rebase_version_dir else None
    rebase_proteins = rebase_version_dir / "rebase_proteins.faa" if rebase_version_dir else None
    rebase_status = get_provider_class("rebase")(layout).status()
    withref_present = bool(rebase_status.get("withref_present", False))
    methylation_coverage = rebase_status.get("methylation_coverage", {})
    mmseqs_db = (
        rebase_version_dir / "mmseqs" / "rebase_proteins" if rebase_version_dir else None
    )
    blast_db = rebase_version_dir / "blast" / "rebase_proteins" if rebase_version_dir else None
    mmseqs_db_exists = bool(
        mmseqs_db is not None
        and (mmseqs_db.exists() or Path(str(mmseqs_db) + ".dbtype").exists())
    )
    blast_db_exists = bool(
        blast_db is not None
        and any(Path(str(blast_db) + ext).exists() for ext in (".pin", ".psq", ".phr"))
    )
    mmseqs_ready = mmseqs_db_exists and executables["mmseqs"]["available"]
    blast_ready = blast_db_exists and executables["blastp"]["available"]
    rebase_files_ready = bool(
        rebase_enzymes is not None
        and rebase_enzymes.is_file()
        and rebase_enzymes.stat().st_size > 0
        and rebase_proteins is not None
        and rebase_proteins.is_file()
        and rebase_proteins.stat().st_size > 0
    )
    rebase_ready = rebase_files_ready and (mmseqs_ready or blast_ready)

    if rebase_version_dir is None:
        issues.append(
            f"No REBASE version found under {layout.rebase_dir}. "
            "Run: mtase-motif db fetch rebase && mtase-motif db index"
        )
    else:
        if not withref_present:
            advisories.append(
                "REBASE withref metadata is missing; motif assignments can still run, but "
                "methylation types will be incomplete. Re-run: mtase-motif db fetch rebase "
                "&& mtase-motif db index"
            )
        if rebase_enzymes is None or not rebase_enzymes.is_file() or rebase_enzymes.stat().st_size == 0:
            issues.append(f"REBASE enzyme table missing or empty: {rebase_enzymes}")
        if rebase_proteins is None or not rebase_proteins.is_file() or rebase_proteins.stat().st_size == 0:
            issues.append(
                f"REBASE protein FASTA missing or empty: {rebase_proteins}. "
                "Re-fetch REBASE with protein dumps, then run: mtase-motif db index"
            )
        if not (mmseqs_ready or blast_ready):
            issues.append(
                "No usable REBASE search index/tool pair. Run: mtase-motif db index and "
                "install mmseqs or BLAST+ (blastp/makeblastdb)."
            )

    return {
        "ready": pfam_ready and rebase_ready,
        "pfam": {
            "subset": str(pfam_subset),
            "exists": pfam_subset.is_file(),
            "pressed": pfam_pressed,
            "ready": pfam_ready,
        },
        "tigrfams": {
            "configured": tigr_configured,
            "enabled": tigr_enabled,
            "subset": str(tigr_subset),
            "pressed": tigr_pressed,
            "ready": tigr_ready,
            "optional": True,
        },
        "rebase": {
            "version_dir": str(rebase_version_dir) if rebase_version_dir else "",
            "enzymes": str(rebase_enzymes) if rebase_enzymes else "",
            "proteins": str(rebase_proteins) if rebase_proteins else "",
            "mmseqs_db": str(mmseqs_db) if mmseqs_db else "",
            "mmseqs_db_exists": mmseqs_db_exists,
            "blast_db": str(blast_db) if blast_db else "",
            "blast_db_exists": blast_db_exists,
            "usable_backend": "mmseqs" if mmseqs_ready else "blastp" if blast_ready else "",
            "withref_present": withref_present,
            "methylation_coverage": methylation_coverage,
            "ready": rebase_ready,
        },
        "advisories": advisories,
        "issues": issues,
    }


def _pressed_hmm_status(hmm_path: Path) -> dict[str, Any]:
    sidecars = {ext: Path(str(hmm_path) + ext) for ext in (".h3f", ".h3i", ".h3m", ".h3p")}
    missing = [str(path) for path in sidecars.values() if not path.is_file()]
    return {
        "ready": not missing,
        "missing": missing,
        "sidecars": {ext: str(path) for ext, path in sidecars.items()},
    }


def _doctor_executable_issues(
    executables: dict[str, dict[str, Any]],
    *,
    proteins: Optional[Path],
    database: dict[str, Any],
) -> list[str]:
    issues: list[str] = []
    if proteins is None and not executables["prodigal"]["available"]:
        issues.append("required executable missing: prodigal")
    for exe in ("hmmscan",):
        if not executables[exe]["available"]:
            issues.append(f"required executable missing: {exe}")
    if not (executables["mmseqs"]["available"] or executables["blastp"]["available"]):
        issues.append("required executable missing: mmseqs or blastp")
    if database.get("runtime", {}).get("tigrfams", {}).get("enabled") and not executables[
        "hmmsearch"
    ]["available"]:
        issues.append("required executable missing: hmmsearch")
    return issues


def inspect_assignment_signals(out_dir: Optional[Path]) -> dict[str, Any]:
    if out_dir is None:
        return {"provided": False, "issues": []}
    out_dir = expand_path(out_dir)
    if not out_dir.is_dir():
        return {"provided": True, "out_dir": str(out_dir), "issues": []}
    result_rows = _read_tsv_rows(out_dir / "results.tsv")
    assignment_rows = _read_tsv_rows(out_dir / "details" / "motif_assignments.tsv")
    contradiction_rows = [
        row.get("candidate_id", "")
        for row in result_rows
        if "methylation_support_contradiction"
        in row.get("warnings", "")
    ]
    architecture_rows = [
        row.get("candidate_id", "")
        for row in result_rows
        if "motif_architecture_inconsistent"
        in row.get("warnings", "")
    ]
    issues: list[str] = []
    if contradiction_rows:
        issues.append(f"methylation contradictions: {len(set(contradiction_rows))} candidate(s)")
    if architecture_rows:
        issues.append(f"architecture inconsistencies: {len(set(architecture_rows))} candidate(s)")
    return {
        "provided": True,
        "out_dir": str(out_dir),
        "results_rows": len(result_rows),
        "assignment_rows": len(assignment_rows),
        "methylation_contradictions": sorted(set(contradiction_rows)),
        "architecture_inconsistencies": sorted(set(architecture_rows)),
        "issues": issues,
    }


def _read_tsv_rows(path: Optional[Path]) -> list[dict[str, str]]:
    if path is None or not path.exists():
        return []
    lines = path.read_text().splitlines()
    if not lines:
        return []
    header = lines[0].split("\t")
    rows: list[dict[str, str]] = []
    for raw in lines[1:]:
        if not raw:
            continue
        parts = raw.split("\t")
        rows.append({header[idx]: parts[idx] if idx < len(parts) else "" for idx in range(len(header))})
    return rows


@app.callback(invoke_without_command=True)
def main_callback(
    ctx: typer.Context,
    version: bool = typer.Option(False, "--version", help="Show version and exit."),
    log_level: str = typer.Option("INFO", "--log-level", help="Logging level."),
) -> None:
    if version:
        console.print(__version__)
        raise typer.Exit(code=0)
    ctx.ensure_object(dict)
    ctx.obj["log_level"] = log_level
    configure_logging(level=log_level)
    if ctx.invoked_subcommand is None:
        typer.echo(ctx.get_help())
        raise typer.Exit(code=0)


@db_app.command("init")
def db_init(
    db_dir: Path = typer.Option(DEFAULT_DB_DIR, "--db-dir", help="Database directory."),
    force: bool = typer.Option(False, "--force", help="Overwrite existing manifest."),
) -> None:
    db_dir = expand_path(db_dir)
    layout = DbLayout(db_dir=db_dir)
    layout.ensure_dirs()

    if layout.manifest_path.exists() and not force:
        raise MtaseMotifError(
            f"DB already initialized (manifest exists): {layout.manifest_path}\n"
            "Re-run with --force to overwrite."
        )

    write_manifest(layout.manifest_path, DbManifest())
    console.print(f"Initialized db at {db_dir}")


@db_app.command("status")
def db_status(
    db_dir: Path = typer.Option(DEFAULT_DB_DIR, "--db-dir", help="Database directory."),
) -> None:
    db_dir = expand_path(db_dir)
    layout = DbLayout(db_dir=db_dir)
    if not layout.manifest_path.exists():
        raise MtaseMotifError(
            f"DB not initialized: {layout.manifest_path}\nRun: mtase-motif db init"
        )
    manifest = load_manifest(layout.manifest_path)
    providers: dict[str, object] = {}
    for provider_name in list_providers():
        provider = get_provider_class(provider_name)(layout)
        info = dict(provider.status())
        try:
            provider.validate()
            info["valid"] = True
        except MtaseMotifError as e:
            info["valid"] = False
            info["validation_error"] = str(e)

        manifest_path = layout.manifests_dir / f"{provider_name}.json"
        if manifest_path.exists():
            try:
                info["manifest"] = asdict(load_provider_manifest(manifest_path))
            except Exception as e:
                info["manifest_error"] = str(e)
                info["manifest_path"] = str(manifest_path)
        providers[provider_name] = info
    console.print_json(data={"manifest": asdict(manifest), "providers": providers})


@db_app.command("fetch")
def db_fetch(
    target: FetchTarget = typer.Argument(
        ...,
        help="Which database to fetch. tigrfams is local-source-only and requires --source.",
    ),
    db_dir: Path = typer.Option(DEFAULT_DB_DIR, "--db-dir", help="Database directory."),
    source: Optional[Path] = typer.Option(
        None, "--source", help="Optional local source path (required for tigrfams)."
    ),
) -> None:
    db_dir = expand_path(db_dir)
    layout = DbLayout(db_dir=db_dir)
    if not layout.manifest_path.exists():
        raise MtaseMotifError("DB not initialized. Run: mtase-motif db init")

    if target is FetchTarget.tigrfams and source is None:
        raise MtaseMotifError(TIGRFAMS_SOURCE_HELP)

    if source is not None:
        source = expand_path(source)

    layout.manifests_dir.mkdir(parents=True, exist_ok=True)
    provider_cls = get_provider_class(target.value)
    provider = provider_cls(layout)
    pm = provider.fetch(source=source)

    provider_manifest_path = layout.manifests_dir / f"{target.value}.json"
    write_provider_manifest(provider_manifest_path, pm)

    manifest = load_manifest(layout.manifest_path)
    rel = str(provider_manifest_path.relative_to(layout.db_dir))
    manifest.providers[target.value] = {"manifest": rel}
    write_manifest(layout.manifest_path, manifest)

    console.print(f"Fetched {target.value} into {db_dir}")


@db_app.command("index")
def db_index(
    db_dir: Path = typer.Option(DEFAULT_DB_DIR, "--db-dir", help="Database directory."),
) -> None:
    db_dir = expand_path(db_dir)
    layout = DbLayout(db_dir=db_dir)
    if not layout.manifest_path.exists():
        raise MtaseMotifError("DB not initialized. Run: mtase-motif db init")

    manifest = load_manifest(layout.manifest_path)
    if not layout.manifests_dir.exists():
        console.print("No provider manifests found to index.")
        raise typer.Exit(code=0)

    errors: list[tuple[str, str]] = []
    for path in sorted(layout.manifests_dir.glob("*.json")):
        provider_name = path.stem
        provider_cls = get_provider_class(provider_name)
        provider = provider_cls(layout)
        try:
            pm = provider.index()
            write_provider_manifest(path, pm)
            manifest.providers.setdefault(provider_name, {"manifest": str(path.relative_to(layout.db_dir))})
            console.print(f"Indexed {provider_name}")
        except MtaseMotifError as e:
            errors.append((provider_name, str(e)))
            console.print(f"[red]Index failed[/red] {provider_name}: {e}")

    write_manifest(layout.manifest_path, manifest)
    if errors:
        raise MtaseMotifError(
            "Some providers failed to index:\n"
            + "\n".join([f"- {name}: {msg}" for name, msg in errors])
        )
    console.print(f"Indexed providers in {db_dir}")


@app.command("convert-hammerhead-support")
def convert_hammerhead_support(
    motifs_tsv: Path = typer.Option(
        ...,
        "--motifs-tsv",
        exists=True,
        dir_okay=False,
        help="Hammerhead motifs.tsv to convert into normalized methylation support.",
    ),
    out_tsv: Path = typer.Option(
        Path("methylation_support.tsv"),
        "--out-tsv",
        help="Output normalized methylation-support TSV.",
    ),
    candidate_id: str = typer.Option(
        "",
        "--candidate-id",
        help="Optional candidate_id to stamp on every support row.",
    ),
    min_methylated: int = typer.Option(
        1,
        "--min-methylated",
        min=0,
        help="Minimum x_high count required to emit a motif.",
    ),
    min_fraction: float = typer.Option(
        0.0,
        "--min-fraction",
        min=0.0,
        max=1.0,
        help="Minimum x_high / (x_high + x_low) fraction required to emit a motif.",
    ),
    top_n: Optional[int] = typer.Option(
        None,
        "--top-n",
        min=1,
        help="Keep only the first N passing motifs in Hammerhead ranking order.",
    ),
    adenine_methylation: str = typer.Option(
        "m6A",
        "--adenine-methylation",
        help="Methylation label to emit for Hammerhead A-centered motifs.",
    ),
    cytosine_methylation: str = typer.Option(
        "m5C",
        "--cytosine-methylation",
        help="Methylation label to emit for Hammerhead C-centered motifs.",
    ),
) -> None:
    records = hammerhead_motifs_to_methylation_support(
        motifs_tsv=motifs_tsv,
        out_tsv=out_tsv,
        candidate_id=candidate_id,
        min_methylated=min_methylated,
        min_fraction=min_fraction,
        top_n=top_n,
        adenine_methylation=adenine_methylation,
        cytosine_methylation=cytosine_methylation,
    )
    console.print(f"Wrote {out_tsv} ({len(records)} motifs)")


@app.command("doctor")
def doctor(
    db_dir: Path = typer.Option(DEFAULT_DB_DIR, "--db-dir", help="Database directory."),
    out_dir: Optional[Path] = typer.Option(
        None, "--out", help="Optional output directory to inspect for contradictory assignment signals."
    ),
    genome: Optional[Path] = typer.Option(None, "--genome", help="Optional genome FASTA to check."),
    proteins: Optional[Path] = typer.Option(None, "--proteins", help="Optional proteins FASTA to check."),
    methylation_support: Optional[Path] = typer.Option(
        None, "--methylation-support", help="Optional methylation support TSV to check."
    ),
    json_output: bool = typer.Option(False, "--json", help="Print the full doctor report as JSON."),
) -> None:
    report = collect_doctor_report(
        db_dir=db_dir,
        out_dir=out_dir,
        genome=genome,
        proteins=proteins,
        methylation_support=methylation_support,
    )
    if json_output:
        console.print_json(data=report)
        return

    console.print("Doctor status: " + ("OK" if report["ok"] else "issues found"))
    if report["issues"]:
        for issue in report["issues"]:
            console.print(f"- {issue}")
    else:
        console.print("No blocking issues detected.")
    for advisory in report.get("advisories", []):
        console.print(f"Advisory: {advisory}")


@app.command("run")
def run(
    ctx: typer.Context,
    genome: Path = typer.Option(
        ...,
        "--genome",
        exists=True,
        file_okay=True,
        dir_okay=False,
        readable=True,
        help="Genome FASTA (.fna/.fa).",
    ),
    out: Path = typer.Option(Path("results"), "--out", help="Output directory."),
    db_dir: Path = typer.Option(DEFAULT_DB_DIR, "--db-dir", help="Database directory."),
    proteins: Optional[Path] = typer.Option(
        None,
        "--proteins",
        exists=True,
        file_okay=True,
        dir_okay=False,
        readable=True,
        help="Optional proteins FASTA; skips gene calling.",
    ),
    genetic_code: int = typer.Option(
        11,
        "--genetic-code",
        min=1,
        max=25,
        help="Prodigal translation table (default 11). Ignored when --proteins is supplied.",
    ),
    list_loci: bool = typer.Option(
        False,
        "--list-loci",
        help=(
            "Scan assigned motifs across the genome with FIMO and write summary, "
            "per-candidate locus, and QC outputs. Off by default."
        ),
    ),
    known_motifs: Optional[Path] = typer.Option(
        None,
        "--known-motifs",
        exists=True,
        file_okay=True,
        dir_okay=False,
        readable=True,
        help=(
            "Optional UTF-8, tab-delimited motif-first table with one motif per row. "
            "Use motif_iupac (aliases: observed_motif_iupac, motif); optional columns "
            "are known_motif_id (alias: motif_id), methylation, mod_position, and "
            "source. Enables reverse motif-to-enzyme attribution with expanded "
            "REBASE and R-M neighborhood evidence."
        ),
    ),
    known_motif_policy: KnownMotifPolicy = typer.Option(
        KnownMotifPolicy.motif_aware,
        "--known-motif-policy",
        help=(
            "With --known-motifs, motif-aware selects complete motif matches by alignment. "
            "Choose evidence-weighted for the v0.4.0 composite scoring policy."
        ),
    ),
    known_motif_max_depth: Optional[int] = typer.Option(
        None, "--known-motif-max-depth", min=1,
        help="With motif-aware linking, use references up to this competition rank "
             "within each protein. The default uses all eligible retrieved references.",
    ),
    keep_work: bool = typer.Option(
        False,
        "--keep-work",
        help=(
            "Keep internal intermediates under work/ after a successful run. "
            "By default they are removed after output validation."
        ),
    ),
    methylation_support: Optional[Path] = typer.Option(
        None,
        "--methylation-support",
        exists=True,
        help=(
            "Optional normalized TSV with motif_iupac plus methylated_instances and "
            "unmethylated_instances counts; candidate_id may be included for candidate-specific support."
        ),
    ),
    methylation_rescue_unresolved: bool = typer.Option(
        False,
        "--methylation-rescue-unresolved",
        "--de-novo-rescue",
        help=(
            "Use candidate-specific methylation-support motifs as an optional rescue for unresolved "
            "candidates. Default off; requires --methylation-support."
        ),
    ),
    rebase_search_backend: RebaseSearchBackend = typer.Option(
        RebaseSearchBackend.auto,
        "--rebase-search-backend",
        help=(
            "REBASE protein search backend. Auto prefers MMseqs when both indexed backends "
            "are available."
        ),
    ),
    motif_sensitivity: MotifSensitivity = typer.Option(
        MotifSensitivity.balanced,
        "--motif-sensitivity",
        help=(
            "Motif inference threshold profile. Use sensitive for remote REBASE families; "
            "use specific to reduce weak transfers."
        ),
    ),
    motif_max_evalue: Optional[float] = typer.Option(
        None,
        "--motif-max-evalue",
        min=0.0,
        help="Override max e-value for direct REBASE hits used in motif inference.",
    ),
    motif_min_pident: Optional[float] = typer.Option(
        None,
        "--motif-min-pident",
        min=0.0,
        max=100.0,
        help="Override minimum percent identity for direct REBASE motif transfer.",
    ),
    motif_min_qcov: Optional[float] = typer.Option(
        None,
        "--motif-min-qcov",
        min=0.0,
        max=100.0,
        help="Override minimum query coverage for direct REBASE motif transfer.",
    ),
    motif_min_tcov: Optional[float] = typer.Option(
        None,
        "--motif-min-tcov",
        min=0.0,
        max=100.0,
        help="Override minimum target coverage for direct REBASE motif transfer.",
    ),
    related_min_pident: Optional[float] = typer.Option(
        None,
        "--related-min-pident",
        min=0.0,
        max=100.0,
        help="Override minimum percent identity for candidate-to-candidate motif transfer.",
    ),
    related_min_qcov: Optional[float] = typer.Option(
        None,
        "--related-min-qcov",
        min=0.0,
        max=100.0,
        help="Override minimum query coverage for candidate-to-candidate motif transfer.",
    ),
    related_min_tcov: Optional[float] = typer.Option(
        None,
        "--related-min-tcov",
        min=0.0,
        max=100.0,
        help="Override minimum target coverage for candidate-to-candidate motif transfer.",
    ),
    rebase_family_max_evalue: Optional[float] = typer.Option(
        None,
        "--rebase-family-max-evalue",
        min=0.0,
        help="Override max e-value for REBASE-family rescue against motif-labeled proteins.",
    ),
    rebase_family_min_pident: Optional[float] = typer.Option(
        None,
        "--rebase-family-min-pident",
        min=0.0,
        max=100.0,
        help="Override minimum identity for REBASE-family rescue.",
    ),
    rebase_family_min_qcov: Optional[float] = typer.Option(
        None,
        "--rebase-family-min-qcov",
        min=0.0,
        max=100.0,
        help="Override minimum query coverage for REBASE-family rescue.",
    ),
    rebase_family_min_tcov: Optional[float] = typer.Option(
        None,
        "--rebase-family-min-tcov",
        min=0.0,
        max=100.0,
        help="Override minimum target coverage for REBASE-family rescue.",
    ),
    rebase_family_min_support: Optional[int] = typer.Option(
        None,
        "--rebase-family-min-support",
        min=1,
        help="Override the number of agreeing REBASE-family rescue hits needed for a primary motif.",
    ),
    rebase_hint_max_evalue: Optional[float] = typer.Option(
        None,
        "--rebase-hint-max-evalue",
        min=0.0,
        help="Override max e-value for weak REBASE-family hint reporting.",
    ),
    rebase_hint_min_bits: Optional[float] = typer.Option(
        None,
        "--rebase-hint-min-bits",
        min=0.0,
        help="Override minimum bitscore for weak REBASE-family hint reporting.",
    ),
    rebase_hint_min_pident: Optional[float] = typer.Option(
        None,
        "--rebase-hint-min-pident",
        min=0.0,
        max=100.0,
        help="Override minimum identity for weak REBASE-family hint reporting.",
    ),
    rebase_hint_min_qcov: Optional[float] = typer.Option(
        None,
        "--rebase-hint-min-qcov",
        min=0.0,
        max=100.0,
        help="Override minimum query coverage for weak REBASE-family hint reporting.",
    ),
    rebase_hint_min_tcov: Optional[float] = typer.Option(
        None,
        "--rebase-hint-min-tcov",
        min=0.0,
        max=100.0,
        help="Override minimum target coverage for weak REBASE-family hint reporting.",
    ),
    jobs: int = typer.Option(1, "-j", "--jobs", min=1, help="Parallel jobs for native tools."),
    dry_run: bool = typer.Option(False, "--dry-run", help="Print the native pipeline plan and exit."),
) -> None:
    cfg = RunConfig(
        genome_fasta=genome,
        db_dir=db_dir,
        out_dir=out,
        proteins_faa=proteins,
        genetic_code=genetic_code,
        list_loci=list_loci,
        keep_work=keep_work,
        methylation_support_tsv=methylation_support,
        known_motifs_tsv=known_motifs,
        known_motif_policy=known_motif_policy.value,
        known_motif_max_depth=known_motif_max_depth,
        methylation_rescue_unresolved=methylation_rescue_unresolved,
        rebase_search_backend=rebase_search_backend.value,
        motif_sensitivity=motif_sensitivity.value,
        motif_max_evalue=motif_max_evalue,
        motif_min_pident=motif_min_pident,
        motif_min_qcov=motif_min_qcov,
        motif_min_tcov=motif_min_tcov,
        related_min_pident=related_min_pident,
        related_min_qcov=related_min_qcov,
        related_min_tcov=related_min_tcov,
        rebase_family_max_evalue=rebase_family_max_evalue,
        rebase_family_min_pident=rebase_family_min_pident,
        rebase_family_min_qcov=rebase_family_min_qcov,
        rebase_family_min_tcov=rebase_family_min_tcov,
        rebase_family_min_support=rebase_family_min_support,
        rebase_hint_max_evalue=rebase_hint_max_evalue,
        rebase_hint_min_bits=rebase_hint_min_bits,
        rebase_hint_min_pident=rebase_hint_min_pident,
        rebase_hint_min_qcov=rebase_hint_min_qcov,
        rebase_hint_min_tcov=rebase_hint_min_tcov,
    )
    cfg = cfg.normalized()
    input_stats = validate_run_inputs(cfg)
    log_level = "INFO"
    if ctx.obj and isinstance(ctx.obj, dict):
        log_level = str(ctx.obj.get("log_level", log_level))

    layout = DbLayout(db_dir=cfg.db_dir)
    if not layout.manifest_path.exists():
        raise MtaseMotifError(f"DB not initialized: {layout.manifest_path}\nRun: mtase-motif db init")

    validate_runtime_dependencies(cfg, dry_run=dry_run)
    run_ctx = resolve_run_context(cfg)

    if not run_ctx.pfam_subset.exists():
        raise MtaseMotifError(
            f"Missing Pfam subset HMM: {run_ctx.pfam_subset}\n"
            "Run: mtase-motif db fetch pfam && mtase-motif db index\n"
            "(or use --source <Pfam-A.hmm(.gz)> for offline mode)"
        )
    if not dry_run:
        validate_pressed_hmm_db(run_ctx.pfam_subset, label="Pfam subset HMM")

    if not run_ctx.rebase_enzymes.exists():
        raise MtaseMotifError(
            f"Missing {run_ctx.rebase_enzymes}. Re-run: mtase-motif db fetch rebase ..."
        )
    if not run_ctx.rebase_proteins.exists():
        raise MtaseMotifError(
            f"Missing {run_ctx.rebase_proteins}.\n"
            "Re-run: mtase-motif db fetch rebase && mtase-motif db index\n"
            "(or place rebase_proteins.faa or one or more REBASE *_Protein.txt protein "
            "dumps in your rebase --source dir and re-run fetch/index)."
        )

    if not dry_run:
        if run_ctx.tigr_subset is not None:
            validate_pressed_hmm_db(run_ctx.tigr_subset, label="TIGRFAMs subset HMM")
        mmseqs_ok = which("mmseqs") is not None and (
            run_ctx.mmseqs_db.exists() or Path(str(run_ctx.mmseqs_db) + ".dbtype").exists()
        )
        blast_ok = which("blastp") is not None and any(
            Path(str(run_ctx.blast_db) + ext).exists() for ext in (".pin", ".psq", ".phr")
        )
        backend_ok = {
            "auto": mmseqs_ok or blast_ok,
            "mmseqs": mmseqs_ok,
            "blastp": blast_ok,
        }[cfg.rebase_search_backend]
        if not backend_ok:
            raise MtaseMotifError(
                f"REBASE search backend {cfg.rebase_search_backend!r} is unavailable under "
                f"{run_ctx.rebase_version_dir}.\n"
                "Run: mtase-motif db index and install the selected search tool."
            )

    cfg.out_dir.mkdir(parents=True, exist_ok=True)
    configure_logging(level=log_level, log_file=cfg.out_dir / "logs" / "run.jsonl")
    log.info(
        "run_config genome=%s db_dir=%s out_dir=%s proteins=%s list_loci=%s "
        "known_motifs=%s rebase_search_backend=%s",
        cfg.genome_fasta,
        cfg.db_dir,
        cfg.out_dir,
        cfg.proteins_faa,
        cfg.list_loci,
        cfg.known_motifs_tsv,
        cfg.rebase_search_backend,
    )

    if dry_run:
        genome_stats = input_stats["genome"]
        console.print(
            f"Input genome: {genome_stats.records} FASTA record(s), "
            f"{genome_stats.residues} sequence characters"
        )
        if "proteins" in input_stats:
            protein_stats = input_stats["proteins"]
            console.print(
                f"Input proteins: {protein_stats.records} FASTA record(s), "
                f"{protein_stats.residues} sequence characters"
            )
        console.print("Planned native pipeline:")
        for idx, step in enumerate(build_run_plan(run_ctx), start=1):
            console.print(f"{idx}. {step}")
        raise typer.Exit(code=0)

    run_pipeline(run_ctx, jobs=jobs, dry_run=False, logger=log)
    summary = summarize_pipeline_outputs(run_ctx)
    work_removed = cleanup_work_dir(run_ctx)
    console.print(
        "Completed: "
        f"{summary.candidates} MTase candidate(s), "
        f"{summary.primary_motifs} primary motif call(s), "
        f"{summary.hint_only_motifs} hint-only call(s), "
        f"{summary.unresolved} unresolved; "
        f"{summary.attention_required} require review."
    )
    console.print(f"Output directory: {run_ctx.cfg.out_dir}")
    console.print(f"Main results: {run_ctx.results_tsv}")
    console.print(f"Candidate details: {run_ctx.candidates_tsv}")
    console.print(f"Assignment details: {run_ctx.motif_assignment_tsv}")
    if run_ctx.cfg.methylation_support_tsv is not None:
        console.print(
            f"Methylation support details: {run_ctx.methylation_support_detail_tsv}"
        )
    if run_ctx.cfg.known_motifs_tsv is not None:
        console.print(f"Known motif links: {run_ctx.known_motif_links_tsv}")
    if run_ctx.cfg.list_loci:
        console.print(f"Motif loci: {run_ctx.motif_loci_tsv}")
    if run_ctx.cfg.keep_work:
        console.print(f"Internal work retained: {run_ctx.work_dir}")
    elif work_removed:
        console.print("Internal work removed (use --keep-work to retain it).")


def main() -> None:
    try:
        app()
    except MtaseMotifError as e:
        console.print(f"[red]Error:[/red] {e}")
        raise SystemExit(2)
    except typer.Exit:
        raise
    except Exception as e:
        console.print(f"[red]Unexpected error:[/red] {e}")
        raise SystemExit(1)


if __name__ == "__main__":
    main()
