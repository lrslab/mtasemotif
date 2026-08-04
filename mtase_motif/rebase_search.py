from __future__ import annotations

import shutil
import subprocess
from dataclasses import dataclass
from pathlib import Path
from typing import Optional

from mtase_motif.util import MtaseMotifError


@dataclass(frozen=True)
class SearchDb:
    kind: str
    db_prefix: Path


def search_rebase(
    *,
    query_faa: Path,
    out_tsv: Path,
    mmseqs_db: Path,
    blast_db: Path,
    threads: int = 1,
    max_target_seqs: int = 50,
    max_evalue: Optional[float] = None,
    backend: str = "auto",
) -> None:
    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    header = "query\ttarget\tevalue\tbits\tpident\tqcov\ttcov\n"

    backend = _normalize_backend(backend)

    if not query_faa.exists() or query_faa.stat().st_size == 0:
        out_tsv.write_text(header)
        return

    db = pick_db(mmseqs_db=mmseqs_db, blast_db=blast_db, backend=backend)
    if db.kind == "mmseqs":
        run_mmseqs(
            query_faa,
            db.db_prefix,
            out_tsv,
            header,
            threads,
            max_target_seqs=max_target_seqs,
            max_evalue=max_evalue,
        )
        return
    if db.kind == "blast":
        run_blast(
            query_faa,
            db.db_prefix,
            out_tsv,
            header,
            threads,
            max_target_seqs=max_target_seqs,
            max_evalue=max_evalue,
        )
        return
    raise MtaseMotifError(f"Unknown DB kind: {db.kind}")


def pick_db(*, mmseqs_db: Path, blast_db: Path, backend: str = "auto") -> SearchDb:
    backend = _normalize_backend(backend)
    mmseqs_exe = shutil.which("mmseqs")
    blastp_exe = shutil.which("blastp")

    mmseqs_present = mmseqs_exe is not None and _mmseqs_db_exists(mmseqs_db)
    blast_present = blastp_exe is not None and _blast_db_exists(blast_db)

    if backend == "mmseqs":
        if not mmseqs_present:
            raise _backend_unavailable_error(
                backend="mmseqs",
                executable_present=mmseqs_exe is not None,
                db_present=_mmseqs_db_exists(mmseqs_db),
                db_prefix=mmseqs_db,
            )
        return SearchDb(kind="mmseqs", db_prefix=mmseqs_db)
    if backend == "blastp":
        if not blast_present:
            raise _backend_unavailable_error(
                backend="blastp",
                executable_present=blastp_exe is not None,
                db_present=_blast_db_exists(blast_db),
                db_prefix=blast_db,
            )
        return SearchDb(kind="blast", db_prefix=blast_db)

    if mmseqs_present:
        return SearchDb(kind="mmseqs", db_prefix=mmseqs_db)
    if blast_present:
        return SearchDb(kind="blast", db_prefix=blast_db)

    raise MtaseMotifError(
        "No usable REBASE protein search DB found.\n"
        "Expected either:\n"
        f"- mmseqs + MMseqs DB at {mmseqs_db}\n"
        f"- blastp + BLAST DB at {blast_db}"
    )


def run_mmseqs(
    query_faa: Path,
    target_db: Path,
    out_tsv: Path,
    header: str,
    threads: int,
    *,
    max_target_seqs: int = 50,
    max_evalue: Optional[float] = None,
) -> None:
    mmseqs = shutil.which("mmseqs")
    if mmseqs is None:
        raise MtaseMotifError("mmseqs not found in PATH (required for MMseqs REBASE search)")

    work_dir = out_tsv.parent / "mmseqs_work"
    work_dir.mkdir(parents=True, exist_ok=True)
    query_db = work_dir / "query_db"
    result_db = work_dir / "result_db"
    tmp_dir = work_dir / "tmp"
    tmp_dir.mkdir(parents=True, exist_ok=True)
    raw_out = work_dir / "convertalis.tsv"

    _run([mmseqs, "createdb", str(query_faa), str(query_db)])
    search_argv = [
        mmseqs,
        "search",
        str(query_db),
        str(target_db),
        str(result_db),
        str(tmp_dir),
        "-a",
        "--threads",
        str(threads),
        "--max-seqs",
        str(max_target_seqs),
    ]
    if max_evalue is not None:
        search_argv.extend(["-e", f"{max_evalue:g}"])
    _run(search_argv)
    _run(
        [
            mmseqs,
            "convertalis",
            str(query_db),
            str(target_db),
            str(result_db),
            str(raw_out),
            "--format-output",
            "query,target,evalue,bits,pident,qcov,tcov",
        ]
    )

    with out_tsv.open("w") as out:
        out.write(header)
        if not raw_out.exists():
            raise MtaseMotifError(f"MMseqs convertalis output missing: {raw_out}")
        for line in raw_out.read_text().splitlines():
            normalized = _normalize_mmseqs_search_row(line)
            if normalized:
                out.write(normalized + "\n")


def run_blast(
    query_faa: Path,
    blast_db: Path,
    out_tsv: Path,
    header: str,
    threads: int,
    *,
    max_target_seqs: int,
    max_evalue: Optional[float] = None,
) -> None:
    blastp = shutil.which("blastp")
    if blastp is None:
        raise MtaseMotifError("blastp not found in PATH (required for BLAST REBASE search)")

    argv = [
        blastp,
        "-query",
        str(query_faa),
        "-db",
        str(blast_db),
        "-max_target_seqs",
        str(max_target_seqs),
        "-num_threads",
        str(threads),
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
        raise MtaseMotifError(proc.stderr.strip() or "blastp failed")

    with out_tsv.open("w") as out:
        out.write(header)
        for line in proc.stdout.splitlines():
            if not line.strip():
                continue
            parts = line.split("\t")
            if len(parts) != 8:
                continue
            query, target, evalue, bits, pident_raw, qcov_raw, slen_raw, length_raw = parts
            try:
                pident_value = float(pident_raw)
                qcov = float(qcov_raw)
                slen = float(slen_raw)
                alen = float(length_raw)
            except ValueError:
                continue
            pident = (
                pident_raw
                if 0.0 <= pident_value <= 100.0
                else f"{_clamp_percent(pident_value):g}"
            )
            qcov = _clamp_percent(qcov)
            tcov = 0.0 if slen <= 0 else _clamp_percent(100.0 * alen / slen)
            out.write(f"{query}\t{target}\t{evalue}\t{bits}\t{pident}\t{qcov:g}\t{tcov:g}\n")


def _mmseqs_db_exists(prefix: Path) -> bool:
    return prefix.exists() or Path(str(prefix) + ".dbtype").exists()


def _blast_db_exists(prefix: Path) -> bool:
    return any(Path(str(prefix) + ext).exists() for ext in (".pin", ".psq", ".phr"))


def _normalize_backend(backend: str) -> str:
    normalized = backend.strip().lower()
    if normalized not in {"auto", "mmseqs", "blastp"}:
        raise MtaseMotifError(
            f"Unknown REBASE search backend {backend!r}. Choose one of: auto, mmseqs, blastp"
        )
    return normalized


def _backend_unavailable_error(
    *,
    backend: str,
    executable_present: bool,
    db_present: bool,
    db_prefix: Path,
) -> MtaseMotifError:
    executable = "mmseqs" if backend == "mmseqs" else "blastp"
    db_label = "MMseqs" if backend == "mmseqs" else "BLAST"
    reasons: list[str] = []
    if not executable_present:
        reasons.append(f"{executable} executable not found in PATH")
    if not db_present:
        reasons.append(f"{db_label} DB not found at {db_prefix}")
    return MtaseMotifError(f"REBASE search backend {backend!r} is unavailable: {'; '.join(reasons)}")


def _normalize_mmseqs_search_row(line: str) -> str:
    if not line.strip():
        return ""
    parts = line.split("\t")
    if len(parts) != 7:
        return ""
    query, target, evalue, bits, pident_raw, qcov_raw, tcov_raw = parts
    try:
        # MMseqs reports pident as a percentage (0..100), while qcov/tcov are
        # fractions (0..1).  Scaling all three would turn a real 0.8% identity
        # hit into an apparent 80% identity hit and could promote false MTases.
        pident = _clamp_percent(float(pident_raw))
        qcov = _fraction_to_percent(float(qcov_raw))
        tcov = _fraction_to_percent(float(tcov_raw))
    except ValueError:
        return ""
    return f"{query}\t{target}\t{evalue}\t{bits}\t{pident:g}\t{qcov:g}\t{tcov:g}"


def _fraction_to_percent(value: float) -> float:
    if 0 <= value <= 1:
        value *= 100.0
    return _clamp_percent(value)


def _clamp_percent(value: float) -> float:
    if value != value:
        return 0.0
    return min(100.0, max(0.0, value))


def _run(argv: list[str]) -> None:
    proc = subprocess.run(argv, capture_output=True, text=True)
    if proc.returncode != 0:
        raise MtaseMotifError(f"Command failed: {' '.join(argv)}\n{proc.stderr}")
