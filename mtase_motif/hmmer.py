from __future__ import annotations

import math
from dataclasses import dataclass
from pathlib import Path
from typing import Literal

from mtase_motif.util import MtaseMotifError


@dataclass(frozen=True)
class DomainHit:
    source: str
    model_acc: str
    model_name: str
    i_evalue: float
    description: str = ""
    model_description: str = ""
    sequence_description: str = ""


def parse_domtblout(
    domtbl: Path,
    evalue_thresh: float,
    *,
    source: str,
    program: Literal["hmmscan", "hmmsearch"] = "hmmscan",
) -> dict[str, list[DomainHit]]:
    if program not in {"hmmscan", "hmmsearch"}:
        raise ValueError(f"Unsupported HMMER domtbl program: {program}")
    if not math.isfinite(evalue_thresh) or evalue_thresh < 0:
        raise ValueError(f"HMMER e-value threshold must be finite and >= 0, got {evalue_thresh!r}")

    hits_by_query: dict[str, list[DomainHit]] = {}
    if not domtbl.exists():
        raise MtaseMotifError(f"HMMER domtblout file does not exist: {domtbl}")

    # domtblout can become large for whole proteomes.  Iterate over the file instead
    # of materialising it twice via read_text().splitlines().
    try:
        handle = domtbl.open()
    except OSError as exc:
        raise MtaseMotifError(f"Cannot read HMMER domtblout file {domtbl}: {exc}") from exc

    with handle:
        for line_number, raw in enumerate(handle, start=1):
            line = raw.strip()
            if not line or line.startswith("#"):
                continue
            fields = line.split(maxsplit=22)
            if len(fields) < 22:
                raise MtaseMotifError(
                    f"Malformed HMMER domtblout row at {domtbl}:{line_number}: "
                    f"expected at least 22 fields, found {len(fields)}"
                )
            target_description = fields[22] if len(fields) > 22 else ""

            if program == "hmmscan":
                model_name = fields[0]
                model_acc_raw = fields[1]
                query_id = fields[3]
                model_description = target_description
                sequence_description = ""
            else:  # hmmsearch: target is a protein and query is an HMM model.
                model_name = fields[3]
                model_acc_raw = fields[4]
                query_id = fields[0]
                model_description = ""
                sequence_description = target_description
            try:
                i_eval = float(fields[12])
            except ValueError as exc:
                raise MtaseMotifError(
                    f"Malformed HMMER i-Evalue at {domtbl}:{line_number}: {fields[12]!r}"
                ) from exc
            if not math.isfinite(i_eval) or i_eval < 0:
                raise MtaseMotifError(
                    f"Malformed HMMER i-Evalue at {domtbl}:{line_number}: {fields[12]!r}"
                )
            if i_eval > evalue_thresh:
                continue

            model_acc = (
                model_acc_raw.split(".", 1)[0]
                if model_acc_raw not in ("-", "")
                else model_acc_raw
            )
            hits_by_query.setdefault(query_id, []).append(
                DomainHit(
                    source=source,
                    model_acc=model_acc,
                    model_name=model_name,
                    i_evalue=i_eval,
                    description=target_description,
                    model_description=model_description,
                    sequence_description=sequence_description,
                )
            )
    return hits_by_query
