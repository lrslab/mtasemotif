from __future__ import annotations

from pathlib import Path
from typing import Iterable, Optional


def write_placeholder_gff(path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("# No gene calls produced (proteins were provided via --proteins)\n")


def extract_candidate_proteins(*, proteins_faa: Path, candidates_tsv: Path, out_faa: Path) -> None:
    candidate_ids = load_candidate_ids(candidates_tsv)
    out_faa.parent.mkdir(parents=True, exist_ok=True)

    with out_faa.open("w") as out:
        for seq_id, seq in iter_fasta(proteins_faa):
            if seq_id not in candidate_ids:
                continue
            clean_seq = sanitize_protein_seq(seq)
            out.write(f">{seq_id}\n")
            out.write(_wrap(clean_seq) + "\n")


def load_candidate_ids(path: Path) -> set[str]:
    ids: set[str] = set()
    for idx, raw in enumerate(path.read_text().splitlines()):
        if idx == 0 or not raw:
            continue
        ids.add(raw.split("\t", 1)[0])
    return ids


def iter_fasta(path: Path) -> Iterable[tuple[str, str]]:
    seq_id: Optional[str] = None
    seq: list[str] = []
    with path.open() as handle:
        for raw in handle:
            line = raw.rstrip("\n")
            if line.startswith(">"):
                if seq_id is not None:
                    yield seq_id, "".join(seq)
                header = line[1:].strip()
                seq_id = header.split()[0]
                seq = []
                continue
            seq.append(line.strip())
    if seq_id is not None:
        yield seq_id, "".join(seq)


def _wrap(seq: str, width: int = 60) -> str:
    return "\n".join(seq[i : i + width] for i in range(0, len(seq), width))


def sanitize_protein_seq(seq: str) -> str:
    return "".join(ch for ch in seq.upper() if "A" <= ch <= "Z")
