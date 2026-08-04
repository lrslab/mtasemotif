from __future__ import annotations

import re
from pathlib import Path

from mtase_motif.methylation import methylation_labels


IUPAC_TO_BASES: dict[str, set[str]] = {
    "A": {"A"},
    "C": {"C"},
    "G": {"G"},
    "T": {"T"},
    "U": {"T"},
    "R": {"A", "G"},
    "Y": {"C", "T"},
    "S": {"G", "C"},
    "W": {"A", "T"},
    "K": {"G", "T"},
    "M": {"A", "C"},
    "B": {"C", "G", "T"},
    "D": {"A", "G", "T"},
    "H": {"A", "C", "T"},
    "V": {"A", "C", "G"},
    "N": {"A", "C", "G", "T"},
}

_COMPLEMENT: dict[str, str] = {"A": "T", "C": "G", "G": "C", "T": "A"}
_BASES: tuple[str, ...] = ("A", "C", "G", "T")

_UNKNOWN_MOTIF_VALUES = {
    "?",
    "N/A",
    "NONE",
    "NOT KNOWN",
    "UNKNOWN",
    "UNDETERMINED",
}
_OFFSET_ANNOTATION_RE = re.compile(
    r"[([{]\s*[+-]?\d+\s*(?:/\s*[+-]?\d+\s*)?[)\]}]"
)
_STRAND_END_RE = re.compile(r"[53]\s*['\N{PRIME}]")

_BASESET_TO_IUPAC: dict[frozenset[str], str] = {}
for _sym in ("A", "C", "G", "T", "R", "Y", "S", "W", "K", "M", "B", "D", "H", "V", "N"):
    _BASESET_TO_IUPAC[frozenset(IUPAC_TO_BASES[_sym])] = _sym


def normalize_iupac(seq: str) -> str:
    text = seq.strip().upper()
    if not text or text in _UNKNOWN_MOTIF_VALUES:
        return ""

    # REBASE and enzyme catalogues commonly append cleavage offsets (for
    # example ``GGTCTC(1/5)``) or 5'/3' strand labels.  These annotations are
    # not recognition-sequence positions and must not become spurious Ns.
    text = _OFFSET_ANNOTATION_RE.sub("", text)
    text = _STRAND_END_RE.sub("", text)

    out: list[str] = []
    for ch in text:
        if ch == "U":
            out.append("T")
        elif ch in IUPAC_TO_BASES:
            out.append(ch)
        elif ch == "X":
            out.append("N")
        elif ch in {"^", "/", "(", ")", "[", "]", "{", "}", "-", "_"}:
            continue
        elif ch.isspace():
            continue
        else:
            # Silently turning arbitrary catalogue text such as ``unknown``
            # into an IUPAC sequence creates false motif calls.  Only X has a
            # conventional unknown-base interpretation; other characters
            # invalidate the value.
            return ""
    return "".join(out)


def is_informative_iupac(seq: str) -> bool:
    """Return whether *seq* constrains at least one recognition position."""

    norm = normalize_iupac(seq)
    return bool(norm) and any(ch != "N" for ch in norm)


def iupac_to_pwm(seq: str) -> list[list[float]]:
    matrix: list[list[float]] = []
    for ch in seq:
        allowed = IUPAC_TO_BASES.get(ch, IUPAC_TO_BASES["N"])
        p = 1.0 / float(len(allowed))
        matrix.append([p if b in allowed else 0.0 for b in _BASES])
    return matrix


def iupac_degeneracy(seq: str) -> int:
    total = 1
    for ch in normalize_iupac(seq):
        total *= len(IUPAC_TO_BASES.get(ch, IUPAC_TO_BASES["N"]))
    return total


def reverse_complement_iupac(seq: str) -> str:
    out: list[str] = []
    for ch in reversed(normalize_iupac(seq)):
        bases = IUPAC_TO_BASES.get(ch, IUPAC_TO_BASES["N"])
        out.append(_BASESET_TO_IUPAC.get(frozenset(_complement_bases(bases)), "N"))
    return "".join(out)


def canonicalize_iupac_orientation(seq: str) -> str:
    norm = normalize_iupac(seq)
    if not norm:
        return ""
    rc = reverse_complement_iupac(norm)
    return min(norm, rc)


def matches_iupac_sequence(seq: str, motif_iupac: str) -> bool:
    seq_norm = seq.upper().replace("U", "T")
    motif_norm = normalize_iupac(motif_iupac)
    if len(seq_norm) != len(motif_norm):
        return False
    for base, sym in zip(seq_norm, motif_norm):
        if base not in IUPAC_TO_BASES.get(sym, IUPAC_TO_BASES["N"]):
            return False
    return True


def iupac_motif_mismatch_count(
    seq_a: str,
    seq_b: str,
    *,
    max_spacer_delta: int = 0,
) -> int | None:
    """Return the best IUPAC incompatibility count across orientations.

    Ambiguous symbols match when their base sets overlap. For bipartite motifs,
    the central N-run may differ by up to ``max_spacer_delta`` bases.
    """

    norm_a = normalize_iupac(seq_a)
    norm_b = normalize_iupac(seq_b)
    if not norm_a or not norm_b:
        return None

    counts: list[int] = []
    for oriented_b in dict.fromkeys([norm_b, reverse_complement_iupac(norm_b)]):
        count = _iupac_mismatch_count_oriented(
            norm_a,
            oriented_b,
            max_spacer_delta=max_spacer_delta,
        )
        if count is not None:
            counts.append(count)
    return min(counts) if counts else None


def motifs_near_match(
    seq_a: str,
    seq_b: str,
    *,
    max_mismatches: int = 1,
    max_spacer_delta: int = 1,
) -> bool:
    mismatch_count = iupac_motif_mismatch_count(
        seq_a,
        seq_b,
        max_spacer_delta=max_spacer_delta,
    )
    return mismatch_count is not None and mismatch_count <= max_mismatches


def write_meme_pwm(path: Path, *, motif_id: str, motif_iupac: str) -> None:
    matrix = iupac_to_pwm(motif_iupac)
    write_meme_matrix(path, motif_id=motif_id, matrix=matrix, nsites=20)


def write_meme_matrix(path: Path, *, motif_id: str, matrix: list[list[float]], nsites: int) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as f:
        f.write("MEME version 4\n\n")
        f.write("ALPHABET= ACGT\n\n")
        f.write("strands: + -\n\n")
        f.write("Background letter frequencies (from uniform background):\n")
        f.write("A 0.25 C 0.25 G 0.25 T 0.25\n\n")
        f.write(f"MOTIF {motif_id}\n")
        f.write(
            f"letter-probability matrix: alength= 4 w= {len(matrix)} nsites= {nsites} E= 0\n"
        )
        for row in matrix:
            f.write(" ".join(f"{v:.6f}" for v in row) + "\n")


def sequences_to_pwm(
    sequences: list[str],
    *,
    weights: list[float] | None = None,
    pseudocount: float = 0.01,
) -> list[list[float]]:
    if not sequences:
        raise ValueError("sequences_to_pwm requires at least one sequence")
    width = len(sequences[0])
    if width == 0:
        raise ValueError("sequences_to_pwm requires non-empty sequences")
    if any(len(s) != width for s in sequences):
        raise ValueError("sequences_to_pwm requires all sequences to have the same length")
    if weights is not None and len(weights) != len(sequences):
        raise ValueError("weights length must match sequences length")

    matrix: list[list[float]] = []
    for pos in range(width):
        counts = {b: float(pseudocount) for b in _BASES}
        for i, seq in enumerate(sequences):
            base = seq[pos].upper()
            if base == "U":
                base = "T"
            if base not in counts:
                continue
            w = float(weights[i]) if weights is not None else 1.0
            counts[base] += w
        total = sum(counts.values())
        matrix.append([counts[b] / total for b in _BASES])
    return matrix


def pwm_to_iupac(matrix: list[list[float]], *, min_prob: float = 0.2) -> str:
    if not matrix:
        return ""
    out: list[str] = []
    for row in matrix:
        if len(row) != 4:
            raise ValueError("pwm_to_iupac expects rows of length 4 (A,C,G,T)")
        bases = {b for b, p in zip(_BASES, row) if p >= min_prob}
        if not bases:
            bases = {_BASES[max(range(4), key=lambda i: row[i])]}
        out.append(_BASESET_TO_IUPAC.get(frozenset(bases), "N"))
    return "".join(out)


def is_palindromic_iupac(seq: str) -> bool:
    if not seq:
        return False
    if len(seq) == 1:
        return True

    bases = [IUPAC_TO_BASES.get(ch, IUPAC_TO_BASES["N"]) for ch in seq.upper()]
    for i in range(len(bases)):
        left = bases[i]
        right = bases[len(bases) - 1 - i]
        if left != _complement_bases(right):
            return False
    return True


def classify_iupac_motif(seq: str) -> str:
    norm = normalize_iupac(seq)
    if not norm:
        return ""
    if re.search(r"[^N]N{2,}[^N]", norm):
        return "bipartite"
    if is_palindromic_iupac(norm):
        return "palindromic"
    return "non_palindromic"


def infer_mod_position(seq: str, methylation: str) -> int | None:
    norm = normalize_iupac(seq)
    labels = methylation_labels(methylation)
    if not norm or len(labels) != 1:
        return None

    label = next(iter(labels))
    target_base = "A" if label == "m6A" else "C"
    matching_positions = [
        idx + 1 for idx, sym in enumerate(norm) if target_base in IUPAC_TO_BASES.get(sym, IUPAC_TO_BASES["N"])
    ]
    if len(matching_positions) != 1:
        return None
    return matching_positions[0]


def _iupac_mismatch_count_oriented(
    seq_a: str,
    seq_b: str,
    *,
    max_spacer_delta: int,
) -> int | None:
    if len(seq_a) == len(seq_b):
        return _iupac_mismatch_count_equal_width(seq_a, seq_b)
    return _iupac_mismatch_count_bipartite(
        seq_a,
        seq_b,
        max_spacer_delta=max_spacer_delta,
    )


def _iupac_mismatch_count_equal_width(seq_a: str, seq_b: str) -> int:
    mismatches = 0
    for sym_a, sym_b in zip(seq_a, seq_b):
        bases_a = IUPAC_TO_BASES.get(sym_a, IUPAC_TO_BASES["N"])
        bases_b = IUPAC_TO_BASES.get(sym_b, IUPAC_TO_BASES["N"])
        if not bases_a & bases_b:
            mismatches += 1
    return mismatches


def _iupac_mismatch_count_bipartite(
    seq_a: str,
    seq_b: str,
    *,
    max_spacer_delta: int,
) -> int | None:
    parsed_a = _split_bipartite_n_run(seq_a)
    parsed_b = _split_bipartite_n_run(seq_b)
    if parsed_a is None or parsed_b is None:
        return None
    left_a, spacer_a, right_a = parsed_a
    left_b, spacer_b, right_b = parsed_b
    if abs(spacer_a - spacer_b) > max_spacer_delta:
        return None
    if len(left_a) != len(left_b) or len(right_a) != len(right_b):
        return None
    return _iupac_mismatch_count_equal_width(left_a, left_b) + _iupac_mismatch_count_equal_width(
        right_a,
        right_b,
    )


def _split_bipartite_n_run(seq: str) -> tuple[str, int, str] | None:
    match = re.fullmatch(r"([^N]+)(N{2,})([^N]+)", seq)
    if match is None:
        return None
    return match.group(1), len(match.group(2)), match.group(3)


def _complement_bases(bases: set[str]) -> set[str]:
    return {_COMPLEMENT.get(b, "N") for b in bases}
