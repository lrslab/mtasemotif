from __future__ import annotations

import re
from typing import Optional


_LABEL_ORDER = ("m5C", "m6A", "m4C")
_PAREN_LABELS = {
    "4": "m4C",
    "5": "m5C",
    "6": "m6A",
}
_TEXT_PATTERNS: tuple[tuple[str, tuple[str, ...]], ...] = (
    ("m5C", ("M5C", "5MC", "5-METHYLCYTOSINE", "5 METHYLCYTOSINE")),
    ("m4C", ("M4C", "4MC", "N4-METHYLCYTOSINE", "N4 METHYLCYTOSINE")),
    ("m6A", ("M6A", "6MA", "N6-METHYLADENINE", "N6 METHYLADENINE")),
)


def methylation_labels(value: str) -> set[str]:
    text = value.strip()
    if not text:
        return set()

    upper = text.upper()
    labels: set[str] = set()
    for label, tokens in _TEXT_PATTERNS:
        if any(token in upper for token in tokens):
            labels.add(label)

    for digit in re.findall(r"\((\d)\)", upper):
        label = _PAREN_LABELS.get(digit)
        if label is not None:
            labels.add(label)

    return labels


def normalize_methylation(value: str) -> str:
    text = value.strip()
    if not text:
        return ""

    labels = methylation_labels(text)
    if not labels:
        return text
    return "/".join(label for label in _LABEL_ORDER if label in labels)


def methylation_position(value: str, *, motif_length: Optional[int] = None) -> Optional[int]:
    """Return a unique 1-based modified-base position from REBASE notation.

    Examples include ``2(6)`` for the second base carrying m6A and ``2(5)``
    for m5C. Unknown positions such as ``?(6)`` and records containing more
    than one distinct numeric position intentionally remain unresolved.
    """

    positions = {
        int(position)
        for position, _modification in re.findall(r"(\d+|\?)\s*\(([456])\)", value)
        if position != "?"
    }
    if len(positions) != 1:
        return None
    position = next(iter(positions))
    if position <= 0 or (motif_length is not None and position > motif_length):
        return None
    return position
