"""Input validation and cleaning for RNA sequences.

Owner: M3.  Used by main.py, the GUI and the tests.  The core algorithm
(core/nussinov.py) assumes its input already went through clean_sequence().
"""
from __future__ import annotations

import re

MAX_LEN = 500
VALID_LETTERS = frozenset("ACGU")


class InvalidSequenceError(ValueError):
    """Raised when an input cannot be turned into a valid RNA sequence."""


def clean_sequence(raw: str, max_len: int = MAX_LEN) -> tuple[str, list[str]]:
    """Return (clean_rna_sequence, warnings) or raise InvalidSequenceError.

    Steps: remove all whitespace/newlines, upper-case, convert DNA's T to U
    (with a warning), then reject empty input, illegal letters and
    sequences longer than ``max_len``.
    """
    if not isinstance(raw, str):
        raise InvalidSequenceError(
            f"Sequence must be text, got {type(raw).__name__}.")

    warnings: list[str] = []
    seq = re.sub(r"\s+", "", raw).upper()

    if not seq:
        raise InvalidSequenceError(
            "Sequence is empty. Enter at least one nucleotide (A, C, G, U).")

    if "T" in seq:
        if "U" in seq:
            raise InvalidSequenceError(
                "Sequence contains both T and U. It must be DNA or RNA, not a mix.")
        seq = seq.replace("T", "U")
        warnings.append("DNA letters detected: every T was converted to U.")

    bad_positions = [i + 1 for i, c in enumerate(seq) if c not in VALID_LETTERS]
    if bad_positions:
        bad_letters = sorted({seq[p - 1] for p in bad_positions})
        shown = ", ".join(str(p) for p in bad_positions[:5])
        more = "..." if len(bad_positions) > 5 else ""
        hint = (" Looks like a FASTA file: use parse_fasta()."
                if raw.lstrip().startswith(">") else "")
        raise InvalidSequenceError(
            f"Invalid character(s) {bad_letters} at position(s) {shown}{more}. "
            f"Allowed letters: A, C, G, U (T is converted to U).{hint}")

    if len(seq) > max_len:
        raise InvalidSequenceError(
            f"Sequence is too long ({len(seq)} nucleotides). Maximum is {max_len}.")

    return seq, warnings


def parse_fasta(text: str, max_len: int = MAX_LEN) -> list[tuple[str, str]]:
    """Parse FASTA text into [(name, clean_sequence), ...].

    A text with no '>' header is treated as one record called 'sequence'.
    Blank lines and ';' comment lines are ignored.  An invalid record raises
    InvalidSequenceError that names the record.
    """
    if not isinstance(text, str):
        raise InvalidSequenceError(
            f"FASTA input must be text, got {type(text).__name__}.")

    raw_records: list[tuple[str, list[str]]] = []
    for line in text.splitlines():
        line = line.strip()
        if not line or line.startswith(";"):
            continue
        if line.startswith(">"):
            name = line[1:].strip() or f"record_{len(raw_records) + 1}"
            raw_records.append((name, []))
        else:
            if not raw_records:
                raw_records.append(("sequence", []))
            raw_records[-1][1].append(line)

    if not raw_records:
        raise InvalidSequenceError("No sequence found in the FASTA text.")

    records: list[tuple[str, str]] = []
    for name, chunks in raw_records:
        try:
            seq, _warnings = clean_sequence("".join(chunks), max_len)
        except InvalidSequenceError as err:
            raise InvalidSequenceError(f"Record '{name}': {err}") from None
        records.append((name, seq))
    return records
