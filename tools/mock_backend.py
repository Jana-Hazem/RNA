"""TEMPORARY stand-in for core/nussinov.py and core/validation.py. Owner: M1.

Used only through `python main.py --mock ...` so the command-line program can be
tested before M2 (nussinov.py) and M3 (validation.py) have merged their code.
It follows CONTRACT.md exactly (same names, same Result object, same tie-break).

It is also a handy cross-check: once the real solver exists, run both and
compare max_pairs. Delete this folder, or keep it as a dev tool, before submitting.
"""
from core.models import Result, Step

MAX_LEN = 500


class InvalidSequenceError(ValueError):
    """Raised for input that cannot be folded (mock version)."""


def clean_sequence(raw, max_len=MAX_LEN):
    """Mock of validation.clean_sequence: returns (seq, warnings)."""
    warnings = []
    seq = "".join(raw.split()).upper()
    if not seq:
        raise InvalidSequenceError("empty sequence")
    if "T" in seq:
        seq = seq.replace("T", "U")
        warnings.append("T was converted to U (DNA letters found)")
    bad = sorted({c for c in seq if c not in "ACGU"})
    if bad:
        raise InvalidSequenceError(f"illegal character(s): {', '.join(bad)}")
    if len(seq) > max_len:
        raise InvalidSequenceError(f"sequence too long ({len(seq)} > {max_len})")
    return seq, warnings


def parse_fasta(text):
    """Mock of validation.parse_fasta: returns [(name, seq), ...]."""
    records, name, parts = [], None, []
    for line in text.splitlines():
        line = line.strip()
        if line.startswith(">"):
            if name is not None:
                records.append((name, "".join(parts)))
            name, parts = line[1:].strip() or "unnamed", []
        elif line and name is not None:
            parts.append(line)
    if name is not None:
        records.append((name, "".join(parts)))
    return records


def can_pair(a, b, allow_wobble=True):
    pair = {a, b}
    if pair == {"A", "U"} or pair == {"G", "C"}:
        return True
    return allow_wobble and pair == {"G", "U"}


def fill_table(seq, min_loop=3, allow_wobble=True):
    n = len(seq)
    table = [[0] * n for _ in range(n)]
    for length in range(min_loop + 1, n):
        for i in range(n - length):
            j = i + length
            best = max(table[i + 1][j], table[i][j - 1])
            if can_pair(seq[i], seq[j], allow_wobble):
                best = max(best, table[i + 1][j - 1] + 1)
            for k in range(i + 1, j):
                best = max(best, table[i][k] + table[k + 1][j])
            table[i][j] = best
    return table


def traceback(seq, table, min_loop=3, allow_wobble=True):
    pairs, steps = [], []
    stack = [(0, len(seq) - 1)]
    while stack:
        i, j = stack.pop()
        if j - i <= min_loop:
            steps.append(Step(i, j, "stop", None,
                              f"({i},{j}): interval too short for a pair, stop"))
            continue
        n_ij = table[i][j]
        if table[i + 1][j] == n_ij:
            steps.append(Step(i, j, "skip_i", None,
                              f"({i},{j}): N={n_ij}, base {i} stays unpaired"))
            stack.append((i + 1, j))
        elif table[i][j - 1] == n_ij:
            steps.append(Step(i, j, "skip_j", None,
                              f"({i},{j}): N={n_ij}, base {j} stays unpaired"))
            stack.append((i, j - 1))
        elif can_pair(seq[i], seq[j], allow_wobble) and table[i + 1][j - 1] + 1 == n_ij:
            steps.append(Step(i, j, "pair", None,
                              f"({i},{j}): {seq[i]}({i}) pairs with {seq[j]}({j})"))
            pairs.append((i, j))
            stack.append((i + 1, j - 1))
        else:
            for k in range(i + 1, j):
                if table[i][k] + table[k + 1][j] == n_ij:
                    steps.append(Step(i, j, "split", k,
                                      f"({i},{j}): N={n_ij}, split at k={k}"))
                    stack.append((k + 1, j))
                    stack.append((i, k))  # left part is processed first
                    break
    return sorted(pairs), steps


def to_dot_bracket(n, pairs):
    chars = ["."] * n
    for i, j in pairs:
        chars[i], chars[j] = "(", ")"
    return "".join(chars)


def solve(seq, min_loop=3, allow_wobble=True):
    table = fill_table(seq, min_loop, allow_wobble)
    pairs, steps = traceback(seq, table, min_loop, allow_wobble)
    return Result(seq=seq, min_loop=min_loop, allow_wobble=allow_wobble,
                  table=table, pairs=pairs,
                  dot_bracket=to_dot_bracket(len(seq), pairs),
                  max_pairs=table[0][len(seq) - 1], steps=steps)
