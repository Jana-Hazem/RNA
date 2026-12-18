"""Shared data classes (frozen contract). Owner: M1."""
from dataclasses import dataclass, field


@dataclass(frozen=True)
class Step:
    """One backtracking move on interval seq[i..j] (0-based)."""
    i: int
    j: int
    action: str            # 'skip_i' | 'skip_j' | 'pair' | 'split' | 'stop'
    k: int | None = None   # split point, only for 'split'
    text: str = ""         # human-readable explanation


@dataclass
class Result:
    """Everything solve() returns."""
    seq: str                           # cleaned sequence, A C G U only
    min_loop: int
    allow_wobble: bool
    table: list[list[int]]             # n x n, table[i][j] = max pairs in seq[i..j]
    pairs: list[tuple[int, int]]       # (i, j), i < j, sorted
    dot_bracket: str                   # len == len(seq)
    max_pairs: int                     # == table[0][n-1] == len(pairs)
    steps: list[Step] = field(default_factory=list)
