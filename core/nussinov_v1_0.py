"""Nussinov RNA secondary-structure prediction (owner: M2).

N[i][j] = maximum number of non-crossing base pairs in seq[i..j] (0-based).
Time O(n^3), space O(n^2).
"""
from .models import Result, Step

_WATSON_CRICK = {("A", "U"), ("U", "A"), ("G", "C"), ("C", "G")}
_WOBBLE = {("G", "U"), ("U", "G")}


def can_pair(a: str, b: str, allow_wobble: bool = True) -> bool:
    """True if bases a and b may pair (G-U only when allow_wobble)."""
    if (a, b) in _WATSON_CRICK:
        return True
    return allow_wobble and (a, b) in _WOBBLE


def fill_table(seq: str, min_loop: int = 3,
               allow_wobble: bool = True) -> list[list[int]]:
    """Fill the DP table bottom-up by increasing interval length.

    Base case: N[i][j] = 0 when j - i <= min_loop.
    Each of the ~n^2/2 cells scans up to n split points -> O(n^3) time;
    the n x n table needs O(n^2) space.
    """
    n = len(seq)
    table = [[0] * n for _ in range(n)]
    for length in range(min_loop + 1, n):          # L = j - i
        for i in range(n - length):
            j = i + length
            best = max(table[i + 1][j], table[i][j - 1])   # i or j unpaired
            if can_pair(seq[i], seq[j], allow_wobble):     # i pairs with j
                best = max(best, table[i + 1][j - 1] + 1)
            for k in range(i + 1, j):                      # bifurcation
                best = max(best, table[i][k] + table[k + 1][j])
            table[i][j] = best
    return table


def traceback(seq: str, table: list[list[int]], min_loop: int = 3,
              allow_wobble: bool = True) -> tuple[list[tuple[int, int]], list[Step]]:
    """Iterative backtracking. Tie-break: skip i, skip j, pair, split (smallest k)."""
    n = len(seq)
    pairs: list[tuple[int, int]] = []
    steps: list[Step] = []
    stack = [(0, n - 1)]
    while stack:
        i, j = stack.pop()
        if j - i <= min_loop or table[i][j] == 0:
            steps.append(Step(i, j, "stop",
                              text=f"({i},{j}): nothing more to pair here, stop."))
            continue
        v = table[i][j]
        if v == table[i + 1][j]:
            steps.append(Step(i, j, "skip_i",
                              text=f"({i},{j}): N={v}; base {i} is unpaired, go to ({i+1},{j})."))
            stack.append((i + 1, j))
        elif v == table[i][j - 1]:
            steps.append(Step(i, j, "skip_j",
                              text=f"({i},{j}): N={v}; base {j} is unpaired, go to ({i},{j-1})."))
            stack.append((i, j - 1))
        elif can_pair(seq[i], seq[j], allow_wobble) and v == table[i + 1][j - 1] + 1:
            pairs.append((i, j))
            steps.append(Step(i, j, "pair",
                              text=f"({i},{j}): {seq[i]}({i}) pairs with {seq[j]}({j}); record pair, go to ({i+1},{j-1})."))
            stack.append((i + 1, j - 1))
        else:
            k = next(k for k in range(i + 1, j)
                     if table[i][k] + table[k + 1][j] == v)
            steps.append(Step(i, j, "split", k=k,
                              text=f"({i},{j}): N={v}; split at k={k} into ({i},{k}) and ({k+1},{j})."))
            stack.append((k + 1, j))   # pushed first -> processed after the left part
            stack.append((i, k))
    return sorted(pairs), steps


def to_dot_bracket(n: int, pairs: list[tuple[int, int]]) -> str:
    """Dot-bracket string of length n: '(' at i, ')' at j, '.' elsewhere."""
    s = ["."] * n
    for i, j in pairs:
        s[i], s[j] = "(", ")"
    return "".join(s)


def solve(seq: str, min_loop: int = 3, allow_wobble: bool = True) -> Result:
    """The only function other modules call. Assumes clean A/C/G/U input."""
    table = fill_table(seq, min_loop, allow_wobble)
    pairs, steps = traceback(seq, table, min_loop, allow_wobble)
    return Result(seq=seq, min_loop=min_loop, allow_wobble=allow_wobble,
                  table=table, pairs=pairs,
                  dot_bracket=to_dot_bracket(len(seq), pairs),
                  max_pairs=table[0][len(seq) - 1], steps=steps)
