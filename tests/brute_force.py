"""Independent reference solvers and a structure checker (owner: M3).

Written WITHOUT using core/nussinov.py on purpose, so that a bug in M2's code
cannot be repeated here.  Two different methods are provided:

* max_pairs_memo       - alternative recurrence: position i is unpaired, OR it
                         pairs with some k (different decomposition from the
                         interval-split recurrence used in nussinov.py).
* max_pairs_exhaustive - tries every set of non-crossing legal pairs
                         (only for very short sequences, n <= 12).

is_valid_structure() checks any returned list of pairs against the rules.
"""
from __future__ import annotations

from functools import lru_cache
from typing import Iterable

_WC = {("A", "U"), ("U", "A"), ("G", "C"), ("C", "G")}
_WOBBLE = {("G", "U"), ("U", "G")}


def legal_pair(a: str, b: str, allow_wobble: bool) -> bool:
    return (a, b) in _WC or (allow_wobble and (a, b) in _WOBBLE)


def max_pairs_memo(seq: str, min_loop: int = 3, allow_wobble: bool = True) -> int:
    """Max number of non-crossing legal pairs, via 'first base pairs with k'."""
    n = len(seq)

    @lru_cache(maxsize=None)
    def best(i: int, j: int) -> int:
        if j - i <= 0:                      # 0 or 1 base: nothing to pair
            return 0
        result = best(i + 1, j)             # base i stays unpaired
        for k in range(i + min_loop + 1, j + 1):   # base i pairs with k
            if legal_pair(seq[i], seq[k], allow_wobble):
                inside = best(i + 1, k - 1)
                right = best(k + 1, j)
                result = max(result, 1 + inside + right)
        return result

    return best(0, n - 1) if n else 0


def max_pairs_exhaustive(seq: str, min_loop: int = 3, allow_wobble: bool = True) -> int:
    """Try every set of legal pairs that is non-crossing and uses each base once."""
    n = len(seq)
    if n > 12:
        raise ValueError("max_pairs_exhaustive is only meant for n <= 12")
    cands = [(i, j) for i in range(n) for j in range(i + min_loop + 1, n)
             if legal_pair(seq[i], seq[j], allow_wobble)]
    best = 0

    def compatible(p, q) -> bool:
        (i, j), (k, l) = p, q
        if len({i, j, k, l}) < 4:           # a base can be used only once
            return False
        crossing = (i < k < j < l) or (k < i < l < j)
        return not crossing

    def dfs(idx: int, chosen: list) -> None:
        nonlocal best
        best = max(best, len(chosen))
        if len(chosen) + (len(cands) - idx) <= best:
            return
        for t in range(idx, len(cands)):
            if all(compatible(cands[t], c) for c in chosen):
                chosen.append(cands[t])
                dfs(t + 1, chosen)
                chosen.pop()

    dfs(0, [])
    return best


def is_valid_structure(seq: str, pairs: Iterable[tuple[int, int]],
                       min_loop: int = 3, allow_wobble: bool = True) -> tuple[bool, str]:
    """Return (ok, reason).  Checks range, order, loop length, pair type,
    each base used at most once, and no crossing pairs."""
    pairs = list(pairs)
    used: set[int] = set()
    for i, j in pairs:
        if not (0 <= i < j < len(seq)):
            return False, f"pair {(i, j)} out of range or not i<j"
        if j - i <= min_loop:
            return False, f"pair {(i, j)} violates min_loop={min_loop}"
        if not legal_pair(seq[i], seq[j], allow_wobble):
            return False, f"pair {(i, j)} = {seq[i]}-{seq[j]} is not allowed"
        if i in used or j in used:
            return False, f"base reused in pair {(i, j)}"
        used.update((i, j))
    for a in range(len(pairs)):
        for b in range(a + 1, len(pairs)):
            (i, j), (k, l) = sorted(pairs[a]), sorted(pairs[b])
            if i < k < j < l or k < i < l < j:
                return False, f"pairs {pairs[a]} and {pairs[b]} cross"
    return True, "ok"
