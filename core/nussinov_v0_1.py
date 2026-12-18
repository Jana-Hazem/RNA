# nussinov.py v0.1 (M2): fill_table + traceback + dot-bracket, no step log yet.
from .models import Result


def can_pair(a, b, allow_wobble=True):
    if (a, b) in {("A", "U"), ("U", "A"), ("G", "C"), ("C", "G")}:
        return True
    return allow_wobble and (a, b) in {("G", "U"), ("U", "G")}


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
    pairs, stack = [], [(0, len(seq) - 1)]
    while stack:
        i, j = stack.pop()
        if j - i <= min_loop or table[i][j] == 0:
            continue
        v = table[i][j]
        if v == table[i + 1][j]:
            stack.append((i + 1, j))
        elif v == table[i][j - 1]:
            stack.append((i, j - 1))
        elif can_pair(seq[i], seq[j], allow_wobble) and v == table[i + 1][j - 1] + 1:
            pairs.append((i, j))
            stack.append((i + 1, j - 1))
        else:
            k = next(k for k in range(i + 1, j) if table[i][k] + table[k + 1][j] == v)
            stack.append((k + 1, j))
            stack.append((i, k))
    return sorted(pairs), []          # step log comes in v1.0


def to_dot_bracket(n, pairs):
    s = ["."] * n
    for i, j in pairs:
        s[i], s[j] = "(", ")"
    return "".join(s)


def solve(seq, min_loop=3, allow_wobble=True):
    table = fill_table(seq, min_loop, allow_wobble)
    pairs, steps = traceback(seq, table, min_loop, allow_wobble)
    return Result(seq, min_loop, allow_wobble, table, pairs,
                  to_dot_bracket(len(seq), pairs), table[0][len(seq) - 1], steps)
