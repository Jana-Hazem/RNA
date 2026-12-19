"""Hard-coded Result (hand example GGGAAAUCC) so the GUI works before M2's solve() is ready."""
from core.models import Result, Step

SEQ = "GGGAAAUCC"

# upper triangle of the hand-example table (rows i = 0..8, columns j = i..8)
_ROWS = [
    [0, 0, 0, 0, 0, 0, 1, 2, 3],
    [0, 0, 0, 0, 0, 1, 2, 2],
    [0, 0, 0, 0, 1, 1, 1],
    [0, 0, 0, 0, 0, 0],
    [0, 0, 0, 0, 0],
    [0, 0, 0, 0],
    [0, 0, 0],
    [0, 0],
    [0],
]


def solve(seq=SEQ, min_loop=3, allow_wobble=True):
    """Mock solve(): ignores the input and always returns the hand example."""
    n = len(SEQ)
    table = [[0] * n for _ in range(n)]
    for i, row in enumerate(_ROWS):
        for k, v in enumerate(row):
            table[i][i + k] = v
    steps = [
        Step(0, 8, "pair", None, "G(0) pairs with C(8): 2 + 1 = 3"),
        Step(1, 7, "pair", None, "G(1) pairs with C(7): 1 + 1 = 2"),
        Step(2, 6, "pair", None, "G(2) pairs with U(6) (wobble): 0 + 1 = 1"),
        Step(3, 5, "stop", None, "length not above min_loop, stop"),
    ]
    return Result(SEQ, min_loop, allow_wobble, table,
                  [(0, 8), (1, 7), (2, 6)], "(((...)))", 3, steps)
