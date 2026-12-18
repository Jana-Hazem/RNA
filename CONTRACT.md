# Interface Contract (frozen Fri 18/12, 10 pm)

Everyone codes against this file, not against another member's work in progress.
Changes after the freeze need a GitHub Issue labelled `contract-change`, approved by
M1 + the file owner + every consumer. No changes after Sat 19/12, 9 pm.

## core/models.py (owner M1) - see the file for Step and Result

## core/validation.py (owner M3)
    class InvalidSequenceError(ValueError): ...
    def clean_sequence(raw: str, max_len: int = 500) -> tuple[str, list[str]]   # (seq, warnings)
    def parse_fasta(text: str) -> list[tuple[str, str]]                          # (name, seq)

## core/nussinov.py (owner M2)
    def can_pair(a: str, b: str, allow_wobble: bool = True) -> bool
    def fill_table(seq, min_loop=3, allow_wobble=True) -> list[list[int]]
    def traceback(seq, table, min_loop=3, allow_wobble=True) -> tuple[list[tuple[int,int]], list[Step]]
    def to_dot_bracket(n: int, pairs: list[tuple[int,int]]) -> str
    def solve(seq, min_loop=3, allow_wobble=True) -> Result    # the ONLY function others call

## Conventions
- Indexing is always 0-based. A pair (i, j) always has i < j.
- A pair is legal only if j - i > min_loop and can_pair is true.
- Pairs: A-U, G-C always; G-U only if allow_wobble.
- Input to core is already clean: uppercase A, C, G, U and 1 <= n <= 500.
  M3 validates before calling; M2 does not re-validate. Empty input is an error in validation.
- Traceback tie-break order (so every run gives the same structure):
  1) skip i, 2) skip j, 3) pair i with j, 4) split at the smallest k.
- Several optimal folds can exist: tests compare max_pairs and validity, and compare
  the exact dot-bracket only for cases marked unique.
- Naming: snake_case for functions and variables, CamelCase for classes, UPPER_CASE for constants.
- Docstring on every public function. No print() inside core/ (only main.py and the GUI print or draw).
- Dependencies: standard library + matplotlib, numpy, pytest only. Anything else needs M1's approval.

## Recurrence (reference, 0-based)
    N[i][j] = 0                                   if j - i <= min_loop
    N[i][j] = max( N[i+1][j],                     # i unpaired
                   N[i][j-1],                     # j unpaired
                   N[i+1][j-1] + 1,               # i pairs with j (only if can_pair and j - i > min_loop)
                   max over i<k<j of N[i][k] + N[k+1][j] )   # split
    Fill by increasing interval length. Answer: N[0][n-1]. Time O(n^3), space O(n^2).

## Git rules
- One owner per file. Only the owner edits it. Need a change elsewhere? Open an Issue and tag the owner.
- Never commit to main. Use branches: feature/m2-traceback, feature/m4-heatmap, etc. Open a pull request.
- Pull before you start, push before you stop. Commit messages like: [M2] implement traceback tie-break.
- Never force-push. Bugs go in Issues: sequence, parameters, expected, actual.
- Daily status in the group chat: Done / Next / Blocked.
