# RNA Secondary Structure Prediction (Nussinov, Dynamic Programming)

SBEG 207 - Project 2: Dynamic Programming in Biomedical Applications

Predicts the maximum number of base pairs of an RNA sequence with the Nussinov
algorithm (interval dynamic programming) and outputs the fold in dot-bracket notation.

## Work Division

| Role | Responsibilities | Owns (files) |
|------|------------------|--------------|
| Team Lead, Repo and Integrator | Repository, interface contract, command-line program, README, integration, final submission | `main.py`, `README.md`, `requirements.txt`, `CONTRACT.md`, `core/models.py` |
| DP Core Engineer | Nussinov algorithm: table filling, traceback, step log, dot-bracket output | `core/nussinov.py` |
| Validation, Testing and Experiments | Input cleaning, brute-force checker, test cases, parameter and runtime experiments | `core/validation.py`, `tests/`, `experiments/` |
| GUI and Visualization | Interactive GUI, DP table heatmap, backtracking animation, arc diagram, demo video | `gui/` |
| Biology, Real Data and References | Real RNA sequences with accessions, hand-check of tests, notation and references quality pass | `data/` |

Report and presentation are written and delivered by all five members
(each member writes their own sections and presents their own slides).

## Team

| Member | Role | Name |
|--------|------|------|
| M1 | Team Lead, Repo Owner and Integrator | (fill in) |
| M2 | DP Core Engineer | (fill in) |
| M3 | Validation, Testing and Experiments | (fill in) |
| M4 | GUI and Visualization Engineer | (fill in) |
| M5 | Biology, Real Data and References Lead | (fill in) |

## Requirements
Python 3.10+ and: `pip install -r requirements.txt`

## How to run
Run all commands from the project root folder.

**Command line** (prints the DP table, backtracking steps, pairs and dot-bracket):

    python main.py --seq GGGAAAUCC
    python main.py --seq GGGAAAUCC --no-wobble          # G-U pairs not allowed
    python main.py --seq GCGCGCGCGC --min-loop 0        # change minimum hairpin loop
    python main.py --file data/sequences/hsa_mir21_hairpin.fasta
    python main.py --file tests/test_cases.json         # several test cases at once

| Option | Meaning |
|--------|---------|
| `--seq SEQ` | RNA sequence typed on the command line |
| `--file PATH` | FASTA file (several records allowed), JSON test-case file, or text file with one sequence per line |
| `--min-loop N` | minimum number of unpaired bases in a hairpin loop (default 3) |
| `--no-wobble` | do not allow G-U (wobble) pairs |
| `--no-table`, `--show-table` | hide the DP table / print it even when n > 40 |
| `--no-steps` | hide the backtracking steps |
| `--gui` | open the graphical interface |

Lowercase letters, spaces and line breaks are cleaned automatically; T is converted to U with a warning.
Invalid input (empty, illegal characters, longer than 500) gives a clear message and no traceback.

**Example output** for `python main.py --seq GGGAAAUCC`: 3 base pairs, `(((...)))`.

**Graphical interface:**

    python main.py --gui

**Tests:**

    pytest

**Experiments** (parameter comparison and runtime; results are saved in `experiments/results/`):

    python experiments/run_experiments.py

## Folder map
- `main.py`      command-line program
- `core/`        algorithm, validation, data classes
- `gui/`         Tkinter + matplotlib GUI
- `tests/`       pytest tests and brute-force checker
- `data/`        real RNA sequences (FASTA)
- `experiments/` parameter and runtime experiments
- `docs/`        report, slides, figures
- `tools/`       development helper (mock solver used by `--mock`)
