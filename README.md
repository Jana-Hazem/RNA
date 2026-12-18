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

## Requirements
Python 3.10+ and: `pip install -r requirements.txt`

## How to run
Coming soon (CLI, GUI, tests, experiments).

## Folder map
- `core/`        algorithm, validation, data classes
- `gui/`         Tkinter + matplotlib GUI
- `tests/`       pytest tests and brute-force checker
- `data/`        real RNA sequences (FASTA)
- `experiments/` parameter and runtime experiments
- `docs/`        report, slides, figures
