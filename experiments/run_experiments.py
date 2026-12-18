"""Experiments for the report (owner: M3).   Run from the repo root:

    python experiments/run_experiments.py            # full run
    python experiments/run_experiments.py --quick    # small sizes, 1 repeat

Produces in experiments/results/:
    parameter_comparison.csv / .png   max pairs for min_loop x wobble settings
    runtime.csv / runtime_vs_n.png    runtime against n, with the n^3 check
"""
from __future__ import annotations

import argparse
import csv
import random
import statistics
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

import matplotlib                                   # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt                     # noqa: E402
import numpy as np                                  # noqa: E402

from core.nussinov import solve                     # noqa: E402
from core.validation import parse_fasta             # noqa: E402

BUILTIN = {
    "T1_hairpin": "GGGAAAUCC",
    "T2_perfect_stem": "GGGGAAAACCCC",
    "T3_two_hairpins": "GGGGAAACCCCAGGGAAACCC",
    "T6_GC_repeat": "GCGCGCGCGC",
}
MIN_LOOPS = (0, 3, 4)
WOBBLES = (True, False)


def random_rna(n: int, rng: random.Random) -> str:
    return "".join(rng.choice("ACGU") for _ in range(n))


def load_sequences(data_dir: Path) -> dict[str, str]:
    seqs = dict(BUILTIN)
    for f in sorted(data_dir.glob("*.fasta")):
        for name, seq in parse_fasta(f.read_text()):
            seqs[f"{f.stem}:{name[:28]}"] = seq
    seqs["random_60_seed1"] = random_rna(60, random.Random(1))
    return seqs


def parameter_comparison(seqs: dict[str, str], out: Path) -> None:
    rows = []
    for name, seq in seqs.items():
        for ml in MIN_LOOPS:
            for wob in WOBBLES:
                res = solve(seq, ml, wob)
                rows.append({"sequence": name, "length": len(seq), "min_loop": ml,
                             "allow_wobble": wob, "max_pairs": res.max_pairs,
                             "dot_bracket": res.dot_bracket if len(seq) <= 60 else ""})
    with open(out / "parameter_comparison.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

    # printed table for the report
    configs = [(ml, wob) for ml in MIN_LOOPS for wob in WOBBLES]
    header = f"{'sequence':34s} {'n':>4s} " + " ".join(f"ml{ml}{'+W' if wob else '  '}" for ml, wob in configs)
    print("\nMax base pairs per setting (ml = min_loop, +W = wobble pairs allowed)")
    print(header)
    for name, seq in seqs.items():
        vals = [next(r["max_pairs"] for r in rows if r["sequence"] == name and r["min_loop"] == ml
                     and r["allow_wobble"] == wob) for ml, wob in configs]
        print(f"{name:34s} {len(seq):4d} " + " ".join(f"{v:6d}" for v in vals))

    # grouped bar chart
    names = list(seqs)
    x = np.arange(len(names))
    width = 0.8 / len(configs)
    fig, ax = plt.subplots(figsize=(max(7, 1.1 * len(names)), 4.2))
    for k, (ml, wob) in enumerate(configs):
        vals = [next(r["max_pairs"] for r in rows if r["sequence"] == nm and r["min_loop"] == ml
                     and r["allow_wobble"] == wob) for nm in names]
        ax.bar(x + k * width, vals, width, label=f"min_loop={ml}, wobble={'on' if wob else 'off'}")
    ax.set_xticks(x + 0.4 - width / 2)
    ax.set_xticklabels([n.split(":")[-1][:16] for n in names], rotation=35, ha="right", fontsize=8)
    ax.set_ylabel("maximum base pairs")
    ax.set_title("Effect of min_loop and G-U wobble pairs")
    ax.legend(fontsize=7, ncol=2)
    fig.tight_layout()
    fig.savefig(out / "parameter_comparison.png", dpi=200)
    plt.close(fig)


def runtime_experiment(sizes: list[int], repeats: int, out: Path) -> None:
    rng = random.Random(42)
    rows = []
    for n in sizes:
        seq = random_rna(n, rng)
        times = []
        for _ in range(repeats):
            t0 = time.perf_counter()
            solve(seq, 3, True)
            times.append(time.perf_counter() - t0)
        rows.append({"n": n, "seconds_median": statistics.median(times),
                     "seconds_min": min(times), "repeats": repeats})
        print(f"n={n:4d}  median {rows[-1]['seconds_median']:.4f} s")
    with open(out / "runtime.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

    n_arr = np.array([r["n"] for r in rows], dtype=float)
    t_arr = np.array([r["seconds_median"] for r in rows])
    slope, _ = np.polyfit(np.log(n_arr), np.log(t_arr), 1)
    c = float(np.median(t_arr / n_arr ** 3))
    print(f"\nLog-log slope of runtime vs n: {slope:.2f}  (about 3 means O(n^3))")

    fig, (a1, a2) = plt.subplots(1, 2, figsize=(9, 3.8))
    a1.plot(n_arr, t_arr, "o-", label="measured")
    grid = np.linspace(n_arr.min(), n_arr.max(), 100)
    a1.plot(grid, c * grid ** 3, "--", label="c * n^3 (fitted c)")
    a1.set_xlabel("sequence length n")
    a1.set_ylabel("time (s)")
    a1.set_title("Runtime vs n")
    a1.legend()
    a2.plot(n_arr, t_arr / n_arr ** 3, "o-")
    a2.set_xlabel("sequence length n")
    a2.set_ylabel("time / n^3 (s)")
    a2.set_title(f"Normalised runtime (log-log slope = {slope:.2f})")
    a2.set_ylim(bottom=0)
    fig.tight_layout()
    fig.savefig(out / "runtime_vs_n.png", dpi=200)
    plt.close(fig)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    ap.add_argument("--data-dir", default=str(ROOT / "data" / "sequences"))
    ap.add_argument("--out-dir", default=str(ROOT / "experiments" / "results"))
    ap.add_argument("--sizes", type=int, nargs="+", default=[50, 100, 200, 300, 400])
    ap.add_argument("--repeats", type=int, default=3)
    ap.add_argument("--quick", action="store_true", help="sizes 20 40 80 160, 1 repeat")
    a = ap.parse_args()
    if a.quick:
        a.sizes, a.repeats = [20, 40, 80, 160], 1
    out = Path(a.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    seqs = load_sequences(Path(a.data_dir))
    parameter_comparison(seqs, out)
    runtime_experiment(a.sizes, a.repeats, out)
    print(f"\nResults written to {out}")


if __name__ == "__main__":
    main()
