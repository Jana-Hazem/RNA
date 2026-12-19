"""Simple Tkinter GUI (M4): DP table heatmap, backtracking step-through, arc diagram.
Run from the repo root:  python -m gui.app   (or python main.py --gui)"""
import tkinter as tk
from tkinter import ttk, messagebox

import numpy as np
import matplotlib
matplotlib.use("TkAgg")
from matplotlib.figure import Figure
from matplotlib.patches import Rectangle
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg

# real core if it exists, otherwise the mock / a tiny fallback cleaner
try:
    from core.nussinov import solve
except ImportError:
    from gui.mock_result import solve
try:
    from core.validation import clean_sequence, InvalidSequenceError
except ImportError:
    class InvalidSequenceError(ValueError):
        pass

    def clean_sequence(raw, max_len=500):
        seq = "".join(raw.split()).upper().replace("T", "U")
        if not seq:
            raise InvalidSequenceError("Sequence is empty.")
        bad = sorted(set(seq) - set("ACGU"))
        if bad:
            raise InvalidSequenceError("Illegal character(s): " + ", ".join(bad))
        if len(seq) > max_len:
            raise InvalidSequenceError(f"Sequence longer than {max_len}.")
        return seq, []

# name -> (sequence, min_loop, wobble)
EXAMPLES = {
    "T1 hairpin": ("GGGAAAUCC", 3, True),
    "T2 perfect stem": ("GGGGAAAACCCC", 4, True),
    "T3 two hairpins": ("GGGGAAACCCCAGGGAAACCC", 3, True),
    "T4 no pairs": ("AAAAAAAA", 3, True),
    "T5 wobble off": ("GGGAAAUCC", 3, False),
    "T6 min_loop 0": ("GCGCGCGCGC", 0, True),
}


class App:
    def __init__(self, root):
        self.root = root
        root.title("RNA Secondary Structure (Nussinov)")
        self.result = None
        self.cur = 0

        # ---- top controls ----
        top = ttk.Frame(root)
        top.pack(fill="x", padx=8, pady=6)
        ttk.Label(top, text="Sequence:").pack(side="left")
        self.seq_var = tk.StringVar(value="GGGAAAUCC")
        ttk.Entry(top, textvariable=self.seq_var, width=40).pack(side="left", padx=4)
        self.ex_box = ttk.Combobox(top, values=list(EXAMPLES), width=16, state="readonly")
        self.ex_box.set("Examples...")
        self.ex_box.bind("<<ComboboxSelected>>", self.load_example)
        self.ex_box.pack(side="left", padx=4)
        ttk.Label(top, text="min_loop:").pack(side="left")
        self.loop_var = tk.IntVar(value=3)
        ttk.Spinbox(top, from_=0, to=10, textvariable=self.loop_var, width=4).pack(side="left", padx=4)
        self.wobble_var = tk.BooleanVar(value=True)
        ttk.Checkbutton(top, text="G-U wobble", variable=self.wobble_var).pack(side="left", padx=4)
        ttk.Button(top, text="Run", command=self.run).pack(side="left", padx=4)

        # ---- figure: table (left) + arc diagram (right) ----
        self.fig = Figure(figsize=(11, 5))
        self.ax_t = self.fig.add_subplot(1, 2, 1)
        self.ax_a = self.fig.add_subplot(1, 2, 2)
        self.canvas = FigureCanvasTkAgg(self.fig, master=root)
        self.canvas.get_tk_widget().pack(fill="both", expand=True)

        # ---- bottom: step buttons + labels ----
        bottom = ttk.Frame(root)
        bottom.pack(fill="x", padx=8, pady=6)
        ttk.Button(bottom, text="< Previous", command=self.prev_step).pack(side="left")
        ttk.Button(bottom, text="Next >", command=self.next_step).pack(side="left", padx=4)
        self.step_lbl = ttk.Label(bottom, text="Press Run")
        self.step_lbl.pack(side="left", padx=10)
        self.db_lbl = ttk.Label(root, text="", font=("Courier", 12))
        self.db_lbl.pack(pady=(0, 6))

    # ---------- actions ----------
    def load_example(self, _event=None):
        seq, loop, wobble = EXAMPLES[self.ex_box.get()]
        self.seq_var.set(seq)
        self.loop_var.set(loop)
        self.wobble_var.set(wobble)
        self.run()

    def run(self):
        try:
            seq, warnings = clean_sequence(self.seq_var.get())
            self.result = solve(seq, int(self.loop_var.get()), self.wobble_var.get())
        except InvalidSequenceError as e:
            messagebox.showerror("Invalid input", str(e))
            return
        except Exception as e:
            messagebox.showerror("Error", str(e))
            return
        if warnings:
            messagebox.showwarning("Warning", "\n".join(warnings))
        self.cur = len(self.result.steps) - 1  # start at the end: full result visible
        self.draw()

    def prev_step(self):
        if self.result and self.cur > 0:
            self.cur -= 1
            self.draw()

    def next_step(self):
        if self.result and self.cur < len(self.result.steps) - 1:
            self.cur += 1
            self.draw()

    # ---------- drawing ----------
    def draw(self):
        r = self.result
        n = len(r.seq)
        shown = r.steps[: self.cur + 1]
        self.ax_t.clear()
        self.ax_a.clear()

        # DP table heatmap (upper triangle only)
        data = np.full((n, n), np.nan)
        for i in range(n):
            for j in range(i, n):
                data[i][j] = r.table[i][j]
        self.ax_t.imshow(data, cmap="Blues")
        if n <= 25:
            for i in range(n):
                for j in range(i, n):
                    self.ax_t.text(j, i, int(data[i][j]), ha="center", va="center", fontsize=8)
        if n <= 40:
            labels = [f"{c}{k}" for k, c in enumerate(r.seq)]
            self.ax_t.set_xticks(range(n))
            self.ax_t.set_xticklabels(labels, rotation=90, fontsize=7)
            self.ax_t.set_yticks(range(n))
            self.ax_t.set_yticklabels(labels, fontsize=7)
        self.ax_t.set_title(f"DP table N[i][j]  (max pairs = {r.max_pairs})")
        for k, s in enumerate(shown):  # cells visited by the backtrack
            now = k == self.cur
            self.ax_t.add_patch(Rectangle((s.j - .5, s.i - .5), 1, 1, fill=False,
                                          edgecolor="red" if now else "orange",
                                          lw=3 if now else 1.5))

        # arc diagram of the pairs found so far
        pairs = [(s.i, s.j) for s in shown if s.action == "pair"]
        for i, j in pairs:
            t = np.linspace(0, np.pi, 50)
            c, rad = (i + j) / 2, (j - i) / 2
            self.ax_a.plot(c + rad * np.cos(t), rad * np.sin(t), color="tab:blue")
        for k, ch in enumerate(r.seq):
            self.ax_a.text(k, -0.6, ch, ha="center", va="center", fontsize=9 if n <= 60 else 5)
        self.ax_a.set_xlim(-1, n)
        self.ax_a.set_ylim(-2, max(n / 2, 2) + 1)
        self.ax_a.set_aspect("equal")
        self.ax_a.axis("off")
        self.ax_a.set_title("Arc diagram")

        # labels
        s = r.steps[self.cur]
        self.step_lbl.config(text=f"Step {self.cur + 1}/{len(r.steps)}: cell ({s.i},{s.j}) "
                                  f"[{s.action}] {s.text}")
        db = ["."] * n
        for i, j in pairs:
            db[i], db[j] = "(", ")"
        self.db_lbl.config(text=r.seq + "\n" + "".join(db))
        self.fig.tight_layout()
        self.canvas.draw()


def run_gui():
    root = tk.Tk()
    App(root)
    root.mainloop()


if __name__ == "__main__":
    run_gui()
