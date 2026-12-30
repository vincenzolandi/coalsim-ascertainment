#!/usr/bin/env python3
"""Figure 3 of the paper. Use: 4_figure_3.py results/recognition.csv figures/Figure_3.png"""

import sys
import pandas as pd, matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

C, F = sys.argv[1:3]
plt.rcParams.update(
    {
        "font.size": 9,
        "axes.labelsize": 9,
        "axes.titlesize": 9,
        "axes.titlelocation": "left",
        "xtick.labelsize": 7.5,
        "ytick.labelsize": 7.5,
        "legend.fontsize": 8,
        "legend.frameon": False,
        "axes.spines.top": False,
        "axes.spines.right": False,
    }
)
T = pd.read_csv(C)
D = [
    ("sequence", "Sequence\n(no array)"),
    ("one", "One\nbreed"),
    ("four", "Four\nstudy\nbreeds"),
    ("outside", "Two\noutside\nbreeds"),
    ("sheep", "Sheep\narray"),
]
S = [
    ("none", "No correction", "#6B6B6B", "o", "white"),
    ("two_breeds", "Two breeds", "#C44E1C", "s", "#C44E1C"),
    ("five_breeds", "Five breeds", "#2F7F86", "^", "#2F7F86"),
    ("one_breed", "One breed", "#7A5BA6", "v", "#7A5BA6"),
    ("known_panel", "Known panel", "black", "D", "black"),
]
fig, ax = plt.subplots(2, 2, figsize=(7.1, 5.5), sharex=True, sharey="row", layout="constrained")
for j, (c, tt) in enumerate(
    (("A-C", "A (source 1) vs C (source 2 from the beginning)"), ("A-B", "A (source 1) vs B (source 1, then source 2)"))
):
    for i, (y, lo, hi) in enumerate((("recognised", "low", "high"), ("lean", "lean_low", "lean_high"))):
        a = ax[i, j]
        for k, (t, lab, col, mk, fc) in enumerate(S):
            for n, (z, _) in enumerate(D):
                q = T[(T.comparison == c) & (T.data == z) & (T.treatment == t)]
                if len(q):
                    q = q.iloc[0]
                    a.errorbar(
                        n + (k - 2) * 0.15,
                        q[y],
                        yerr=[[max(0, q[y] - q[lo])], [max(0, q[hi] - q[y])]],
                        fmt=mk,
                        ms=4.6,
                        color=col,
                        mfc=fc,
                        mec=col,
                        lw=1,
                        label=lab if n == 1 else None,
                    )
        for n in range(4):
            a.axvline(n + 0.5, color="#E3E3E3", lw=0.7, zorder=0)
        a.set_xlim(-0.5, 4.5)
        a.set_xticks(range(5), [l for _, l in D])
        if i == 0:
            a.axhline(50, color="#9a9a9a", lw=0.8, ls=":")
            a.set_ylim(44, 101)
            a.set_title(tt)
            a.set_yticks([50, 60, 70, 80, 90, 100])
        else:
            a.axhline(0, color="#9a9a9a", lw=0.8, ls=":")
            a.set_ylim(-78, 52)
            a.set_yticks([-75, -50, -25, 0, 25, 50])
        a.text(0.012, 0.04, "abcd"[2 * i + j], transform=a.transAxes, fontsize=10, fontweight="bold")
ax[0, 0].set_ylabel("Histories recognised (%)")
ax[1, 0].set_ylabel("Lean towards history A (points)")
h, l = ax[0, 0].get_legend_handles_labels()
fig.legend(h, l, loc="outside lower center", ncols=5, columnspacing=1.1, handletextpad=0.3)
fig.savefig(F, dpi=400, bbox_inches="tight")
