#!/usr/bin/env python3
"""Figure 1 of the paper: scheme of the method and MAF classes. Use: 2_figure_1.py results/maf_classes_example.csv figures/Figure_1.png"""

import sys
import numpy as np, pandas as pd, matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

C, F = sys.argv[1:3]
plt.rcParams.update(
    {
        "font.size": 9,
        "axes.labelsize": 9,
        "xtick.labelsize": 8,
        "ytick.labelsize": 8,
        "legend.fontsize": 8.5,
        "legend.frameon": False,
        "axes.spines.top": False,
        "axes.spines.right": False,
    }
)
fig = plt.figure(figsize=(7.1, 6.0))
a = fig.add_axes([0.01, 0.42, 0.98, 0.56])
a.set_xlim(0, 100)
a.set_ylim(0, 56)
a.axis("off")


def box(x, y, w, h, t, fc="#F3F3F3", ec="#555555", lw=0.9, b=False):
    a.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=1.2", fc=fc, ec=ec, lw=lw))
    a.text(
        x + w / 2,
        y + h / 2,
        t,
        ha="center",
        va="center",
        fontsize=9,
        fontweight="bold" if b else None,
        linespacing=1.25,
    )


def arr(p, q):
    a.annotate("", xy=q, xytext=p, arrowprops=dict(arrowstyle="-|>", color="#444444", lw=1.1, shrinkA=0, shrinkB=0))


a.text(3, 53.6, "Data to analyse", fontsize=9.5, fontweight="bold", ha="left")
a.text(3, 50.6, "real genotypes; in our test, msprime data of known history", fontsize=8, ha="left", color="#444444")
a.text(57, 53.6, "Simulations (coalsim)", fontsize=9.5, fontweight="bold", ha="left")
O = "#FBE9E0"
OE = "#C44E1C"
box(3, 38, 34, 11, "Array genotypes (the method is not\ntold how the SNPs were chosen)")
box(57, 38, 40, 11, "Candidate histories\n(sizes, dates and shares from priors)")
box(3, 20, 34, 12, "Count the SNPs in ten classes\nof allele frequency (quotas)", O, OE)
box(57, 20, 40, 12, "Simulate SNPs one at a time; accept one\nonly if its class still has room", O, OE)
box(3, 2, 34, 11, "145 summary statistics")
box(57, 2, 40, 11, "The same 145 statistics\nfor each simulated history")
arr((20, 38), (20, 32.4))
arr((77, 38), (77, 32.4))
arr((77, 20), (77, 13.4))
arr((37, 26), (56.6, 26))
a.text(46.8, 27.3, "quotas", ha="center", fontsize=8.5, color="#A33D12")
a.plot([3, 1, 1], [43.5, 43.5, 7.5], color="#444444", lw=1.1)
arr((1, 7.5), (2.7, 7.5))
box(39.6, 1, 14.8, 13, "Random\nforest:\nwhich history?", "white", "#222222", 1.2)
arr((37, 7.5), (39.4, 7.5))
arr((57, 7.5), (54.6, 7.5))
d = pd.read_csv(C)
b = fig.add_axes([0.10, 0.125, 0.86, 0.225])
x = np.arange(10)
b.bar(x - 0.2, 100 * d.sequence, 0.4, color="#BDBDBD", ec="#6B6B6B", lw=0.7, label="SNPs without an array (sequence data)")
b.bar(
    x + 0.2,
    100 * d.sheep,
    0.4,
    color="#C44E1C",
    ec="#8A3411",
    lw=0.7,
    label="SNPs on the sheep-like array, and simulated SNPs after the correction",
)
b.set_xticks(x, [f"{i*.05:.2f}–\n{(i+1)*.05:.2f}" for i in x])
b.set_xlabel("Minor allele frequency (mean of the two breeds that set the quotas)")
b.set_ylabel("SNPs (%)")
b.legend(loc="upper left", bbox_to_anchor=(0.12, 1.17), ncol=1)
b.set_ylim(0, max(100 * d.sequence.max(), 100 * d.sheep.max()) * 1.3)
fig.text(0.012, 0.972, "a", fontsize=11, fontweight="bold")
fig.text(0.012, 0.355, "b", fontsize=11, fontweight="bold")
fig.savefig(F, dpi=400)
