#!/usr/bin/env python3
"""Figure 2 of the paper: the three histories (A, B, C). Definitions in scripts/models.py. Time is not to scale. Use: 3_figure_2.py figures/Figure_2.png"""
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

OUT = sys.argv[1] if len(sys.argv) > 1 else str(Path(__file__).resolve().parents[1] / "figures" / "Figure_2.png")
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Inter", "Arial", "DejaVu Sans"], "font.size": 9,
                     "axes.titlesize": 9, "legend.fontsize": 8, "legend.frameon": False, "axes.titlelocation": "left",
                     "savefig.dpi": 400, "savefig.bbox": "tight"})
LOCAL, CROSS, FIFTH, SRC1, SRC2, RECENT = "#777777", "#222222", "#4B8B3B", "#C44E00", "#1F5FA8", "#555555"
X = {"Local": 0, "Cross-\nbred": 1, "Fifth": 2, "Source\n1": 3, "Source\n2": 4}
ANIMALS = [24, 22, 40, 40, 40]
Y = dict(recent=1.0, late=2.0, end=2.85, start=3.65, found=4.15, fifth=4.8, s1=5.4, s2=6.0, s3=6.65)


def line(a, x, y, colour, lw=2.4):
    a.plot(x, y, color=colour, lw=lw, solid_capstyle="round", zorder=2)


def arrow(a, x0, x1, y, colour):
    a.annotate("", (x1 + 0.07, y), (x0, y), zorder=4,
               arrowprops=dict(arrowstyle="-|>", color=colour, lw=1.7, mutation_scale=9, shrinkA=0, shrinkB=0))


def history(a, title, first, late):
    line(a, [3, 3], [0, 7.1], SRC1)
    line(a, [0, 0], [0, Y["s3"]], LOCAL)
    line(a, [0, 3], [Y["s3"]] * 2, LOCAL)
    line(a, [0, 2, 2], [Y["s2"], Y["s2"], Y["fifth"]], LOCAL)
    line(a, [0, 1], [Y["s1"]] * 2, LOCAL)
    line(a, [2, 2], [0, Y["fifth"]], FIFTH)
    arrow(a, 3, 2, Y["fifth"], SRC1)
    line(a, [3, 4, 4], [Y["found"], Y["found"], Y["found"] - 0.4], SRC2, 1.0)  # few founders
    line(a, [4, 4], [0, Y["found"] - 0.4], SRC2)
    line(a, [1, 1], [0, Y["s1"]], CROSS, 3.2)
    x, colour = (3, SRC1) if first == 1 else (4, SRC2)
    for y in (Y["start"], (Y["start"] + Y["end"]) / 2, Y["end"]):
        arrow(a, x, 1, y, colour)
    if late:
        arrow(a, 4, 1, Y["late"], SRC2)
    for x in (1, 3):
        a.annotate("", (x - 0.06, Y["recent"]), (x - 0.55, Y["recent"] + 0.34), zorder=4,
                   arrowprops=dict(arrowstyle="-|>", color=RECENT, lw=1.1, mutation_scale=7, ls=(0, (2, 1.2)), shrinkA=0, shrinkB=0))
    for (name, x), n in zip(X.items(), ANIMALS):
        a.text(x, -0.25, name, ha="center", va="top", fontsize=7.5, weight="bold" if x == 1 else "normal", linespacing=1.1)
        a.text(x, -1.12, f"{n}", ha="center", va="top", fontsize=7.5, color="#444444")
    a.set_title(title, pad=3)
    a.set_xlim(-0.45, 4.4)
    a.set_ylim(-1.5, 7.15)
    a.axis("off")


fig, axes = plt.subplots(1, 3, figsize=(7.6, 3.7), gridspec_kw=dict(wspace=0.08))
history(axes[0], "A  Source 1 only", 1, False)
history(axes[1], "B  Source 1, then source 2", 1, True)
history(axes[2], "C  Source 2 from the start", 2, False)
for y, t in ((0, "today"), (Y["recent"], "4–14"), (Y["late"], "28–34"), ((Y["start"] + Y["end"]) / 2, "40–56"),
             (Y["found"] + 0.08, "55–57"), (Y["fifth"], "65–140"), (Y["s3"], "150–1,500"), (-1.27, "animals")):
    axes[0].text(-0.6, y, t, ha="right", va="center", fontsize=7.5, color="#444444")
axes[0].text(-0.6, 7.45, "generations\nago", ha="right", va="center", fontsize=7.5, color="#444444")


def key(colour, label, ls="-", lw=2.2):
    return Line2D([], [], color=colour, lw=lw, ls=ls, label=label)


fig.legend(handles=[key(CROSS, "crossbred breed (its history is in question)", lw=3.2), key(LOCAL, "local breeds"), key(SRC1, "source 1 and its males"),
                    key(SRC2, "source 2 and its males (thin: few founders)"), key(FIFTH, "fifth breed"),
                    key(RECENT, "recent crossing with other breeds (same in A, B and C)", (0, (2, 1.2)), 1.2)],
           loc="upper center", bbox_to_anchor=(0.5, 0.09), ncols=2, columnspacing=1.6, handlelength=1.8)
# Shows: The case study: three tree diagrams, time down, five breeds across. The crossbred breed gets males of source 1 (A), of source 1 and later source 2 (B), or of source 2 only (C).
# Methods:
# 1. Splits, crosses and dates are those of the simulated histories A, B and C.
# 2. Dates are the ranges of the priors, in generations before today; the vertical scale is schematic.
# 3. Three arrows stand for males that enter in every generation.
# 4. Numbers under the breeds are the animals sampled.
fig.savefig(OUT)
