#!/usr/bin/env python3
"""Figure S1 of the paper: steps of coalsim and origin of each. Use: 5_figure_S1.py figures/Figure_S1.png"""
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Patch

OUT = sys.argv[1] if len(sys.argv) > 1 else str(Path(__file__).resolve().parents[1] / "figures" / "Figure_S1.png")
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Inter", "Arial", "DejaVu Sans"], "font.size": 9,
                     "legend.fontsize": 8, "legend.frameon": False, "savefig.dpi": 400, "savefig.bbox": "tight"})
NEW, REWRITTEN, UNCHANGED, DARK = "#C44E00", "#1F5FA8", "#6B6B6B", "#444444"
STEPS = [
    ("1  Draw a history", "dates, effective sizes and shares at random within the priors", REWRITTEN, "as in DIYABC"),
    ("2  Go back in time", "the 332 sampled gene copies join until one ancestor is left", REWRITTEN, "Hudson 2002"),
    ("3  Crosses and bottlenecks", "at a cross each copy moves to the donor breed with probability equal to its share", REWRITTEN, "as in DIYABC"),
    ("4  Few breeding animals", "generation by generation: many copies can share one parent", REWRITTEN, "Wright–Fisher; Nelson 2020"),
    ("5  Create a simulated SNP", "one ancestor changes allele, its descendants inherit it; kept if MAF ≥ 0.05", REWRITTEN, "Hudson 2002; DIYABC"),
    ("6  Match the array", "SNPs accepted until their frequencies match those of the observed data", NEW, "added here"),
    ("7  Summarise", "145 statistics: diversity, FST, f3, f4; the same code reads the observed data", REWRITTEN, "85 as in DIYABC, 60 added"),
    ("8  Choose the history", "which simulated data look most like the observed data? (random forests)", UNCHANGED, "abcranger, unchanged"),
]
fig = plt.figure(figsize=(6.9, 5.4))
a = fig.add_axes([0, 0.07, 1, 0.93])
a.set_xlim(0, 100)
a.set_ylim(-len(STEPS) * 10 + 1, 3)
a.axis("off")
for i, (title, text, colour, origin) in enumerate(STEPS):
    y = -i * 10
    a.add_patch(FancyBboxPatch((3, y - 7.2), 68, 7.2, boxstyle="round,pad=0,rounding_size=1", fc="white", ec=colour,
                               lw=2.4 if colour == NEW else 1.4))
    a.text(5, y - 2.2, title, va="center", weight="bold", color=colour)
    a.text(5, y - 5.2, text, va="center", fontsize=8)
    a.text(73, y - 3.6, origin, va="center", fontsize=8, color=colour)
    if i < len(STEPS) - 1:
        a.annotate("", (37, y - 10), (37, y - 7.2), arrowprops=dict(arrowstyle="-|>", color=DARK, lw=1.1, mutation_scale=9, shrinkA=0, shrinkB=0))
a.plot([2, 1, 1, 2], [-10, -10, -57.2, -57.2], color=DARK, lw=1)
a.text(-1.2, -33.6, "coalsim (repeated for each SNP, steps 2–6)", rotation=90, va="center", ha="center", fontsize=8, color=DARK)
a.text(73, 2, "Origin of the idea", fontsize=8, weight="bold", va="center")
fig.legend(handles=[Patch(fc="white", ec=REWRITTEN, lw=1.4, label="published idea, code rewritten"),
                    Patch(fc="white", ec=NEW, lw=2.4, label="added here"),
                    Patch(fc="white", ec=UNCHANGED, lw=1.4, label="published program, used unchanged")],
           loc="upper center", bbox_to_anchor=(0.5, 0.075), ncols=3)
# Shows: How coalsim works: diagram of eight steps from drawing a history to choosing it, with the origin of each idea. Only step 6, matching the allele frequencies of the array, is new.
# Methods:
# 1. The steps were taken from the code of coalsim.
# 2. The origin of each step is the published program or paper that describes it.
# 3. Blue marks published ideas with rewritten code, orange the step added here, grey a published program used unchanged.
fig.savefig(OUT)
