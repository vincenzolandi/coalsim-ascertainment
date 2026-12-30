#!/usr/bin/env python3
"""Tables of the paper, from votes_main.csv, votes_sheep2.csv and data_sets.csv.

Writes, for the main design and for the closer copy of the sheep array (suffix _sheep2):
  recognition  share of histories recognised, by true history, and lean (share recognised under A minus under the other history)
  differences  paired differences between treatments, with Wilcoxon signed-rank tests
  ancestry     error, bias and coverage of the estimates of the local share
  fit          share of statistics in the central 95% of the simulations of the true history
sheep2_against_sheep.csv (the two imitations of the sheep array on the same parameters)
and late_contribution.csv (recognition of history B by size of the late contribution; not planned before the results).
Intervals: 95%, 4,000 bootstrap samples of the data sets, drawn within history.
"""

import os
import sys

import numpy as np
import pandas as pd
from scipy import stats

RES = (
    sys.argv[1]
    if len(sys.argv) > 1
    else os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "results")
)
ARRAYS = ["one", "four", "outside", "sheep"]
TREATMENTS = ["none", "two_breeds", "five_breeds", "one_breed", "known_panel"]


def bootstrap(rng, f, groups, n=4000):
    v = [f([g[rng.integers(0, len(g), len(g))] for g in groups]) for _ in range(n)]
    return np.percentile(v, [2.5, 97.5])


def average(g):
    return 100 * (g[0].mean() + g[1].mean()) / 2


def lean(g):
    return 100 * (g[0].mean() - g[1].mean())


def split(x, other):
    return [x.loc["A"].values, x.loc[other].values]


def tables(design):
    d = pd.read_csv(f"{RES}/votes_{design}.csv")
    main = design == "main"
    tag = "" if main else "_sheep2"
    rng = np.random.default_rng(1)
    data = ["sequence"] + ARRAYS + ["mean_of_arrays"] if main else ["sheep2"]
    correct = {
        c: d[d.comparison == c].pivot_table(index=["history", "job"], columns=["data", "treatment"], values="correct")
        for c in ("A-C", "A-B")
    }

    def pick(c, z, t):
        g = correct[c]
        if z == "mean_of_arrays":
            z = ARRAYS
        return g[[(q, t) for q in z]].mean(axis=1) if isinstance(z, list) else g[(z, t)]

    rows = []
    for c in correct:
        for z in data:
            for t in TREATMENTS:
                if t == "known_panel" and z not in ("one", "four"):
                    continue
                g = split(pick(c, z, t), c[-1])
                rows.append(
                    (
                        c,
                        z,
                        t,
                        average(g),
                        *bootstrap(rng, average, g),
                        100 * g[0].mean(),
                        100 * g[1].mean(),
                        lean(g),
                        *bootstrap(rng, lean, g),
                    )
                )
    names = (
        "comparison data treatment recognised low high A_recognised other_recognised lean lean_low lean_high".split()
    )
    pd.DataFrame(rows, columns=names).to_csv(f"{RES}/recognition{tag}.csv", index=False, float_format="%.1f")

    rows = []

    def compare(c, z, t1, t2, z2=None):
        x = pick(c, z, t1) - pick(c, z2 or z, t2)
        g = split(x, c[-1])
        p = stats.wilcoxon(x[x != 0]).pvalue if (x != 0).any() else 1
        name = "+".join(z) if isinstance(z, list) else z
        rows.append(
            (
                c,
                name,
                t1,
                t2 + (" on " + z2 if z2 else ""),
                average(g),
                *bootstrap(rng, average, g),
                p,
                lean(g),
                *bootstrap(rng, lean, g),
            )
        )

    for c in correct:
        if main:
            for z in ["mean_of_arrays"] + ARRAYS:
                compare(c, z, "two_breeds", "none")
            for t in ("five_breeds", "one_breed"):
                compare(c, "mean_of_arrays", t, "two_breeds")
            for t in ("two_breeds", "none"):
                compare(c, ["one", "four"], t, "known_panel")
            for z in ARRAYS:
                compare(c, z, "two_breeds", "none", "sequence")
            for t in ("two_breeds", "five_breeds", "one_breed"):
                compare(c, "sequence", t, "none")
        else:
            compare(c, "sheep2", "two_breeds", "none")
            for t in ("five_breeds", "one_breed"):
                compare(c, "sheep2", t, "two_breeds")
    names = (
        "comparison data treatment against difference low high p_wilcoxon lean_difference lean_low lean_high".split()
    )
    pd.DataFrame(rows, columns=names).to_csv(f"{RES}/differences{tag}.csv", index=False, float_format="%.3g")

    x = d[d.ra_median.notna()].copy()
    x["error"] = (x.ra_median - x.ra).abs()
    x["bias"] = x.ra_median - x.ra
    x["coverage"] = 100.0 * ((x.ra >= x.ra_q05) & (x.ra <= x.ra_q95))
    x.groupby(["data", "treatment"])[["error", "bias", "coverage"]].mean().to_csv(
        f"{RES}/ancestry{tag}.csv", float_format="%.4f"
    )
    (100 * d.groupby(["data", "treatment"]).stats_in_95.mean()).to_csv(f"{RES}/fit{tag}.csv", float_format="%.1f")
    return d


d = tables("main")
d2 = tables("sheep2")

# the two imitations of the sheep array on the same parameter sets
rng = np.random.default_rng(1)
rows = []
for c in ("A-C", "A-B"):
    for t in ("none", "two_breeds"):
        a, b = [
            x[(x.comparison == c) & (x.treatment == t) & (x.data == z)]
            .set_index(["history", "job"])
            .correct.astype(float)
            for x, z in ((d2, "sheep2"), (d, "sheep"))
        ]
        x = a - b
        g = split(x, c[-1])
        rows.append((c, t, average(g), *bootstrap(rng, average, g), stats.wilcoxon(x[x != 0]).pvalue))
names = "comparison treatment sheep2_minus_sheep low high p_wilcoxon".split()
pd.DataFrame(rows, columns=names).to_csv(f"{RES}/sheep2_against_sheep.csv", index=False, float_format="%.3g")

sets = pd.read_csv(f"{RES}/data_sets.csv").set_index("job")
x = d[(d.history == "B") & (d.treatment == "two_breeds")].copy()
x["late_share"] = 1 - x.job.map(sets.rb)
x["class"] = pd.qcut(x.late_share, 5)
q = x.pivot_table(index="class", columns="data", values="correct", observed=True)
q["mean_of_arrays"] = q[ARRAYS].mean(axis=1)
q.to_csv(f"{RES}/late_contribution.csv", float_format="%.3f")
print(pd.read_csv(f"{RES}/recognition.csv").to_string(index=False))
