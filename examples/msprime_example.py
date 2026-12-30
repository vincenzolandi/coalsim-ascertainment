#!/usr/bin/env python3
"""The frequency correction with another simulator (msprime) and three breeds. Runs in a few seconds.

Two breeds, A and B, split 200 generations ago, and C is a cross between them. The "observed" SNPs are read through an array: they vary in six
other animals of A. The simulations of the same history know nothing of the array. The correction brings their heterozygosity closer to the observed one, not equal to it.
"""

import os
import sys

import msprime
import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "scripts"))
from match_frequencies import match, quotas

BREEDS, ANIMALS, NSNP = ["A", "B", "C"], 20, 2000
history = msprime.Demography()
for name, size in (("A", 2000), ("B", 500), ("C", 1000), ("OLD", 5000)):
    history.add_population(name=name, initial_size=size)
history.add_admixture(time=30, derived="C", ancestral=["A", "B"], proportions=[0.6, 0.4])
history.add_population_split(time=200, derived=["A", "B"], ancestral="OLD")


def simulate(n, seed):
    """Frequencies of n independent SNPs in the three breeds, and in six more animals of A."""
    samples = [msprime.SampleSet(ANIMALS + 6 * (b == "A"), population=b) for b in BREEDS]
    edge = np.cumsum([0] + [2 * s.num_samples for s in samples])
    rng, f, panel = np.random.default_rng(seed), np.zeros((n, 3)), np.zeros(n)
    for i, ts in enumerate(msprime.sim_ancestry(samples, demography=history, num_replicates=n, random_seed=seed)):
        t = ts.nodes_time
        length = t[ts.edges_parent] - t[ts.edges_child]  # one mutation, on a branch drawn in proportion to its length
        node = ts.edges_child[np.searchsorted(np.cumsum(length), rng.random() * length.sum())]
        g = np.zeros(edge[-1])
        g[np.fromiter(ts.first().samples(node), int)] = 1
        f[i] = [g[edge[0] : 2 * ANIMALS].mean(), g[edge[1] : edge[2]].mean(), g[edge[2] :].mean()]
        panel[i] = g[2 * ANIMALS : edge[1]].mean()
    total = f.mean(1)
    ok = np.minimum(total, 1 - total) >= 0.05
    return f[ok], panel[ok]


f, panel = simulate(12000, 1)
observed = f[np.minimum(panel, 1 - panel) >= 0.20][:NSNP]  # what the array shows
simulated = simulate(20000, 2)[0]
use = [0, 1]  # A and B set the quotas
keep = match(simulated[:, use], quotas(observed[:, use]), len(observed))
if keep is None:
    sys.exit("too few simulated SNPs")
print("Mean expected heterozygosity     " + "      ".join(BREEDS))
for name, x in (("observed on the array", observed), ("simulated, no correction", simulated), ("simulated, corrected", simulated[keep])):
    print(f"{name:30s}" + "  ".join(f"{h:.3f}" for h in (2 * x * (1 - x)).mean(0)))
