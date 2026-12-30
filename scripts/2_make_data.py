#!/usr/bin/env python3
"""Step 2. One data set of known history, simulated with msprime, which shares no code with coalsim.

The history is A, B or C for job % 3 = 0, 1 or 2; the paper uses jobs 0 to 449.

--design main: the same genealogies are read in five ways
  sequence  no selection of SNPs
  one       SNPs with MAF >= 0.20 in 12 animals of source 1
  four      the same in 3 animals from each of four breeds of the study
  outside   the same in 6 animals from each of two breeds outside the study
  sheep     imitation of the 50K sheep array: two thirds of the SNPs from six animals of six breeds (source 1 and five outside breeds), read 0.5
            times on average, each allele seen in at least two animals; one third from 60 animals of the same breeds with MAF >= 0.10
--design sheep2: a closer copy of the sheep array, on the same parameters (same seed) and new genealogies: the second third comes from four animals
  of each of 15 breeds, with MAF >= 0.20. Outside breeds are sampled 60 generations ago, which makes the simulation much faster.

All readings keep SNPs with MAF >= 0.05 in the samples and have the same number of SNPs, at most 5,000.
"""

import argparse
import json
import time

import msprime

from common import *

a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
a.add_argument("--job", type=int, required=True)
a.add_argument("--design", choices=("main", "sheep2"), default="main")
a.add_argument("--pool", type=int, default=120000, help="maximum number of genealogies")
a.add_argument("--loci", type=int, default=5000)
a.add_argument("--base", default=ROOT + "/run", help="working folder")
o = a.parse_args()
MAIN = o.design == "main"
os.makedirs(o.base + "/data", exist_ok=True)
F = f"{o.base}/data/{o.job:04d}"
INFO = F + ("_main.json" if MAIN else "_sheep2.json")
if os.path.exists(INFO):
    print("already done", INFO)
    sys.exit()

start = time.time()
rng = np.random.default_rng([20261229, o.job])
TRUE = "ABC"[o.job % 3]
POPULATIONS = "CROSS LOCAL SRC1 SRC2 FIFTH L S X D P I".split()  # L, X and P stay empty
SIZES = "N1 N2 N3 N4 N5 NL NS NX Nx NP NI".split()
if MAIN:
    NEAR, FAR = [f"O{i}" for i in range(1, 6)], []
    OUTSIDE = NEAR
    PANELS = {
        "one": {"SRC1": 12},
        "four": {"SRC1": 3, "LOCAL": 3, "FIFTH": 3, "SRC2": 3},
        "outside": {"O1": 6, "O2": 6},
        "six": {"SRC1": 1, **{q: 1 for q in OUTSIDE}},
        "sixty": {"SRC1": 10, **{q: 10 for q in OUTSIDE}},
    }
else:
    NEAR, FAR = [f"V{i}" for i in range(1, 9)], [f"W{i}" for i in range(1, 7)]
    OUTSIDE = NEAR + FAR
    PANELS = {
        "six": {"SRC1": 1, "V1": 1, "V2": 1, "V3": 1, "V4": 1, "W1": 1},
        "sixty": {"SRC1": 4, **{q: 4 for q in OUTSIDE}},
    }
SIMPLE = [z for z in ("one", "four", "outside") if z in PANELS]
SHEEP, SHEEP_MAF = ("sheep", 0.10) if MAIN else ("sheep2", 0.20)


def demography(history, p, ex):
    """The history in msprime, written independently of the C code."""
    d = msprime.Demography()
    for q, k in zip(POPULATIONS, SIZES):
        d.add_population(name=q, initial_size=p[k])
    for q in OUTSIDE:
        d.add_population(name=q, initial_size=ex["N" + q])
    events = []

    def size(t, pop, x):
        events.append((t, "N", pop, x))

    def move(t, source, dest, share=1.0):
        events.append((t, "M", source, dest, share))

    size(p["tc"], "CROSS", p["N1a"])
    size(p["tF"] - p["dF"], "SRC2", p["NFb"])
    move(p["tF"], "SRC2", "SRC1")
    move(p["ti"], "SRC1", "I", p["ri"])
    move(p["tE"], "I", "SRC1")
    move(p["tG"], "FIFTH", "S", p["rg"])
    move(p["tG"], "FIFTH", "SRC1")
    move(p["tSA"], "S", "LOCAL")
    n = int(p["t1"] - p["te"]) + 1
    kept = p["ra"] ** (1 / n)  # share kept in each generation of crossing
    for i in range(n):
        move(p["t1"] - i, "CROSS", "SRC2" if history == "C" else "SRC1", 1 - kept)
    if history == "B":
        move(p["t2"], "CROSS", "SRC2", 1 - p["rb"])
    move(p["tx"], "CROSS", "D", p["rx"])
    move(p["tF"], "D", "I", p["qx"])
    move(p["tF"], "D", "SRC1")
    move(p["tLA"], "CROSS", "LOCAL")
    move(p["tIL"], "LOCAL", "SRC1")
    size(p["tIL"] + 1e-6, "SRC1", p["NA"])
    for q in OUTSIDE:
        move(ex["t" + q], q, "SRC1")
    for e in sorted(events, key=lambda e: e[0]):
        if e[1] == "N":
            d.add_population_parameters_change(time=e[0], population=e[2], initial_size=e[3])
        else:
            d.add_mass_migration(time=e[0], source=e[2], dest=e[3], proportion=e[4])
    return d


p = dict(zip(m.PARAMETERS, m.draw(rng, 1, TRUE)[0]))
ex = {"N" + q: float(np.exp(rng.uniform(np.log(1000), np.log(20000)))) for q in OUTSIDE}
ex.update({"t" + q: int(rng.integers(150, 801)) for q in NEAR})
ex.update({"t" + q: int(rng.integers(800, 2501)) for q in FAR})

samples = [msprime.SampleSet(n, population=q, ploidy=2) for n, q in zip(SAMPLES, POPULATIONS)]
animals = {}  # columns of the discovery animals of each panel
n_sampled = n_all = sum(SAMPLES)
for z, panel in PANELS.items():
    animals[z] = []
    for q, k in panel.items():
        when = 0 if MAIN or q == "SRC1" else 60
        samples.append(msprime.SampleSet(k, population=q, ploidy=2, time=when))
        animals[z] += list(range(n_all, n_all + k))
        n_all += k


def maf(q):
    return np.minimum(q, 1 - q)


def seen_twice(g):
    """Probability that an allele is read in at least two of the six animals: Poisson reads, mean 0.5 per animal. g: copies."""
    v = 1 - np.exp(-0.25 * g)
    none = np.prod(1 - v, 1)
    once = (none[:, None] * v / (1 - v)).sum(1)
    return 1 - none - once


def on_array(G, U):
    """SNPs taken by each array. U: one fixed random number per SNP."""
    s = {z: np.where(maf(G[:, animals[z]].mean(1) / 2) >= 0.20 - 1e-9)[0] for z in SIMPLE}
    g = G[:, animals["six"]].astype(float)
    pr = seen_twice(g) * seen_twice(2 - g)
    top = float((seen_twice(np.ones((1, 6))) ** 2)[0])
    assert (pr <= top + 1e-9).all()
    first = np.where(U < pr / top)[0]
    second = np.where(maf(G[:, animals["sixty"]].mean(1) / 2) >= SHEEP_MAF - 1e-9)[0]
    second = np.setdiff1d(second, first)
    n = min(len(first) // 2, len(second))
    s[SHEEP] = np.sort(np.concatenate([first[: 2 * n], second[:n]]))
    return s


GG, LL, UU, total = [], [], [], 0
dem = demography(TRUE, p, ex)
model = [msprime.DiscreteTimeWrightFisher(duration=60), msprime.StandardCoalescent()]
while total < o.pool:
    k = min(o.pool - total, max(500, o.pool // 12))
    G, L = np.zeros((k, n_all), np.int8), np.zeros(k)
    trees = msprime.sim_ancestry(
        samples, demography=dem, ploidy=2, model=model, num_replicates=k, random_seed=int(rng.integers(1, 2**31))
    )
    for i, ts in enumerate(trees):  # one mutation on each genealogy, on a branch drawn in proportion to its length
        t = ts.nodes_time
        length = t[ts.edges_parent] - t[ts.edges_child]
        L[i] = length.sum()
        node = ts.edges_child[np.searchsorted(np.cumsum(length), rng.random() * L[i])]
        x = np.fromiter(ts.first().samples(node), int)
        np.add.at(G[i], x // 2, 1)
    total += k
    ok = maf(G[:, :n_sampled].mean(1) / 2) >= 0.05
    GG.append(G[ok])
    LL.append(L[ok])
    UU.append(rng.random(int(ok.sum())))
    G = np.vstack(GG)
    smallest = min(map(len, on_array(G, np.concatenate(UU)).values()))
    print("genealogies", total, "SNPs", len(G), "on the smallest array", smallest, flush=True)
    if smallest >= o.loci:
        break

# random order weighted by the length of the genealogy: in sequence data long genealogies carry more SNPs
L = np.concatenate(LL)
order = np.argsort(-np.log(rng.random(len(L))) / L)
G, U = G[order], np.concatenate(UU)[order]

edge = np.r_[0, np.cumsum(SAMPLES)]
counts = np.zeros((len(G), 12), np.uint8)
for i in range(5):
    g = G[:, edge[i] : edge[i + 1]]
    counts[:, i], counts[:, 5 + i] = g.sum(1), (g == 1).sum(1)
if MAIN:
    counts[:, 10], counts[:, 11] = G[:, animals["one"]].sum(1), G[:, animals["four"]].sum(1)
sets = {"sequence": np.arange(len(G))} if MAIN else {}
sets.update(on_array(G, U))
nsnp = min([o.loci] + [len(x) for x in sets.values()])
for z, x in sets.items():
    write_snps(f"{F}_{z}.snp12", counts[x[:nsnp]])
info = {
    "job": o.job,
    "history": TRUE,
    "parameters": {k: float(v) for k, v in p.items() if k not in m.UNUSED},
    "outside_breeds": ex,
    "snps": nsnp,
    "genealogies": total,
    "snps_maf_ok": len(G),
}
with open(INFO + ".tmp", "w") as h:
    json.dump(info, h)
os.replace(INFO + ".tmp", INFO)
print("DATA READY", o.job, TRUE, nsnp, round(time.time() - start), "s")
