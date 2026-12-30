"""Histories, prior distributions and names of the statistics.

Times are in generations before sampling (year 2010, four years per generation). Neutral names are used for the breeds;
the breeds of the real study on which the numbers are based are listed in the Supplementary Materials of the paper.
"""

import numpy as np

YEAR = 2010
GENERATION = 4.0

# code of each history in the C programs
HISTORY = {"A": 1, "B": 2, "C": 3}
# number that enters the random seeds; it only keeps the published simulations reproducible
SEED = {"A": 65, "B": 66, "C": 69}

# order of the parameters in the input of the C programs
PARAMETERS = (
    "N1 N1a N2 N3 N4 N5 NL NS NX NFb NA tc t1 t2 tF dF tG tLA tSA tIL ra rb rg tx rx Nx tP NP ti tE ri NI te qx".split()
)
# read by the C programs but not used by histories A, B and C
UNUSED = {"NL", "NX", "tP", "NP"}


def generations(year):
    return int(round((YEAR - year) / GENERATION))


def priors():
    """{parameter: (kind, law, minimum, maximum)}. Kind: N size, T time, S share. Law: LU log-uniform, U uniform."""
    g = generations
    foundation = g(1786)
    return {
        "N1": ("N", "LU", 30, 10000),  # crossbred breed, since the recent change of size
        "N1a": ("N", "LU", 1000, 50000),  # crossbred breed and its local ancestor, before that change
        "N2": ("N", "LU", 1000, 50000),  # local breed
        "N3": ("N", "LU", 1000, 50000),  # source 1
        "N4": ("N", "LU", 10, 500),  # source 2
        "N5": ("N", "LU", 1000, 50000),  # fifth breed
        "NL": ("N", "LU", 1000, 50000),  # not used
        "NS": ("N", "LU", 1000, 50000),  # local ancestor of the fifth breed
        "NX": ("N", "LU", 1000, 50000),  # not used
        "NFb": ("N", "LU", 5, 200),  # source 2, first dF generations
        "NA": ("N", "LU", 500, 50000),  # common ancestor
        "tc": ("T", "U", max(1, g(1990)), g(1950)),  # recent change of size of the crossbred breed
        "t1": ("T", "U", g(1800), g(1788)),  # first generation of source males
        "t2": ("T", "U", g(1900), g(1875)),  # late males of source 2 (history B)
        "tF": ("T", "U", foundation - 1, foundation + 1),  # foundation of source 2
        "dF": ("T", "U", 1, 10),  # length of its founder phase
        "tG": ("T", "U", g(1750), g(1450)),  # origin of the fifth breed
        "tLA": ("T", "U", foundation + 6, 500),  # split of the local ancestors of crossbred and local breed
        "tSA": ("T", "U", 100, 1000),  # split of the local ancestor of the fifth breed
        "tIL": ("T", "U", 150, 1500),  # split of the local breeds from source 1
        "ra": ("S", "U", 0.05, 0.95),  # local ancestry left after the first phase of crossing
        "rb": ("S", "U", 0.50, 0.99),  # ancestry kept after the late males of source 2 (history B)
        "rg": ("S", "U", 0.05, 0.70),  # local ancestry of the fifth breed
        "tx": ("T", "U", max(1, g(1995)), g(1960)),  # recent crossing with improved breeds
        "rx": ("S", "U", 0.0, 0.30),  # their contribution
        "Nx": ("N", "LU", 50, 2000),  # their size
        "tP": ("T", "U", foundation, g(1300)),  # not used
        "NP": ("N", "LU", 200, 20000),  # not used
        "ti": ("T", "U", max(1, g(1990)), g(1955)),  # introgression into source 1
        "tE": ("T", "U", 100, 1500),  # split of its source
        "ri": ("S", "U", 0.0, 0.40),  # its share
        "NI": ("N", "LU", 1000, 50000),  # size of its source
        "te": ("T", "U", g(1850), g(1804)),  # last generation of source males
        "qx": ("S", "U", 0.0, 0.80),  # share of the improved breeds that comes from the source of the introgression
    }


# conditions between parameters; a draw that breaks one is repeated
CONDITIONS = [
    ("t2", "<", "t1"),
    ("t1", "<", "tF"),
    ("tF", "<", "tG"),
    ("tF", "<", "tLA"),
    ("tG", "<", "tSA"),
    ("tLA", "<", "tSA"),
    ("tSA", "<", "tIL"),
    ("NFb", "<=", "N4"),
    ("te", "<=", "t1"),
]


def draw(rng, n, history):
    """n parameter sets (rows) for one history, columns in the order of PARAMETERS."""
    prior = priors()
    conditions = [c for c in CONDITIONS if history == "B" or "t2" not in c]
    rows = []
    while len(rows) < n:
        d = {}
        for name in PARAMETERS:
            kind, law, low, high = prior[name]
            v = np.exp(rng.uniform(np.log(low), np.log(high))) if law == "LU" else rng.uniform(low, high)
            if kind == "N":
                d[name] = round(v)
            elif kind == "T":
                d[name] = int(rng.integers(low, high + 1))
            else:
                d[name] = round(v, 4)
        if all(d[x] < d[y] if op == "<" else d[x] <= d[y] for x, op, y in conditions):
            rows.append([d[name] for name in PARAMETERS])
    return np.array(rows, float)


# names of the 145 statistics. Numbers are the breeds: 1 crossbred, 2 local, 3 source 1, 4 source 2, 5 fifth.
_B = range(1, 6)
_PAIRS = [(a, b) for a in _B for b in range(a + 1, 6)]
_F3 = [f"F3_{c}.{a}.{b}" for c in _B for a, b in _PAIRS if c not in (a, b)]
_F4 = [
    f"F4_{x}"
    for a in _B
    for b in range(a + 1, 6)
    for c in range(b + 1, 6)
    for d in range(c + 1, 6)
    for x in (f"{a}.{b}.{c}.{d}", f"{a}.{c}.{b}.{d}", f"{a}.{d}.{b}.{c}")
]
STAT = (
    [f"{s}_{i}" for s in ("mono", "het", "het2") for i in _B]
    + [f"{s}_{a}.{b}" for s in ("mono2", "hb", "hb2", "FST") for a, b in _PAIRS]
    + _F3
    + _F4
    + ["q" + x for x in _F3]
    + ["q" + x for x in _F4]
)
