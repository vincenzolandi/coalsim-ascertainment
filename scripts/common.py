"""Shared functions: data format, calls to the C programs and to abcranger.

Data format (.snp12): int32 number of SNPs, then 12 bytes per SNP: allele copies in the five breeds, heterozygotes in the
five breeds, copies in discovery panel 0 (one breed) and copies in discovery panel 1 (four breeds).
"""

import glob
import os
import struct
import subprocess
import sys

import numpy as np
from scipy.linalg import qr

sys.dont_write_bytecode = True
import models as m

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ABCRANGER = os.environ.get("ABCRANGER", "abcranger")
SAMPLES = [22, 24, 40, 40, 40]  # animals: crossbred, local, source 1, source 2, fifth breed
SAMPLES_TXT = [str(x) for x in SAMPLES]
NSTAT = len(m.STAT)
assert NSTAT == 145

# breeds that set the MAF quotas, as a bit mask: local breed + source 1; all five; source 1 only
MASK = {"two_breeds": 6, "five_breeds": 31, "one_breed": 4}
POOL_STATS = ROOT + "/bin/pool_stats"


def write_snps(path, counts):
    counts = np.asarray(counts, np.uint8)
    assert counts.ndim == 2 and counts.shape[1] == 12
    with open(path + ".tmp", "wb") as h:
        h.write(struct.pack("<i", len(counts)) + counts.tobytes())
    os.replace(path + ".tmp", path)


def read_snps(path):
    with open(path, "rb") as h:
        b = h.read()
    return np.frombuffer(b[4:], np.uint8).reshape(struct.unpack("<i", b[:4])[0], 12)


def _pool_stats(*args):
    return subprocess.run([POOL_STATS, *args], capture_output=True, text=True, check=True).stdout.split()


def observed(path):
    """The 145 statistics of a data set."""
    return np.array(_pool_stats("-obs", *SAMPLES_TXT, path), float)


def quotas(path, mask):
    """Share of SNPs in ten MAF classes."""
    return _pool_stats("-quotas", str(mask), *SAMPLES_TXT, path)


def treatments(path, panel=None):
    """Lines for pool_stats: no correction, three corrections, and the known panel where it can be simulated."""
    n = len(read_snps(path))
    out = [("none", f"N {n}")] + [(k, f"Q {n} {q} " + " ".join(quotas(path, q))) for k, q in MASK.items()]
    return out + ([("known_panel", f"P {n} {panel} 0.2")] if panel is not None else [])


def statistics(lines, pool, out, seed, processes):
    """Statistics of all simulations under all treatments: array (simulations, treatments, 145)."""
    with open(out + ".treatments", "w") as h:
        h.write("\n".join(lines) + "\n")
    parts = [x for x in np.array_split(np.array(pool), processes) if len(x)]
    run = [
        subprocess.Popen([POOL_STATS, str(seed + i), *SAMPLES_TXT, out + ".treatments", f"{out}.{i}", *x])
        for i, x in enumerate(parts)
    ]
    if any([p.wait() for p in run]):
        sys.exit("pool_stats failed")
    x = np.concatenate([np.fromfile(f"{out}.{i}", "<f4").reshape(-1, len(lines), NSTAT) for i in range(len(parts))])
    for i in range(len(parts)):
        os.remove(f"{out}.{i}")
    return x


def prepare(x, obs):
    """Keep the statistics that vary and are linearly independent; standardise."""
    v = x.std(0) > 1e-9
    x, oo = x[:, v], np.atleast_2d(obs)[:, v]
    mean, sd = x.mean(0), x.std(0)
    x, oo = (x - mean) / sd, (oo - mean) / sd
    _, r, pivot = qr(x[np.random.default_rng(5).permutation(len(x))[:5000]], mode="economic", pivoting=True)
    d = abs(np.diag(r))
    keep = np.sort(pivot[: len(d)][d > 1e-4 * d[0]])
    return x[:, keep], oo[:, keep]


def write_reftable(base, x, y, ra, obs):
    """Reference table and observed statistics in the format of abcranger. y: 0 first history, 1 second."""
    n = len(y)
    i = np.random.default_rng(6).permutation(n)
    x, y, ra = x[i], y[i], ra[i]
    names = [f"s{k}" for k in range(x.shape[1])]
    with open(base + ".header.txt", "w") as h:
        h.write(
            "\n".join(
                [
                    "sim.snp",
                    f"1 parameters and {len(names)} summary statistics",
                    "",
                    "2 scenarios: 1 1 ",
                    "scenario 1 [0.50000] (1)",
                    "ra",
                    "scenario 2 [0.50000] (1)",
                    "ra",
                    "",
                    "historical parameters priors (1,0)",
                    "ra A UN[0.05,0.95,0.0,0.0]",
                    "",
                    "loci description (1)",
                    "1 <A> G1 from 1",
                    "",
                    "scenario ra " + " ".join(names) + "\n",
                ]
            )
        )
    obs = np.vstack([obs, obs]) if len(obs) == 1 else obs
    np.savetxt(base + ".obs.txt", obs, fmt="%.7f", delimiter="  ", header="  ".join(names), comments="", newline="  \n")
    t = np.zeros(n, [("s", "<i4"), ("p", "<f4"), ("x", "<f4", (len(names),))])
    t["s"], t["p"], t["x"] = y + 1, ra, x
    with open(base + ".bin", "wb") as h:
        h.write(struct.pack("<7i", n, 2, int((y == 0).sum()), int((y == 1).sum()), 1, 1, len(names)))
        h.write(t.tobytes())


def _abcranger(base, out, threads, *options):
    f = base + out + ".predictions"
    if os.path.exists(f):
        os.remove(f)
    cmd = [ABCRANGER, "-h", base + ".header.txt", "-r", base + ".bin", "-b", base + ".obs.txt", "-o", base + out]
    with open(base + out + ".log", "w") as log:
        code = subprocess.run(
            cmd + ["-j", str(threads)] + [str(x) for x in options], stdout=log, stderr=subprocess.STDOUT
        )
    if code.returncode or not os.path.exists(f):
        sys.exit("abcranger failed: see " + base + out + ".log")
    with open(f) as h:
        return [line.split() for line in h.read().strip().split("\n")]


def votes(base, threads, trees, seed):
    """Share of votes for the first history, for each observed data set."""
    z = np.array(_abcranger(base, "_v", threads, "-t", trees, "-s", seed)[1:], float)
    return z[:, 1] / z[:, 1:3].sum(1)


def estimate_ra(base, threads, trees, history):
    """Local share of ancestry: median, 5% and 95% quantiles."""
    out = _abcranger(
        base, "_ra", threads, "--parameter", "ra", "--chosenscen", history, "--noob", 500, "-t", trees, "-s", 1
    )
    row = [y for y in out if y and y[0] == "1"][0][-5:]
    return [float(x) for x in row[1:4]]


def read_pool(base, histories):
    """Pool files, and history and ra of every simulation in the same order."""
    files = [f for s in histories for f in sorted(glob.glob(f"{base}/pool/{s}_*.bin"))]
    if not files:
        sys.exit("empty pool: " + base)
    ra = [np.load(f[:-4] + ".npy")[:, m.PARAMETERS.index("ra")] for f in files]
    history = np.concatenate([[os.path.basename(f)[0]] * len(r) for f, r in zip(files, ra)])
    return files, history, np.concatenate(ra)
