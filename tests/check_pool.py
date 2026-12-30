#!/usr/bin/env python3
"""Check that coalsim_pool + pool_stats give the statistics of coalsim, without the correction and with the two-breed correction.

For each parameter set both routes simulate 5,000 SNPs. Prints the correlation of each statistic over the parameter sets and the mean difference
in standard deviations. Takes a few minutes. Use: tests/check_pool.py [parameter sets per history, default 20]
"""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "scripts"))
import tempfile

from common import *

n = int(sys.argv[1]) if len(sys.argv) > 1 else 20
NSNP = 5000
# quotas of a typical array: few rare SNPs
QUOTAS = "0.02 0.06 0.10 0.11 0.13 0.11 0.12 0.115 0.11 0.125".split()
rows = []
for s in "ABC":
    for row in m.draw(np.random.default_rng([7, m.SEED[s]]), n, s):
        rows.append(f"{m.HISTORY[s]} " + " ".join(f"{x:.7g}" for x in row) + "\n")
text = "".join(rows)
with tempfile.TemporaryDirectory() as w:
    with open(w + "/quotas.txt", "w") as h:
        h.write("\n".join(QUOTAS) + "\n")
    with open(w + "/pool.bin", "wb") as h:
        cmd = [ROOT + "/bin/coalsim_pool", "15000", "0.05", "1", *SAMPLES_TXT, "0", "3", "12", "3", "3"]
        subprocess.run(cmd, input=text.encode(), stdout=h, check=True)
    lines = [f"N {NSNP}", f"Q {NSNP} {MASK['two_breeds']} " + " ".join(QUOTAS)]
    pooled = statistics(lines, [w + "/pool.bin"], w + "/st", 2, 1)
    ok = True
    for k, (name, extra) in enumerate((("no correction", []), ("two-breed correction", [w + "/quotas.txt"]))):
        cmd = [ROOT + "/bin/coalsim", str(NSNP), "0.05", "3", *SAMPLES_TXT, *extra]
        out = subprocess.run(cmd, input=text, capture_output=True, text=True, check=True).stdout.strip().split("\n")
        direct = np.array([line.split() if line != "NA" else [np.nan] * NSTAT for line in out], float)
        good = np.isfinite(direct).all(1) & np.isfinite(pooled[:, k]).all(1)
        a, b = direct[good], pooled[good, k].astype(float)
        v = (a.std(0) > 1e-9) & (b.std(0) > 1e-9)
        r = np.array([np.corrcoef(a[:, i], b[:, i])[0, 1] for i in np.where(v)[0]])
        shift = np.abs((a - b).mean(0)[v] / a.std(0)[v])
        print(
            f"{name}: {good.sum()} parameter sets, {v.sum()} statistics, median r {np.median(r):.3f}, largest mean difference {shift.max():.2f} SD"
        )
        ok &= np.median(r) > 0.98
sys.exit(not ok)
