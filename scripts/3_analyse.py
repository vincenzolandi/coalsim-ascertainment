#!/usr/bin/env python3
"""Step 3. Compare each data set with the pool, under every treatment.

Treatments: none; MAF quotas from two breeds (local breed and source 1), from five breeds, or from one breed (source 1); known discovery panel (only for
the arrays 'one' and 'four'). Comparisons: A-C for data simulated under A or C, A-B for data simulated under A or B.
The paper uses batches 0 to 149 of three data sets, for --design main and for --design sheep2. Can be restarted.
"""

import argparse
import json
import shutil
import time

from common import *

a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
a.add_argument("--batch", type=int, required=True)
a.add_argument("--per", type=int, default=3, help="data sets per batch")
a.add_argument("--design", choices=("main", "sheep2"), default="main")
a.add_argument("--threads", type=int, default=4)
a.add_argument("--trees", type=int, default=500)
a.add_argument("--files", type=int, default=300, help="pool files expected (blocks x 3)")
a.add_argument("--base", default=ROOT + "/run", help="working folder")
o = a.parse_args()
READINGS = ("sequence", "one", "four", "outside", "sheep") if o.design == "main" else ("sheep2",)
OUT = f"{o.base}/votes_{o.design}"
os.makedirs(OUT, exist_ok=True)
start = time.time()
jobs = [j for j in range(o.batch * o.per, (o.batch + 1) * o.per) if not os.path.exists(f"{OUT}/{j:04d}.json")]
if not jobs:
    print("already done")
    sys.exit()
work = f"{OUT}/work_{o.batch:03d}"
os.makedirs(work, exist_ok=True)
files, HISTORY, RA = read_pool(o.base, "ABC")
assert len(files) == o.files, f"incomplete pool: {len(files)} files of {o.files}"
info, keys, lines = {}, [], []
for j in jobs:
    with open(f"{o.base}/data/{j:04d}_{o.design}.json") as h:
        info[j] = json.load(h)
    for z in READINGS:
        for k, line in treatments(f"{o.base}/data/{j:04d}_{z}.snp12", {"one": 0, "four": 1}.get(z)):
            keys.append((j, z, k))
            lines.append(line)
X = statistics(lines, files, work + "/st", 990000000 + 100 * o.batch, o.threads)
assert len(X) == len(HISTORY)
print("statistics ready", X.shape, round(time.time() - start), "s", flush=True)

for j in jobs:
    true, ra = info[j]["history"], info[j]["parameters"]["ra"]
    res = {"job": j, "history": true, "ra": ra, "snps": info[j]["snps"], "results": []}
    for c, (job, z, k) in enumerate(keys):
        if job != j:
            continue
        obs = observed(f"{o.base}/data/{j:04d}_{z}.snp12")
        for alt in {"A": "CB", "C": "C", "B": "B"}[true]:
            i = np.where(np.isin(HISTORY, ["A", alt]) & np.isfinite(X[:, c]).all(1))[0]
            x, y = X[i, c].astype(float), (HISTORY[i] != "A").astype(int)
            h = x[y == (true != "A")]  # simulations of the true history
            rank = ((h < obs).mean(0) + (h <= obs).mean(0)) / 2
            x, oo = prepare(x, obs)
            b = work + "/t"
            write_reftable(b, x, y, RA[i], oo)
            v = float(votes(b, o.threads, o.trees, 1)[0])
            e = {
                "data": z,
                "treatment": k,
                "comparison": "A-" + alt,
                "simulations": int(len(i)),
                "votes_A": v,
                "correct": bool((v > 0.5) == (true == "A")),
                "stats_in_95": float(((rank >= 0.025) & (rank <= 0.975)).mean()),
            }
            if (true, alt) != ("A", "B") and k in ("none", "two_breeds", "known_panel"):
                est = estimate_ra(b, o.threads, o.trees * 3 // 5, 2 if true != "A" else 1)
                e["ra_median"], e["ra_q05"], e["ra_q95"] = est
            res["results"].append(e)
    with open(f"{OUT}/{j:04d}.tmp", "w") as h:
        json.dump(res, h)
    os.replace(f"{OUT}/{j:04d}.tmp", f"{OUT}/{j:04d}.json")
    print("data set", j, true, round(time.time() - start), "s", flush=True)
shutil.rmtree(work, ignore_errors=True)
print("BATCH DONE", o.batch, round(time.time() - start), "s")
