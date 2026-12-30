#!/usr/bin/env python3
"""Step 1. Reference simulations with coalsim_pool: up to 15,000 uncorrected SNPs for each parameter set.

The paper uses blocks 0 to 99, 100 parameter sets per history and block. Can be restarted.
"""

import argparse

from common import *

a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
a.add_argument("--block", type=int, required=True)
a.add_argument("--n", type=int, default=100, help="parameter sets per history")
a.add_argument("--histories", default="ABC")
a.add_argument("--k", type=int, default=15000, help="SNPs per parameter set")
a.add_argument("--base", default=ROOT + "/run", help="working folder")
o = a.parse_args()
os.makedirs(o.base + "/pool", exist_ok=True)

for s in o.histories:
    f = f"{o.base}/pool/{s}_{o.block:03d}"
    if os.path.exists(f + ".bin"):
        print("already done", f)
        continue
    par = m.draw(np.random.default_rng([20261230, o.block, m.SEED[s]]), o.n, s)
    text = "".join(f"{m.HISTORY[s]} " + " ".join(f"{x:.7g}" for x in row) + "\n" for row in par)
    seed = 880000000 + 1000 * o.block + m.SEED[s]
    # discovery animals: 3 in the local breed, 12 in source 1, 3 in source 2, 3 in the fifth breed
    cmd = [ROOT + "/bin/coalsim_pool", str(o.k), "0.05", str(seed), *SAMPLES_TXT, "0", "3", "12", "3", "3"]
    with open(f + ".tmp", "wb") as h:
        subprocess.run(cmd, input=text.encode(), stdout=h, check=True)
    with open(f + ".tmp", "rb") as h:
        b = h.read()
    i, sizes = 0, []
    while i < len(b):
        k = struct.unpack_from("<i", b, i)[0]
        i += 4 + 12 * k
        sizes.append(k)
    assert len(sizes) == o.n and i == len(b)
    np.save(f + ".npy", par)
    os.replace(f + ".tmp", f + ".bin")
    print(f, "simulations", o.n, "SNPs: minimum", min(sizes), "median", int(np.median(sizes)), flush=True)
print("POOL BLOCK DONE", o.block)
