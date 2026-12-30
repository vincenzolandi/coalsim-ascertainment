#!/usr/bin/env python3
"""Check that match_frequencies.py follows the same rule as the C programs. Give one or more .snp12 files (simulated data in Zenodo)."""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "scripts"))
import tempfile

from common import *
from match_frequencies import match, quotas as share_of

copies = 2 * np.array(SAMPLES)
done = 0
for path in sys.argv[1:]:
    x = read_snps(path)
    for name, mask in MASK.items():
        col = [i for i in range(5) if mask >> i & 1]
        f = x[:, col] / copies[col]
        share = share_of(f)
        assert np.abs(share - np.array(quotas(path, mask), float)).max() < 1e-7, (path, name)
        # quotas of the first half of the SNPs, applied to all: pool_stats must be able to use exactly the SNPs chosen here
        half = len(x) // 2
        share = share_of(f[:half])
        keep = match(f, share, half)
        assert len(keep) == half
        with tempfile.TemporaryDirectory() as w:
            write_snps(w + "/kept.snp12", x[keep])
            line = f"Q {half} {mask} " + " ".join(f"{q:.10f}" for q in share)
            c = statistics([line], [w + "/kept.snp12"], w + "/st", 1, 1)[0, 0]
            p = observed(w + "/kept.snp12")
        assert np.allclose(c, p, atol=1e-6, rtol=1e-5), (path, name)
        done += 1
print(done, "comparisons with the C programs: all equal")
