#!/usr/bin/env python3
"""The frequency correction alone, for SNPs from any simulator and for any number of breeds. Needs only NumPy.

From Python:
    share = quotas(observed)                        # share of the observed SNPs in each MAF class
    keep = match(simulated, share, nsnp)            # rows of the simulated SNPs to keep
    keep is None if the simulated SNPs are too few in some class: simulate more of them.

From the command line:
    match_frequencies.py observed.csv simulated.csv accepted.csv [--breeds LOCAL,SRC1] [--nsnp 5000]

Input: one row per SNP and one column per breed, with the frequency (0 to 1) of the same allele in every breed. In the CSV files the first line
holds the names of the breeds. Apply the same filters, such as MAF >= 0.05 over all animals, to observed and simulated SNPs before the correction.

The MAF of a SNP is that of the mean of its frequencies in the chosen breeds. Give the breeds with --breeds, or pass only their columns. in the
paper two breeds close to the histories under test were the best choice. Use the correction to choose between histories, not to estimate
shares of ancestry.
"""

import argparse
import sys

import numpy as np


def maf_class(frequency, classes=10):
    """MAF class (0 to classes - 1) of every SNP."""
    f = np.asarray(frequency, float)
    if f.ndim == 1:
        f = f[:, None]
    if not np.isfinite(f).all() or f.min() < 0 or f.max() > 1:
        raise ValueError("frequencies must be between 0 and 1, without missing values")
    q = f.mean(1)
    q = np.minimum(q, 1 - q)
    # the small term keeps a MAF of exactly 0.05, 0.10... in the upper class despite rounding
    return np.minimum((q * 2 * classes + 1e-9).astype(int), classes - 1)


def quotas(observed, classes=10):
    """Share of the observed SNPs in each MAF class."""
    return np.bincount(maf_class(observed, classes), minlength=classes) / len(observed)


def numbers(share, nsnp):
    """SNPs to accept in each class. Rounding differences go to the largest class."""
    n = (np.asarray(share) * nsnp + 0.5).astype(int)
    n[n.argmax()] += nsnp - n.sum()
    return n


def match(simulated, share, nsnp):
    """Rows of the simulated SNPs to keep: in each class the first ones, until its quota is full. None if a class has too few SNPs."""
    c = maf_class(simulated, len(share))
    wanted = numbers(share, nsnp)
    if (np.bincount(c, minlength=len(share)) < wanted).any():
        return None
    return np.sort(np.concatenate([np.where(c == k)[0][:n] for k, n in enumerate(wanted)]))


def _read(path):
    with open(path) as h:
        names = [x.strip() for x in h.readline().split(",")]
    return names, np.loadtxt(path, delimiter=",", skiprows=1, ndmin=2)


def main():
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("observed")
    a.add_argument("simulated")
    a.add_argument("accepted")
    a.add_argument("--breeds", help="breeds that set the quotas, separated by commas (default: all)")
    a.add_argument("--nsnp", type=int, help="SNPs to accept (default: as many as observed)")
    o = a.parse_args()
    (names, x), (names2, y) = _read(o.observed), _read(o.simulated)
    if names != names2:
        sys.exit("the two files must have the same breeds in the same order")
    chosen = o.breeds.split(",") if o.breeds else names
    if set(chosen) - set(names):
        sys.exit("unknown breeds: " + ", ".join(sorted(set(chosen) - set(names))))
    col = [names.index(b) for b in chosen]
    share, nsnp = quotas(x[:, col]), o.nsnp or len(x)
    keep = match(y[:, col], share, nsnp)
    have, want = np.bincount(maf_class(y[:, col]), minlength=len(share)), numbers(share, nsnp)
    print("MAF class   wanted   simulated")
    for k in range(len(share)):
        print(f"{k * 0.05:.2f}-{(k + 1) * 0.05:.2f} {want[k]:8d} {have[k]:11d}{'   too few' if have[k] < want[k] else ''}")
    if keep is None:
        sys.exit("not enough simulated SNPs in some class: simulate more of them")
    with open(o.simulated) as h:
        lines = h.read().splitlines()
    with open(o.accepted, "w") as h:
        h.write("\n".join([lines[0]] + [lines[1 + i] for i in keep]) + "\n")
    print(len(keep), "SNPs written to", o.accepted)


if __name__ == "__main__":
    main()
