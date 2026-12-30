#!/usr/bin/env python3
"""Step 4. Collect the results of all data sets in three tables: votes_main.csv, votes_sheep2.csv and data_sets.csv."""

import argparse
import csv
import glob
import json
import os

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
a = argparse.ArgumentParser(description=__doc__)
a.add_argument("--base", default=ROOT + "/run", help="working folder")
a.add_argument("--out", default=ROOT + "/results")
o = a.parse_args()
os.makedirs(o.out, exist_ok=True)
VOTES = "job history ra snps data treatment comparison simulations votes_A correct stats_in_95 ra_median ra_q05 ra_q95".split()


def load(path):
    with open(path) as h:
        return json.load(h)


def number(x):
    return f"{x:.6g}" if isinstance(x, float) else int(x) if isinstance(x, bool) else x


def save(name, columns, rows):
    with open(f"{o.out}/{name}", "w", newline="") as h:
        w = csv.DictWriter(h, columns, restval="", lineterminator="\n")
        w.writeheader()
        w.writerows({k: number(v) for k, v in r.items()} for r in rows)
    print(name, len(rows), "rows")


for design in ("main", "sheep2"):
    rows = []
    for f in sorted(glob.glob(f"{o.base}/votes_{design}/*.json")):
        e = load(f)
        rows += [{**{k: e[k] for k in ("job", "history", "ra", "snps")}, **r} for r in e["results"]]
    if rows:
        save(f"votes_{design}.csv", VOTES, rows)

rows = []
for f in sorted(glob.glob(f"{o.base}/data/*_main.json")):
    e = load(f)
    rows.append(
        {
            "job": e["job"],
            "history": e["history"],
            "snps": e["snps"],
            "genealogies": e["genealogies"],
            **e["parameters"],
        }
    )
if rows:
    save("data_sets.csv", list(rows[0]), rows)
