#!/bin/bash
# Every step on a very small scale (a few minutes). The numbers have no scientific meaning.
set -e
cd "$(dirname "$0")/.."
PY=${PYTHON:-python3}
T=$(mktemp -d)
trap 'rm -rf "$T"' EXIT
make
$PY scripts/1_make_pool.py --block 0 --n 20 --k 3000 --base "$T"
for j in 0 1 2; do
  $PY scripts/2_make_data.py --job $j --pool 500 --loci 40 --base "$T"
  $PY scripts/2_make_data.py --design sheep2 --job $j --pool 500 --loci 40 --base "$T"
done
for d in main sheep2; do
  $PY scripts/3_analyse.py --design $d --batch 0 --threads 2 --trees 30 --files 3 --base "$T"
done
$PY scripts/4_collect.py --base "$T" --out "$T/results"
echo "TEST PASSED"
