# coalsim-ascertainment

Code, results and test of the paper

> Landi V, Saleh MS, Ciani E. **Reducing SNP Array Bias in Approximate Bayesian Computation When the Array Design Is Unknown.** (submitted)

SNP arrays favour common variants. Simulations that ignore this can choose the wrong population history. *coalsim* simulates independent SNPs and
accepts them only in the allele frequency classes seen in the real data. It needs no information on how the array was designed. This repository holds the simulator
and the test described in the paper: 450 data sets of known history, read as sequence data and through imitations of commercial arrays.

**All data here are simulated. No genotypes of real animals are included.**

## Main result

Share of histories recognised (chance is 50%), mean of four simulated arrays:

| Comparison | No correction | Correction from two breeds | Sequence data, no correction |
|---|---|---|---|
| A or C | 70% | 90% | 93% |
| A or B | 70% | 91% | 95% |

The correction overestimates ancestry shares. **Use it to choose between histories, not to estimate shares.**

## Contents

| Folder | Content |
|---|---|
| `src/` | Simulator and statistics in C, without external libraries |
| `scripts/` | The test, step by step (Python) |
| `condor/` | HTCondor files used on the cluster |
| `analysis/` | Tables and figures of the paper |
| `results/` | Results of every data set, tables of the paper |
| `figures/` | Figures of the paper |
| `examples/` | The correction with msprime, on three breeds |
| `tests/` | Quick test of all steps; checks of the pool and of the Python correction against the C programs |
| `docs/test_plan.md` | Measures and rules written before the results |

## Requirements

- Linux, a C compiler and `make`
- Python 3.10 or later: `pip install -r requirements.txt`
- [abcranger](https://github.com/diyabc/abcranger) for the random forests. Put it in the `PATH` or set `export ABCRANGER=/path/to/abcranger`

## Quick start

```bash
make                            # builds bin/coalsim, bin/coalsim_pool, bin/pool_stats
tests/run_test.sh               # every step on a very small scale, a few minutes
python3 analysis/1_tables.py    # tables of the paper from the results in this repository
python3 analysis/2_figure_1.py results/maf_classes_example.csv figures/Figure_1.png
python3 analysis/3_figure_2.py figures/Figure_2.png
python3 analysis/4_figure_3.py results/recognition.csv figures/Figure_3.png
python3 analysis/5_figure_S1.py figures/Figure_S1.png
```

`analysis/` needs only Python, not abcranger.

## Which part do you need?

| Your case | What to use |
|---|---|
| Any breeds, any simulator: you only need the correction | `scripts/match_frequencies.py` (next section) |
| Five breeds and histories like ours, with other sizes, dates or shares | *coalsim*: change the priors in `scripts/models.py` |
| Other histories in *coalsim* | change the events in `src/coalsim.c` (the lines `V`, `MG` and `SP`: change of size, merge, cross) |

The code is free to use, change and redistribute (MIT licence).

## The correction alone, with any simulator

`scripts/match_frequencies.py` needs only Python and NumPy. It takes the allele frequencies of the observed and of the simulated SNPs, for any number of breeds:

```python
from match_frequencies import quotas, match
share = quotas(observed)              # SNPs in rows, breeds that set the quotas in columns
keep = match(simulated, share, 5000)  # rows of the simulated SNPs to keep, or None if they are too few
```

or, with two CSV files that have one row per SNP and one column per breed:

```bash
python3 scripts/match_frequencies.py observed.csv simulated.csv accepted.csv --breeds LOCAL,SRC1
```

Repeat it for every simulation, then compute your summary statistics on the accepted SNPs. `examples/msprime_example.py` is a complete example with three breeds, and runs in a few seconds.
`tests/check_match.py` checks that the rule is the same as in the C programs.

## Use *coalsim* on your data

```bash
# 100 parameter sets of history A, drawn from the priors
python3 -c "import sys; sys.path.insert(0,'scripts'); import numpy as np, models as m; [print(m.HISTORY['A'], *x) for x in m.draw(np.random.default_rng(1), 100, 'A')]" > parameters.txt
bin/coalsim -quotas mydata.snp > quotas.txt                                   # frequency classes of the real data
bin/coalsim 5000 0.05 1 22 24 40 40 40 quotas.txt < parameters.txt > sim.txt  # 5,000 SNPs, MAF >= 0.05, seed 1, animals per breed
bin/coalsim -obs mydata.snp > observed.txt                                    # the same 145 statistics of the real data
```

`mydata.snp` is in the SNP format of DIYABC, with five populations. The three histories are written in the C code (`src/coalsim.c`): another study needs its own
histories there.

The programs accept at most 127 animals per breed, because counts are stored in one byte.

## Repeat the whole test

| Step | Command | Jobs |
|---|---|---|
| 1. Reference simulations | `scripts/1_make_pool.py --block B` | B = 0–99 |
| 2. Data of known history | `scripts/2_make_data.py --job J` | J = 0–449 |
| 3. Comparison | `scripts/3_analyse.py --batch L` | L = 0–149, after 1 and 2 |
| 4. Closer copy of the sheep array | steps 2 and 3 with `--design sheep2` | as above |
| 5. Collect | `scripts/4_collect.py` | 1 |

Working files go to `run/`. On a cluster: `mkdir -p log; condor_submit condor/1_pool.sub`, and so on. All jobs can be restarted.

**Reproducibility.** The seeds are fixed, and steps 1 and 2 give the same files again with the same versions of the software. abcranger gives slightly different votes in
repeated runs even with the same seed, so step 3 can differ a little from the published values.

## Names used in the results

- **Histories.** A: the crossbred breed received males of source 1 in every generation. B: as A, then males of source 2. C: source 2 from the beginning.
- **Breeds.** 1 crossbred, 2 local, 3 source 1, 4 source 2, 5 fifth breed.
- **Data.** `sequence`; arrays with SNPs discovered in `one` breed (source 1), in `four` breeds of the study, in two breeds `outside` the study; `sheep` and `sheep2`, two imitations of
  the 50K sheep array.
- **Treatments.** `none`; frequencies taken from `two_breeds` (local breed and source 1), `five_breeds` or `one_breed` (source 1); `known_panel`, the true discovery animals.

`results/votes_*.csv`, one row per data set, reading, treatment and comparison: `votes_A` share of votes for history A; `correct` 1 if the true history had more than half of the votes; `stats_in_95`
share of statistics in the central 95% of the simulations of the true history; `ra` true local share, with its estimate (`ra_median`) and 90% interval (`ra_q05`, `ra_q95`).
`results/data_sets.csv`: parameters of each data set, explained in `scripts/models.py`.
`results/agreement_with_diyabc.csv`: 100 matched simulations of *coalsim* and DIYABC, without the correction, made for the companion study.

## Simulated data

The 450 data sets (allele counts and heterozygotes by breed) are too large for GitHub and are archived in Zenodo: [DOI to be added]. Copy their folder `data` into `run/` to start from step 3, after step 1. The 30,000 reference simulations (about 5 GB) are not archived, because step 1 makes the same files again.

## Authorship of the code

The code was written and tested by Claude (Anthropic), an artificial intelligence system, at the request and under the direction of Vincenzo Landi. It was checked against DIYABC and msprime, as described in the paper.
The authors of the paper take responsibility for it.

## Licence and citation

MIT licence (`LICENSE`). To cite, see `CITATION.cff`.
