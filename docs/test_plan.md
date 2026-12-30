# Plan of the test

English version of the working plan, with the neutral names of the paper. The plan was written on 29 December 2026, before the calculations. Additions are dated. It followed a pilot of 100 data sets and
1,500 simulations per history.

## Question

When the animals used to design an array are unknown, is it enough to impose the observed allele frequencies on the simulations to choose correctly between two histories?

## Data of known history

- 450 sets of five breeds simulated with msprime, not with coalsim: 150 for each of histories A, B and C.
- Each set is read as sequence data and through virtual arrays, with the same number of SNPs, up to 5,000. Three arrays take SNPs with MAF ≥ 0.20 in 12 discovery animals: source 1 only; four breeds of the study; two breeds outside the study.
- **Added on 29 December, 12:20, before any result: a fourth array that imitates the 50K sheep array.** Two thirds of the SNPs from six animals of six breeds, read about 0.5 times each, both alleles seen in at least two animals. One third from 60 animals, ten of each of the same breeds, MAF ≥ 0.10. The number of breeds and the threshold are our simplifications. Averages are over the four arrays.

## Treatments

None (MAF ≥ 0.05 only); ten MAF classes from two breeds (local breed and source 1), from five breeds, or from source 1 only; known discovery panel (first two arrays). All use the same 10,000 simulations per history.

## Measures fixed in advance

1. **Main.** Share of histories recognised, two-breed correction against none, mean of the arrays, A–C and A–B separately (Wilcoxon signed-rank test, paired by set).
2. **Lean.** Share of A recognised minus share of the other history recognised. Do the other corrections reduce it without recognising fewer histories? 95% bootstrap interval.
3. Distance from the known panel and from uncorrected sequence data.
4. **Harm.** On sequence data the correction must not cost more than 5 points.
5. Local share of ancestry: error, bias and coverage of the 5–95% interval.
6. Share of observed statistics in the central 95% of the simulations of the true history.

**Rule.** Another correction is recommended instead of the two-breed one only if it reduces the lean (interval excludes zero) and recognises no more than 2 points fewer histories.

**Added on 29 December, evening, before the results of the main test: a closer copy of the sheep array (`sheep2`).** The design document of the array (Dalrymple, 2009) gives MAF ≥ 0.20 for the second group. This array uses that threshold and 60 animals of 15 breeds. Same 450 parameter sets, new genealogies. It is reported separately, does not enter the averages and does not change the rule.

Everything is reported, whatever the outcome.

## Known limits

Three histories, sample sizes of one study, SNPs chosen for being common. coalsim draws one SNP per genealogy without weighting by its length, as DIYABC does; the data simulated with msprime are weighted.

## Outcome (30 December 2026)

The two-breed correction raised recognition from 70% to 90% (A–C) and 91% (A–B); neither of the others met the rule. On `sheep2`, from 68% and 66% to 91% and 91%. Added after the results, and not planned: recognition of history B by size of the late contribution.
