# Replication guide

Run commands from the repository root. The table numbers in filenames use the numbers printed in the manuscript. A full rerun starts from the generators or the supplied MWAS input. The `tables` command starts from individual reference records, checks their completeness, and recomputes the summaries and the figure.

## Section 3 simulations

Each dataset contains 5,000 hypotheses. Tables 1–2 vary signal strength across five values for each combination of effect size and signal density. Table 3 varies the signal mean in one panel and the within-block non-null probability in the other. Each cell uses 100 independent datasets. The random generator is NumPy PCG64 with `SeedSequence([260904, cell, rep, stream])`. Stream 0 generates data, stream 1 generates the fold assignment, and stream 2 generates the 1,000 null draws per test shared by both data-driven ρ-BH fits. Cell numbers and order appear in [design.py](main/code/design.py).

The eleven methods are two-sided and upper-tail BH, two-sided and upper-tail Storey-BH, two-sided CAMT, two-sided LAWS, Clfdr, e-BH, data-driven ρ-BH with and without covariates, and oracle ρ-BH. Both Storey-BH variants use the dataset mean of the fitted covariate-aware ρ-BH.DD non-null probabilities. The public R function evaluates the reference kernel fit. The Section 3–4 Python implementation evaluates the same ingredients on numerical grids for the large runs. The appendix drivers call the R reference implementation or the specified working-density rule for that experiment.

`simulation_replicates.csv.gz` contains one row per cell, replicate and method. Its integer columns are the number of signals, rejections, false rejections and true rejections. The CSV summary reports mean FDP, power, average rejections, and the ratio of total false to total rejections. `simulation_pi_replicates.csv` holds the fitted prior used for the paired Storey comparisons. The published table rows use percentages and bold the highest unrounded mean power among the data-driven methods within each column.

## Section 4 microbiome application

The [input file](main/data/mwas.csv.gz) contains 2,492 OTU rows in analysis order. The column `p` is the two-sided Wilcoxon rank-sum p-value for the sex comparison. The column `zero_count` is the OTU zero-count covariate used for smoothing. These are the numerical columns of the study's supplied `mwas.p.value.rds`. Row numbers identify OTUs throughout the code. This release starts at the OTU summaries. Participant-level counts and sex labels are upstream of this analysis. The source study is the American Gut Project (McDonald et al., 2018). [Study analysis repository](https://github.com/knightlab-analyses/american-gut-analyses)

For each OTU the analysis clips the two-sided p-value below at 10⁻⁸, transforms it to a normal magnitude and assigns an independent random sign. The same signed statistics and folds are used by the methods that require them. R's Mersenne-Twister, inversion-normal generator and rejection sampler fix the streams.

| Output | Seeds and quantities |
| --- | --- |
| Figure 1 | For runs i = 1,…,100, sign seed 64001000 + i, split seed 64002000 + i and null calibration seed 64003000 + i. BH, LAWS and CAMT use the two-sided p-values. All 12,000 rejection counts are recorded. |
| Table 4 | The 100 sign seeds above, a common partition and common null draws from seed 64000001. The mean Jaccard index averages all 4,950 pairs of rejection sets. |
| Table 5 | Split seed 32001000 + i for partitions i = 1,…,20. Each row records the sum and the mean of the fitted non-null probabilities. |

`mwas_sign_rejections.csv` records the 1-based row indices of the rejected OTUs. This supports a direct check of the Table 4 counts and the Jaccard index. The real-data replication command compares the new counts, memberships and split estimates with their reference files.

## Appendix D

The default R driver runs a complete table. For a short run or a cluster array, pass the first and last dataset IDs and optionally an output root. Each finished dataset is saved as an individual CSV, so the same range can be resumed. Give concurrent jobs disjoint ranges. D.8 also saves 300 method-by-split rows for every dataset.

```sh
Rscript --vanilla experiments/appendix/run.R D6 1 1 output/appendix
Rscript --vanilla experiments/appendix/run.R D6 2 20 output/appendix
```

Table D.2 has its own runner. Its third argument optionally limits the number of repetitions for a short check. Short checks write to a separate subdirectory.

```sh
Rscript --vanilla experiments/appendix/D2_asymmetric.R output/appendix/D2 1 3
Rscript --vanilla experiments/appendix/D2_asymmetric.R output/appendix/D2 2
```

The R drivers use the R 4.0.3 RNG conventions and preserve the density grid used in the experiments. For D.1 and D.3–D.7 the dataset seed is `base + 101 × rep + setting_id`, with the 1-based setting order in the experiment script. The respective bases for D.1, D.3, D.4, D.5, D.6 and D.7 are 11000000, 21000000, 51000000, 52000000, 23000000 and 24000000. D.2 uses `12000000 + 101 × rep + 13`. D.8 uses `55000000 + 100 × grid_id + dataset` for the generated data and `55000000 + 1000 × grid_id + split` for partitions 1–100.

In the appendix records, `V` is the number of false rejections, `S` is the number of true rejections and `n_signal` is the realized number of non-nulls. FDR is mean FDP over datasets, with FDP zero for an empty rejection set. Power averages `S / max(n_signal, 1)`. mFDR divides pooled false rejections by pooled rejections. For D.6, `pi_hat` is the dataset mean of the held-out local non-null probability estimates. The table reports its mean and sample standard deviation across the 1,000 datasets in each setting. In D.8, the summary first averages over the 100 splits of a dataset and then averages over the 10 datasets in a setting.

After all dataset ranges have finished, the following checks the keys, design seeds and count identities and writes one table. The same command accepts the `reference/appendix` directory as its input.

```sh
python experiments/appendix/summarize.py output/appendix output/appendix/tables D6
```
