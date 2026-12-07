# rhoBHDD

R implementation and replication code for *A Unified Multiple Testing Framework based on ρ-values*, by Bowen Gang, Shenghao Qin and Yin Xia. The package tests signed statistics with a standard normal null. Its two-fold procedure can use different covariates to estimate the non-null proportion and the alternative density.

## Install and use the R package

Download this repository with **Code → Download ZIP** and extract it, or use Git. Run the following from the repository root. The R package requires R 4.0 or later and uses packages supplied with R.

```sh
git clone https://github.com/bgang92/rhoBHDD.git
cd rhoBHDD
R CMD INSTALL .
```

```r
library(rhoBHDD)
set.seed(19)
s <- rnorm(80)
nonnull <- rbinom(80, 1, plogis(s - 1))
x <- rnorm(80, 3 * nonnull)

fit <- rho_bh_dd(x, s_pi = s, alpha = 0.05, B = 1000)
which(fit$reject)
fit$n_rejected
mean(fit$pi_hat)
```

Use `rho_bh_dd(x)` for the covariate-free procedure. Use `s_pi` for the prior covariates and `s_f` for the density covariates. By default both fits use `s_pi`. A prespecified two-fold assignment and a matrix of null draws can be passed to `split` and `null_draws`. See `?rho_bh_dd` for dimensions, defaults and return values.

## Reproduce the paper

The computational supplement uses R and Python. From the repository root, with Rscript on your PATH and Python 3.11 installed, create an environment once.

```sh
python3.11 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
```

On Windows use `.venv\Scripts\activate`. The package check and replication scripts were tested with R 4.5.1 and Python 3.11. The Python dependencies are pinned in `requirements.txt`.

| Goal | Command |
| --- | --- |
| Check input and reference file checksums | `python reproduce.py verify` |
| Rebuild the published tables and MWAS figure from individual records | `python reproduce.py tables` |
| Generate one original dataset from each main simulation design and fit all eleven methods | `python reproduce.py smoke` |
| Rerun all main simulations | `python reproduce.py simulations --workers 2` |
| Rerun the complete MWAS analysis from the supplied OTU summaries | `python reproduce.py mwas --workers 2` |
| Rerun one appendix experiment, for example Table D.6 | `python reproduce.py appendix --table D6 --workers 2` |
| Rerun all eight appendix experiments | `python reproduce.py appendix --workers 2` |
| Rerun the entire paper | `python reproduce.py all --workers 2` |

The full appendix is computationally intensive. Each worker needs its own memory for density fits and Monte Carlo samples. The full runs save checkpoints. For distributed jobs assign disjoint dataset ranges using the instructions below. Add `--output PATH` to choose a different output directory.

After `tables`, open `output/from-records/main/figures/figure1.pdf`. The simulation results and the two MWAS tables are in `output/from-records/main/results/`. All eight appendix tables are in `output/from-records/appendix/Table_D*.csv`. Fresh fits write to `output/main/` and `output/appendix/`. The MWAS PDF and the simulation table rows can also be regenerated after fresh fits.

## Where each experiment lives

| Printed item | Experiment | Source |
| --- | --- | --- |
| Tables 1 and 2 | Bivariate side information, moderate and strong effects, 20 settings × 100 datasets | [Design and seeds](experiments/main/code/design.py), [methods](experiments/main/code/methods.py), [simulation runner](experiments/main/code/run_simulations.py), [CAMT](experiments/main/code/run_camt.py) |
| Table 3 | Univariate block design, 10 settings × 100 datasets | [Design and seeds](experiments/main/code/design.py), [simulation runner](experiments/main/code/run_simulations.py) |
| Figure 1 | MWAS, 100 paired sign vectors, partitions and calibration samples, six methods at 20 levels | [Analysis](experiments/main/code/run_real.py), [seed generator](experiments/main/code/real_seed.R), [figure](experiments/main/code/render.py) |
| Table 4 | MWAS, 100 sign vectors with partition and calibration draws held fixed | [Sign sensitivity analysis](experiments/main/code/run_real.py) |
| Table 5 | MWAS, fitted non-null count and proportion across 20 partitions | [Split sensitivity analysis](experiments/main/code/run_real.py) |
| D.1 | Working density has the wrong direction, 6 × 1,000 datasets | [D1_wrong_direction.R](experiments/appendix/D1_wrong_direction.R) |
| D.2 | Misspecified shape, 1,000 datasets with alternative 0.7 N(−1.5, 1) + 0.3 N(5, 0.5²) | [D2_asymmetric.R](experiments/appendix/D2_asymmetric.R) |
| D.3 | Extreme sparsity, 5 × 1,000 datasets | [D3_sparse.R](experiments/appendix/D3_sparse.R) |
| D.4 | Misspecified working variance, 6 × 1,000 datasets | [D4_variance.R](experiments/appendix/D4_variance.R) |
| D.5 | Symmetric alternatives, 5 × 1,000 datasets | [D5_symmetric.R](experiments/appendix/D5_symmetric.R) |
| D.6 | Uninformative covariate, 12 × 1,000 datasets, each with 5,000 tests | [D6_uninformative.R](experiments/appendix/D6_uninformative.R) |
| D.7 | Covariate dimensions 6, 12, 18, 24, 30 and 36, each with 1,000 datasets | [D7_dimensions.R](experiments/appendix/D7_dimensions.R) |
| D.8 | Split stability, 10 settings × 10 datasets × 100 splits | [D8_split_stability.R](experiments/appendix/D8_split_stability.R) |

The [replication guide](experiments/README.md) gives the seeds, input provenance, output columns and commands for individual dataset ranges. The individual reference records are in [reference/](reference/).

## Attribution

Released under the GNU General Public License, version 2. The CAMT comparator adapts Jun Chen's CAMT implementation under the same license. Its source retains the attribution and bibliographic references. [License](LICENSE) · [CAMT source and attribution](experiments/main/code/camt.R) · [upstream CAMT](https://github.com/jchen1981/CAMT)
