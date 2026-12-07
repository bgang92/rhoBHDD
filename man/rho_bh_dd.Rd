\name{rho_bh_dd}
\alias{rho_bh_dd}
\title{Data-driven rho-BH multiple testing}
\description{Uses two-fold cross-fitting to estimate covariate-dependent non-null proportions and alternative densities, and calibrates the resulting weighted density ratios with standard normal draws.}
\usage{
rho_bh_dd(x, s_pi = NULL, s_f = s_pi, alpha = 0.05, B = 1000L,
          split = NULL, null_draws = NULL)
}
\arguments{
\item{x}{Numeric vector of signed test statistics with standard normal null distribution.}
\item{s_pi}{Optional numeric vector or matrix of covariates for the non-null proportion. Rows correspond to tests in \code{x}. The default gives equal covariate weights.}
\item{s_f}{Covariates for the alternative density. Defaults to \code{s_pi}. Supply \code{NULL} to use pooled density weights.}
\item{alpha}{Nominal false discovery rate, strictly between zero and one.}
\item{B}{Number of null Monte Carlo draws per test.}
\item{split}{Optional vector of fold labels 1 and 2. Each fold needs at least two tests. By default a random balanced split is drawn.}
\item{null_draws}{Optional numeric matrix with one row per test and \code{B} independent standard normal draws in each row.}
}
\details{Training-fold two-sided p-values determine the kernel Storey threshold by BH at level 0.9. Both the fitted prior and the alternative density enter the weighted testing rule. Each fold uses only the opposite fold to fit these functions. Set the R seed before calling for reproducible splits and draws. Supplying both a split and null draws fixes both sources of randomness.}
\value{A list with the logical rejection vector \code{reject}, its count \code{n_rejected}, the held-out fitted non-null proportions \code{pi_hat}, the fold labels \code{split}, and a list \code{folds}. Each fold records decisions \code{de}, their number \code{nr}, weighted scores \code{q} in test order, and estimated false discovery proportions \code{fdp} in increasing score order.}
\examples{
set.seed(19)
s <- rnorm(80)
nonnull <- rbinom(80, 1, plogis(s - 1))
x <- rnorm(80, 3 * nonnull)
fit <- rho_bh_dd(x, s_pi = s, B = 100)
which(fit$reject)
}
