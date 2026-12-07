# Fit the reference implementation with a balanced two-fold split by default.
rho_bh_dd <- function(x, s_pi = NULL, s_f = s_pi, alpha = 0.05, B = 1000L,
                      split = NULL, null_draws = NULL) {
  if (!is.numeric(x) || !is.null(dim(x)) || length(x) < 4L || any(!is.finite(x)))
    stop("x must be a finite numeric vector with at least four test statistics")
  n <- length(x)
  if (!is.numeric(alpha) || length(alpha) != 1L || !is.finite(alpha) ||
      alpha <= 0 || alpha >= 1) stop("alpha must be between zero and one")
  if (!is.numeric(B) || length(B) != 1L || !is.finite(B) || B < 1 ||
      B > .Machine$integer.max || B != floor(B)) stop("B must be a positive integer")
  covariates <- function(s) {
    if (is.null(s)) return(matrix(0, nrow = n, ncol = 1L))
    s <- as.matrix(s)
    if (!is.numeric(s) || nrow(s) != n || ncol(s) < 1L || any(!is.finite(s)))
      stop("covariates must have one finite numeric row per statistic")
    s
  }
  s_pi <- covariates(s_pi)
  s_f <- covariates(s_f)
  if (!is.null(split) && (length(split) != n || any(!split %in% 1:2) ||
                            sum(split == 1L) < 2L || sum(split == 2L) < 2L))
    stop("split must assign at least two tests to each fold using 1 and 2")
  if (!is.null(null_draws) && (!is.matrix(null_draws) || !is.numeric(null_draws) ||
      !identical(dim(null_draws), c(n, as.integer(B))) || any(!is.finite(null_draws))))
    stop("null_draws must be a finite numeric matrix of dimension length(x) by B")
  fit <- rho_dd(x, s_pi, s_f, alpha, B, split, null_draws)
  list(reject = fit$de, n_rejected = fit$nr, pi_hat = fit$pi_hat,
       split = fit$split, folds = fit$folds)
}
