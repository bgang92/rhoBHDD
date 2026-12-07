library(rhoBHDD)
set.seed(812)
x <- c(rnorm(30), rnorm(10, 4))
side <- rnorm(40)
fold <- rep(1:2, 20)
draws <- matrix(rnorm(40 * 64), 40)
fit <- rho_bh_dd(x, side, B = 64, split = fold, null_draws = draws)
again <- rho_bh_dd(x, side, B = 64, split = fold, null_draws = draws)
pooled <- rho_bh_dd(x, B = 64, split = fold, null_draws = draws)
stopifnot(identical(fit, again), length(fit$reject) == 40,
          fit$n_rejected == sum(fit$reject), all(fit$pi_hat > 0 & fit$pi_hat < 1),
          identical(pooled, rho_bh_dd(x, rep(0, 40), B = 64, split = fold, null_draws = draws)),
          inherits(try(rho_bh_dd(x, split = rep(1, 40)), silent = TRUE), "try-error"))
