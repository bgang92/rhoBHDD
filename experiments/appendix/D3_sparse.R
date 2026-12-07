grid <- expand.grid(pi = c(0.001, 0.0025, 0.005, 0.0075, 0.01), rep = 1:1000)
one_dataset <- function(z, id) {
  seed <- 21000000L + as.integer(z$rep) * 101L + match(z$pi, unique(grid$pi))
  set.seed(seed)
  theta <- rbinom(5000, 1, z$pi)
  x <- rnorm(5000, 4 * theta, 1)
  split <- sample(rep(1:2, each = 2500))
  side <- matrix(0, 5000, 1)
  bh <- bh_rule(two_sided_p(x), 0.05)$de
  oracle <- rho_oracle(x, z$pi, normal_g(4, 1), 0.05, 2000L)$de
  dd <- rho_dd(x, side, side, 0.05, 10000L, split)$de
  out <- rbind(method_metrics("BH", bh, theta),
               method_metrics("rhoBH.OR", oracle, theta),
               method_metrics("rhoBH.DD", dd, theta))
  data.frame(pi = z$pi, rep = z$rep, seed = seed, out, row.names = NULL)
}
