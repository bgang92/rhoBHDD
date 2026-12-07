grid <- expand.grid(a = c(-2.5, -2, -1.5, -1, -0.5, 0), rep = 1:1000)
one_dataset <- function(z, id) {
  seed <- 11000000L + as.integer(z$rep) * 101L + match(z$a, unique(grid$a))
  set.seed(seed)
  theta <- rbinom(5000, 1, 0.1)
  x <- rnorm(5000, 2.5 * theta, 1)
  split <- sample(rep(1:2, each = 2500))
  bh <- bh_rule(two_sided_p(x), 0.05)$de
  oracle <- rho_oracle(x, 0.1, normal_g(2.5, 1), 0.05, 2000L)$de
  working <- rho_fixed_g(x, normal_g(z$a, 1), 0.05, 2000L, split)$de
  out <- rbind(method_metrics("BH", bh, theta),
               method_metrics("rhoBH.OR", oracle, theta),
               method_metrics("rhoBH", working, theta))
  data.frame(a = z$a, rep = z$rep, seed = seed, out, row.names = NULL)
}
