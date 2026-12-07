grid <- expand.grid(variance = c(0.5, 0.75, 1, 1.25, 1.5, 2), rep = 1:1000)
one_dataset <- function(z, id) {
  seed <- 51000000L + as.integer(z$rep) * 101L + match(z$variance, unique(grid$variance))
  set.seed(seed)
  theta <- rbinom(5000, 1, 0.1)
  x <- rnorm(5000, 2.5 * theta, 1)
  split <- sample(rep(1:2, each = 2500))
  bh <- bh_rule(two_sided_p(x), 0.05)$de
  oracle <- rho_oracle(x, 0.1, normal_g(2.5, 1), 0.05, 2000L)$de
  working <- rho_fixed_g(x, normal_g(2.5, sqrt(z$variance)),
                         0.05, 1000L, split)$de
  out <- rbind(method_metrics("BH", bh, theta),
               method_metrics("rhoBH.OR", oracle, theta),
               method_metrics("rhoBH", working, theta))
  data.frame(variance = z$variance, rep = z$rep, seed = seed, out, row.names = NULL)
}
