grid <- expand.grid(mu = c(2, 2.5, 3, 3.5, 4), rep = 1:1000)
one_dataset <- function(z, id) {
  seed <- 52000000L + as.integer(z$rep) * 101L + match(z$mu, unique(grid$mu))
  set.seed(seed)
  theta <- rbinom(5000, 1, 0.1)
  signs <- sample(c(-1, 1), 5000, replace = TRUE)
  x <- rnorm(5000, theta * signs * z$mu, 1)
  split <- sample(rep(1:2, each = 2500))
  side <- matrix(0, 5000, 1)
  bh <- bh_rule(two_sided_p(x), 0.05)$de
  oracle <- rho_oracle(x, 0.1, mixture_g(z$mu, 1), 0.05, 2000L)$de
  dd <- rho_dd(x, side, side, 0.05, 1000L, split)$de
  out <- rbind(method_metrics("BH", bh, theta),
               method_metrics("rhoBH.OR", oracle, theta),
               method_metrics("rhoBH.DD", dd, theta))
  data.frame(mu = z$mu, rep = z$rep, seed = seed, out, row.names = NULL)
}
