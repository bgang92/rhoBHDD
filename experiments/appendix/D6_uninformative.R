settings <- expand.grid(mu = c(4, 4.5, 5, 5.5), pi = c(0.01, 0.02, 0.03))
grid <- merge(settings, data.frame(rep = seq_len(1000L)), by = NULL)
one_dataset <- function(z, id) {
  setting_id <- match(paste(z$mu, z$pi),
                      paste(settings$mu, settings$pi))
  seed <- 23000000L + as.integer(z$rep) * 101L + setting_id
  set.seed(seed)
  m <- 5000L
  pi_true <- z$pi
  mu_true <- z$mu
  side <- matrix(rnorm(m), m, 1L)
  theta <- rbinom(m, 1L, pi_true)
  x <- rnorm(m, theta * mu_true, 1)
  split <- sample(rep(1:2, each = m / 2L))
  bh <- bh_rule(two_sided_p(x), 0.05)$de
  oracle <- rho_oracle(x, pi_true, normal_g(mu_true, 1), 0.05, 2000L)$de
  dd <- rho_dd(x, side, side, 0.05, 1000L, split)$de
  out <- rbind(method_metrics("BH", bh, theta),
               method_metrics("rhoBH.OR", oracle, theta),
               method_metrics("rhoBH.DD", dd, theta))
  data.frame(mu = mu_true, pi = pi_true, rep = z$rep, seed = seed, out, row.names = NULL)
}
