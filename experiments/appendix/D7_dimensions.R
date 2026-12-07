dimensions <- c(6, 12, 18, 24, 30, 36)
grid <- expand.grid(d = dimensions, rep = seq_len(1000L))
one_dataset <- function(z, id) {
  setting_id <- match(z$d, dimensions)
  seed <- 24000000L + as.integer(z$rep) * 101L + setting_id
  set.seed(seed)
  m <- 5000L
  d <- as.integer(z$d)
  h <- d / 2L
  s <- matrix(rnorm(m * d), m, d)
  u <- rowSums(s[, seq_len(h), drop = FALSE]) / sqrt(h)
  v <- rowSums(s[, (h + 1L):d, drop = FALSE]) / sqrt(h)
  pi_true <- 0.2 * plogis(u)
  mu_true <- 5 * plogis(v)
  theta <- rbinom(m, 1L, pi_true)
  x <- rnorm(m, theta * mu_true, 1)
  split <- sample(rep(1:2, each = m / 2L))
  bh <- bh_rule(two_sided_p(x), 0.05)$de
  oracle <- rho_oracle(x, pi_true,
                       function(y, i) dnorm(y, mu_true[i], 1), 0.05, 2000L)$de
  dd_fit <- rho_dd(x, s, s, 0.05, 1000L, split, cache_kernels = TRUE)
  dd <- dd_fit$de
  out <- rbind(method_metrics("BH", bh, theta),
               method_metrics("rhoBH.OR", oracle, theta),
               method_metrics("rhoBH.DD", dd, theta))
  data.frame(d = d, rep = z$rep, seed = seed, out,
             pi_hat_mean = mean(dd_fit$pi_hat),
             pi_true_mean = mean(pi_true), row.names = NULL)
}
