rho_oracle <- function(x, pi_true, g_density, alpha = 0.05, B = 2000L,
                       null_draws = NULL) {
  m <- length(x)
  pi_true <- rep_len(pi_true, m)
  gobs <- vapply(seq_len(m), function(i) g_density(x[i], i), numeric(1))
  rho <- dnorm(x) / pmax(gobs, .Machine$double.xmin)
  w <- pi_true / (1 - pi_true)
  qobs <- rho / w
  if (is.null(null_draws)) null_draws <- matrix(rnorm(m * B), m, B)
  rho0_fun <- function(i) {
    y <- null_draws[i, ]
    dnorm(y) / pmax(g_density(y, i), .Machine$double.xmin)
  }
  weighted_rho_threshold(qobs, pi_true, rho0_fun, alpha)
}

rho_fixed_g <- function(x, g_density, alpha = 0.05, B = 1000L,
                        split = NULL, null_draws = NULL) {
  m <- length(x)
  if (is.null(split)) split <- sample(rep(1:2, length.out = m))
  p <- two_sided_p(x)
  de <- rep(FALSE, m)
  pi_all <- numeric(m)
  folds <- vector("list", 2)
  for (fold in 1:2) {
    test <- which(split == fold)
    train <- which(split != fold)
    pi_hat <- rep(storey_pi(p[train]), length(test))
    pi_all[test] <- pi_hat
    gobs <- g_density(x[test])
    rho <- dnorm(x[test]) / pmax(gobs, .Machine$double.xmin)
    qobs <- rho / (pi_hat / (1 - pi_hat))
    rho0_fun <- function(i) {
      y <- if (is.null(null_draws)) rnorm(B) else null_draws[test[i], ]
      dnorm(y) / pmax(g_density(y), .Machine$double.xmin)
    }
    folds[[fold]] <- weighted_rho_threshold(qobs, pi_hat, rho0_fun, alpha)
    de[test] <- folds[[fold]]$de
  }
  list(de = de, nr = sum(de), pi_hat = pi_all, split = split, folds = folds)
}

metrics <- function(de, theta) {
  c(fdp = sum(de & !as.logical(theta)) / max(sum(de), 1),
    power = sum(de & as.logical(theta)) / max(sum(theta), 1),
    rejections = sum(de))
}

method_metrics <- function(name, de, theta) {
  data.frame(method = name, as.list(metrics(de, theta)), check.names = FALSE)
}

mean_pairwise_jaccard <- function(sets) {
  B <- length(sets)
  vals <- numeric(B * (B - 1) / 2)
  k <- 0L
  for (i in seq_len(B - 1L)) for (j in (i + 1L):B) {
    k <- k + 1L
    u <- union(sets[[i]], sets[[j]])
    vals[k] <- if (!length(u)) 1 else length(intersect(sets[[i]], sets[[j]])) / length(u)
  }
  c(jaccard_mean = mean(vals), jaccard_sd = sd(vals))
}

normal_g <- function(mean, sd) function(x, i = NULL) dnorm(x, mean, sd)

mixture_g <- function(a, sigma) function(x, i = NULL) {
  0.5 * dnorm(x, -a, sigma) + 0.5 * dnorm(x, a, sigma)
}
