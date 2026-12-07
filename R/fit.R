# Normal-reference covariance bandwidth for the covariate kernel.
hns <- function(s) {
  d <- ncol(s)
  (4 / (nrow(s) * (d + 2)))^(2 / (d + 4)) * stats::var(s)
}

# R 4.4 changed the FFT density grid. The numerical study used the earlier grid.
reference_density <- function(...) {
  if (getRversion() >= "4.4.0") stats::density(..., old.coords = TRUE)
  else stats::density(...)
}
K_AJD_FOR_HNS <- 7

clamp <- function(x, lower = 1e-16, upper = 1 - 1e-16) {
  pmin(pmax(x, lower), upper)
}

bh_rule <- function(p, alpha) {
  m <- length(p)
  ord <- order(p)
  ok <- which(p[ord] <= alpha * seq_len(m) / m)
  reject <- rep(FALSE, m)
  if (!length(ok)) return(list(de = reject, nr = 0L, th = 1))
  k <- max(ok)
  reject[p <= p[ord[k]]] <- TRUE
  list(de = reject, nr = sum(reject), th = p[ord[k]])
}

two_sided_p <- function(x) 2 * pnorm(-abs(x))

# This is the original paper's Storey tuning rule: tau is the BH threshold at
# level 0.9. When BH makes no rejection, use the lower truncation bound.
storey_pi <- function(p) {
  tau <- bh_rule(p, 0.9)$th
  if (tau >= 1) return(1e-16)
  pi0 <- sum(p >= tau) / (length(p) * (1 - tau))
  clamp(1 - min(pi0, 1))
}

dmvn_rows <- function(x, mean, sigma) {
  x <- as.matrix(x)
  mean <- as.numeric(mean)
  d <- ncol(x)
  R <- tryCatch(chol(sigma), error = function(e) NULL)
  if (is.null(R)) {
    sigma <- sigma + diag(1e-7, d)
    R <- chol(sigma)
  }
  z <- sweep(x, 2, mean, "-") %*% backsolve(R, diag(d))
  exp(-0.5 * rowSums(z^2) - sum(log(diag(R))) - d * log(2 * pi) / 2)
}

kernel_weights <- function(target, train_s, H) {
  train_s <- as.matrix(train_s)
  delta <- sweep(train_s, 2, as.numeric(target), "-")
  w <- dmvn_rows(delta, rep(0, ncol(train_s)), H)
  w[!is.finite(w)] <- 0
  if (!any(w > 0)) w[] <- 1
  w
}

# Compute all Gaussian covariate-kernel weights with one factorization of H.
# The common normalizing constant is omitted because every downstream use
# normalizes kernel weights row-wise.
gaussian_kernel_matrix <- function(target_s, train_s, H) {
  target_s <- as.matrix(target_s)
  train_s <- as.matrix(train_s)
  d <- ncol(train_s)
  R <- tryCatch(chol(H), error = function(e) NULL)
  if (is.null(R)) R <- chol(H + diag(1e-7, d))
  inv_R <- backsolve(R, diag(d))
  target_z <- target_s %*% inv_R
  train_z <- train_s %*% inv_R
  distance2 <- outer(rowSums(target_z^2), rowSums(train_z^2), "+") -
    2 * tcrossprod(target_z, train_z)
  distance2[distance2 < 0] <- 0
  K <- exp(-0.5 * distance2)
  K[!is.finite(K)] <- 0
  empty <- rowSums(K) == 0
  if (any(empty)) K[empty, ] <- 1
  K
}

estimate_pi_kernel <- function(K, train_p) {
  tau <- bh_rule(train_p, 0.9)$th
  if (tau >= 1) return(rep(1e-16, nrow(K)))
  is_large <- train_p >= tau
  pi_hat <- 1 - rowSums(K[, is_large, drop = FALSE]) /
    ((1 - tau) * rowSums(K))
  clamp(pi_hat)
}

estimate_pi_side <- function(test_s, train_p, train_s, cores = 1L) {
  test_s <- as.matrix(test_s)
  train_s <- as.matrix(train_s)
  tau <- bh_rule(train_p, 0.9)$th
  if (tau >= 1) return(rep(1e-16, nrow(test_s)))
  H <- hns(train_s) * (1 / K_AJD_FOR_HNS)^(1 / ncol(train_s)) * K_AJD_FOR_HNS
  is_large <- train_p >= tau
  out <- unlist(parallel::mclapply(seq_len(nrow(test_s)), function(i) {
    si <- test_s[i, ]
    w <- kernel_weights(si, train_s, H)
    1 - sum(w[is_large]) / ((1 - tau) * sum(w))
  }, mc.cores = min(cores, nrow(test_s))))
  clamp(out)
}

weighted_rho_threshold <- function(qobs, pi_hat, rho0_fun, alpha, cores = 1L) {
  n <- length(qobs)
  ord <- order(qobs)
  sq <- qobs[ord]
  chunks <- split(seq_len(n), rep(seq_len(min(cores, n)), length.out = n))
  partial <- parallel::mclapply(chunks, function(ind) {
    ans <- numeric(n)
    for (i in ind) {
      w <- pi_hat[i] / (1 - pi_hat[i])
      q0 <- sort(rho0_fun(i) / w)
      tolerance <- 64 * .Machine$double.eps * pmax(abs(sq), .Machine$double.xmin)
      ans <- ans + (1 - pi_hat[i]) *
        findInterval(sq + tolerance, q0) / length(q0)
    }
    ans
  }, mc.cores = min(cores, length(chunks)))
  numerator <- Reduce(`+`, partial)
  fdp_hat <- numerator / seq_len(n)
  ok <- which(fdp_hat <= alpha)
  de <- rep(FALSE, n)
  if (length(ok)) de[qobs <= sq[max(ok)]] <- TRUE
  list(de = de, nr = sum(de), q = qobs, fdp = fdp_hat)
}

rho_dd <- function(x, s_pi, s_f, alpha = 0.05, B = 1000L,
                   split = NULL, null_draws = NULL, cores = 1L,
                   cache_kernels = FALSE) {
  m <- length(x)
  s_pi <- as.matrix(s_pi)
  s_f <- as.matrix(s_f)
  if (is.null(split)) split <- sample(rep(1:2, length.out = m))
  p <- two_sided_p(x)
  de <- rep(FALSE, m)
  pi_all <- numeric(m)
  fold_results <- vector("list", 2)
  for (fold in 1:2) {
    test <- which(split == fold)
    train <- which(split != fold)
    spi_train <- s_pi[train, , drop = FALSE]
    spi_test <- s_pi[test, , drop = FALSE]
    if (cache_kernels) {
      Hpi <- hns(spi_train) * (1 / K_AJD_FOR_HNS)^(1 / ncol(spi_train)) * K_AJD_FOR_HNS
      Kpi_test <- gaussian_kernel_matrix(spi_test, spi_train, Hpi)
      pi_test <- estimate_pi_kernel(Kpi_test, p[train])
      rm(Kpi_test)
      Kpi_train <- gaussian_kernel_matrix(spi_train, spi_train, Hpi)
      pi_train <- estimate_pi_kernel(Kpi_train, p[train])
      rm(Kpi_train)
    } else {
      pi_test <- estimate_pi_side(spi_test, p[train], spi_train, cores)
      pi_train <- estimate_pi_side(spi_train, p[train], spi_train, cores)
    }
    pi_all[test] <- pi_test
    sf_train <- s_f[train, , drop = FALSE]
    sf_test <- s_f[test, , drop = FALSE]
    Hf <- hns(sf_train) * (1 / K_AJD_FOR_HNS)^(1 / ncol(sf_train)) * K_AJD_FOR_HNS
    bw <- reference_density(x[train], from = min(x[train]) - 5,
                  to = max(x[train]) + 5, n = 1000)$bw
    if (cache_kernels) {
      Kf_train <- gaussian_kernel_matrix(sf_train, sf_train, Hf)
      marginal <- vapply(seq_along(train), function(j) {
        kw <- Kf_train[j, ]
        sum(kw * dnorm(x[train] - x[train[j]], sd = bw)) / sum(kw)
      }, numeric(1))
      rm(Kf_train)
    } else {
      marginal <- unlist(parallel::mclapply(seq_along(train), function(j) {
        kw <- kernel_weights(sf_train[j, ], sf_train, Hf)
        sum(kw * dnorm(x[train] - x[train[j]], sd = bw)) / sum(kw)
      }, mc.cores = min(cores, length(train))))
    }
    clfdr <- pmin((1 - pi_train) * dnorm(x[train]) /
                    pmax(marginal, .Machine$double.xmin), 1)
    alt_weight <- 1 - clfdr
    if (cache_kernels) {
      Kf_test <- gaussian_kernel_matrix(sf_test, sf_train, Hf)
      gobs <- vapply(seq_along(test), function(i) {
        kw <- Kf_test[i, ] * alt_weight
        if (!any(kw > 0)) kw[] <- 1
        kw <- kw / sum(kw)
        sum(kw * dnorm(x[train] - x[test[i]], sd = bw))
      }, numeric(1))
    } else {
      gobs <- unlist(parallel::mclapply(seq_along(test), function(i) {
        kw <- kernel_weights(sf_test[i, ], sf_train, Hf) * alt_weight
        if (!any(kw > 0)) kw[] <- 1
        kw <- kw / sum(kw)
        sum(kw * dnorm(x[train] - x[test[i]], sd = bw))
      }, mc.cores = min(cores, length(test))))
    }
    rho <- dnorm(x[test]) / pmax(gobs, .Machine$double.xmin)
    qobs <- rho / (pi_test / (1 - pi_test))
    rho0_fun <- function(i) {
      y <- if (is.null(null_draws)) rnorm(B) else null_draws[test[i], ]
      kw <- if (cache_kernels) Kf_test[i, ] * alt_weight else
        kernel_weights(sf_test[i, ], sf_train, Hf) * alt_weight
      if (!any(kw > 0)) kw[] <- 1
      model_weight <- kw / sum(kw)
      lo <- min(c(x[train], y)) * 1.1 - max(c(x[train], y)) * 0.1
      hi <- max(c(x[train], y)) * 1.1 - min(c(x[train], y)) * 0.1
      den <- reference_density(x[train], bw = bw, from = lo, to = hi, n = 1000,
                     weights = model_weight)
      gy <- approx(den$x, den$y, xout = y, rule = 2)$y
      dnorm(y) / pmax(gy, .Machine$double.xmin)
    }
    fold_results[[fold]] <- weighted_rho_threshold(qobs, pi_test, rho0_fun, alpha, cores)
    de[test] <- fold_results[[fold]]$de
    if (cache_kernels) {
      rm(Kf_test)
      gc(FALSE)
    }
  }
  list(de = de, nr = sum(de), pi_hat = pi_all, split = split,
       folds = fold_results)
}
