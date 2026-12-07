settings <- rbind(data.frame(setting = "signal_strength", parameter = c(2, 2.5, 3, 3.5, 4)),
                  data.frame(setting = "block_sparsity", parameter = c(0.5, 0.6, 0.7, 0.8, 0.9)))
grid <- merge(settings, data.frame(dataset = 1:10), by = NULL)
one_dataset <- function(z, id) {
  ii <- id
  set.seed(55000000L + ii * 100L + z$dataset)
  pis <- rep(0.01, 5000)
  blocks <- c(1001:1200, 2001:2200, 3001:3200, 4001:4200)
  if (z$setting == "signal_strength") {
    pis[c(1001:1200, 2001:2200)] <- 0.9
    pis[c(3001:3200, 4001:4200)] <- 0.6
    mu <- z$parameter
  } else {
    pis[blocks] <- z$parameter
    mu <- 3
  }
  theta <- rbinom(5000, 1, pis)
  x <- rnorm(5000, theta * mu, 1)
  side <- matrix(seq_len(5000), 5000, 1)
  fixed_dd_null <- matrix(rnorm(5000 * 1000), 5000, 1000)
  fixed_or_null <- matrix(rnorm(5000 * 2000), 5000, 2000)
  bh_de <- bh_rule(two_sided_p(x), 0.05)$de
  or_de <- rho_oracle(x, pis, normal_g(mu, 1), 0.05, 2000L, fixed_or_null)$de
  split_seeds <- 55000000L + ii * 1000L + 1:100
  dd_runs <- lapply(split_seeds, function(ss) {
    set.seed(ss)
    sp <- sample(rep(1:2, each = 2500))
    rho_dd(x, side, side, 0.05, 1000L, sp, fixed_dd_null)$de
  })
  method_row <- function(name, sets) {
    mets <- do.call(rbind, lapply(sets, metrics, theta = theta))
    jac <- mean_pairwise_jaccard(lapply(sets, which))
    data.frame(setting = z$setting, parameter = z$parameter, dataset = z$dataset,
               method = name, fdp = mean(mets[, "fdp"]),
               power = mean(mets[, "power"]),
               jaccard_mean = jac[1], jaccard_sd = jac[2])
  }
  summary <- rbind(method_row("BH", rep(list(bh_de), 100)),
                   method_row("rhoBH.OR", rep(list(or_de), 100)),
                   method_row("rhoBH.DD", dd_runs))
  summary$seed <- 55000000L + id * 100L + z$dataset
  split_rows <- lapply(seq_along(dd_runs), function(k) {
    decisions <- list(BH = bh_de, rhoBH.OR = or_de, rhoBH.DD = dd_runs[[k]])
    do.call(rbind, lapply(names(decisions), function(method) {
      reject <- decisions[[method]]
      data.frame(setting = z$setting, parameter = z$parameter, dataset = z$dataset,
                 grid_id = id, split = k, split_seed = split_seeds[k], method = method,
                 n_signal = sum(theta), rejections = sum(reject),
                 V = sum(reject & theta == 0), S = sum(reject & theta == 1))
    }))
  })
  list(dataset = summary, splits = do.call(rbind, split_rows))
}
