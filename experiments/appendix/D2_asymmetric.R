# Table D.2. Optional third argument limits repetitions for an isolated short run.
args <- commandArgs(trailingOnly = TRUE)
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
script <- gsub("~+~", " ", script, fixed = TRUE)
here <- dirname(normalizePath(script))
source(file.path(here, "../../R/fit.R"))
source(file.path(here, "comparators.R"))
out <- if (length(args)) args[1] else file.path(here, "../../output/appendix/D2")
workers <- if (length(args) >= 2L) as.integer(args[2]) else 1L
stopifnot(length(args) <= 3L, is.finite(workers), workers >= 1L)
if (length(args) == 3L && as.integer(args[3]) != 1000L)
  out <- file.path(out, paste0("partial_", args[3]))
dir.create(out, recursive = TRUE, showWarnings = FALSE)
RNGversion("4.0.3")

m <- 5000L
pi_true <- 0.1
alpha <- 0.05
B <- 2000L
reps <- if (length(args) == 3L) as.integer(args[3]) else 1000L
stopifnot(reps >= 1L, reps <= 1000L)
weights <- c(0.7, 0.3)
sds <- c(1, 0.5)
tail_cut <- 6
make_design <- function(common_mean) {
  means <- c(common_mean, 5)
  mu_g <- sum(weights * means)
  var_g <- sum(weights * (sds^2 + (means - mu_g)^2))
  log_first <- function(x) log(weights[1]) + common_mean * x - common_mean^2 / 2
  log_second <- function(x) log(weights[2] / sds[2]) - 1.5 * x^2 + 20 * x - 50
  oracle_score <- function(x) {
    a <- log_first(x)
    b <- log_second(x)
    pmax(a, b) + log1p(exp(-abs(a - b)))
  }
  working_score <- function(x) dnorm(x, mu_g, sqrt(var_g), log = TRUE) - dnorm(x, log = TRUE)
  mixture_density <- function(x, i = NULL) {
    weights[1] * dnorm(x, means[1], sds[1]) + weights[2] * dnorm(x, means[2], sds[2])
  }
  valley <- -Inf
  if (common_mean < 0) {
    # On z <= 6, (20-3z)*L2(z) / (1.5*L1(z)) increases from zero
    # past one. The two LR terms have opposite slopes and a single minimum.
    derivative_balance <- function(z) log((20 - 3*z) / (-common_mean)) + log_second(z) - log_first(z)
    valley <- uniroot(derivative_balance, c(0, tail_cut), tol = 1e-13)$root
  }
  list(means = means, mu_g = mu_g, var_g = var_g, center_g = -mu_g / (var_g - 1),
       oracle_score = oracle_score, working_score = working_score, mixture_density = mixture_density,
       valley = valley)
}
design <- make_design(-1.5)
design_name <- "opposite_directions"
stopifnot(all.equal(design$mu_g, 0.45), all.equal(design$var_g, 9.6475))

# Each fold uses a constant prior. Its calibration numerator therefore pools
# all n*B independent null draws. Generate their joint interval counts with a
# multinomial, retaining the same null sample for all three rho comparisons.
# Below 6 the oracle LR is monotone or has a single minimum. Above 6
# generate actual null draws, covering any further changes of direction.
invert_branch <- function(target, lo, hi, score, increasing) {
  if (!length(target)) return(numeric())
  lo <- rep_len(lo, length(target))
  hi <- rep_len(hi, length(target))
  for (i in seq_len(50L)) {
    mid <- (lo + hi) / 2
    move_right <- (score(mid) < target) == increasing
    lo[move_right] <- mid[move_right]
    hi[!move_right] <- mid[!move_right]
  }
  (lo + hi) / 2
}
make_grid <- function(x, design) {
  score <- design$oracle_score
  scores <- score(x)
  valley <- design$valley
  oracle_left <- rep(valley, length(x))
  oracle_right <- pmin(x, tail_cut)
  if (is.infinite(valley)) {
    for (i in which(x > tail_cut & scores < score(tail_cut))) {
      low <- min(-12, -abs(x[i]))
      while (score(low) > scores[i]) low <- 2 * low
      oracle_right[i] <- uniroot(function(z) score(z) - scores[i], c(low, tail_cut), tol = 1e-13)$root
    }
  } else {
    above_min <- scores > score(valley)
    left_obs <- x <= valley
    oracle_left[left_obs] <- x[left_obs]
    needs_left <- !left_obs & above_min
    mu <- design$means[1]
    low <- (scores[needs_left] - log(weights[1]) + mu^2 / 2) / mu - 1
    oracle_left[needs_left] <- invert_branch(scores[needs_left], low, valley, score, FALSE)
    oracle_right[] <- tail_cut
    right_obs <- x > valley & x <= tail_cut
    oracle_right[right_obs] <- x[right_obs]
    needs_right <- !right_obs & above_min & scores < score(tail_cut)
    oracle_right[needs_right] <- invert_branch(scores[needs_right], valley, tail_cut, score, TRUE)
    oracle_left[!above_min] <- oracle_right[!above_min] <- valley
  }
  reflected <- 2 * design$center_g - x
  left <- pmin(x, reflected, tail_cut)
  right <- pmin(pmax(x, reflected), tail_cut)
  cuts <- sort(unique(c(-Inf, oracle_left, oracle_right, left, right, tail_cut)))
  lo <- head(cuts, -1L)
  hi <- tail(cuts, -1L)
  # Preserve precision for intervals in either tail.
  probs <- ifelse(lo > 0, pnorm(lo, lower.tail = FALSE) - pnorm(hi, lower.tail = FALSE),
                  pnorm(hi) - pnorm(lo))
  probs <- c(probs, pnorm(tail_cut, lower.tail = FALSE))
  stopifnot(all(probs >= 0), abs(sum(probs) - 1) < 1e-12)
  list(cuts = cuts, probs = probs, oracle = scores, working = design$working_score(x),
       oracle_left = match(oracle_left, cuts), oracle_right = match(oracle_right, cuts),
       left = match(left, cuts), right = match(right, cuts), design = design)
}

exceedances <- function(grid, cum_body, tail_draws) {
  n_body <- tail(cum_body, 1L)
  o <- cum_body[grid$oracle_left] + n_body - cum_body[grid$oracle_right]
  w <- cum_body[grid$left] + n_body - cum_body[grid$right]
  for (z in tail_draws) {
    o <- o + (grid$design$oracle_score(z) >= grid$oracle)
    w <- w + (grid$design$working_score(z) >= grid$working)
  }
  list(oracle = o, working = w)
}

sample_null_counts <- function(grid, n_draws) {
  counts <- as.vector(rmultinom(1L, n_draws, grid$probs))
  n_tail <- tail(counts, 1L)
  tail_draws <- qnorm(runif(n_tail) * pnorm(tail_cut, lower.tail = FALSE), lower.tail = FALSE)
  exceedances(grid, c(0L, cumsum(head(counts, -1L))), tail_draws)
}

select_rho <- function(score, counts, prior, draws_per_test) {
  ord <- order(score, decreasing = TRUE)
  ok <- which((1 - prior) * counts[ord] <= alpha * draws_per_test * seq_along(ord))
  if (!length(ok)) return(rep(FALSE, length(score)))
  score >= score[ord[max(ok)]]
}

validate_calibration <- function(design) {
  # Compare pooled counts with every literal comparison, including deliberately
  # large z on all branches of the oracle likelihood ratio.
  x <- c(-5.1, -4.1, -3.1, -1, 0.1, 0.8, 1.4, 2.9, 4.8, 5.8, 6.1, 6.7, 7.9, 9.3, 11)
  z <- c(seq(-7.02, 5.98, by = 0.1), 6.04, 6.68, 7.13, 8.81, 10.14)
  grid <- make_grid(x, design)
  literal_counts <- function(z) {
    body <- z[z <= tail_cut]
    cum_body <- vapply(grid$cuts, function(cut) sum(body <= cut), integer(1))
    ans <- exceedances(grid, cum_body, z[z > tail_cut])
    for (name in c("oracle", "working")) {
      score <- if (name == "oracle") design$oracle_score else design$working_score
      exact <- vapply(score(x), function(t) sum(score(z) >= t), integer(1))
      stopifnot(all(ans[[name]] == exact))
    }
    ans
  }
  literal_counts(z)
  set.seed(417031L)
  b <- 61L
  split <- rep(1:2, length.out = length(x))
  null <- matrix(rnorm(length(x) * b), nrow = length(x))
  null[1:4, 1] <- c(6.3, 7.2, 8.5, 10.2)
  total <- literal_counts(as.vector(null))
  g <- normal_g(design$mu_g, sqrt(design$var_g))
  original <- rho_oracle(x, pi_true, design$mixture_density, alpha, b, null)$de
  stopifnot(identical(select_rho(grid$oracle, total$oracle, pi_true, b), original))
  original_known <- rho_oracle(x, pi_true, g, alpha, b, null)$de
  stopifnot(identical(select_rho(grid$working, total$working, pi_true, b), original_known))
  original_split <- rho_fixed_g(x, g, alpha, b, split, null)$de
  for (j in 1:2) {
    test <- which(split == j)
    counts <- literal_counts(as.vector(null[test, , drop = FALSE]))
    prior <- storey_pi(two_sided_p(x[-test]))
    stopifnot(identical(select_rho(grid$working[test], counts$working[test], prior, b),
                        original_split[test]))
  }
}

one_rep <- function(rep_id) {
  # Slot 13 follows the twelve symmetric Table D.4 settings in the R1 seed grid.
  seed <- 12000000L + 101L * rep_id + 13L
  set.seed(seed)
  theta <- rbinom(m, 1L, pi_true)
  component <- 1L + rbinom(m, 1L, weights[2])
  x <- rnorm(m, theta * design$means[component], ifelse(theta == 1L, sds[component], 1))
  split <- sample(rep(1:2, each = m / 2L))
  grid <- make_grid(x, design)
  p <- two_sided_p(x)
  full_oracle <- full_working <- integer(m)
  fitted <- logical(m)
  priors <- numeric(2L)
  for (j in 1:2) {
    test <- which(split == j)
    counts <- sample_null_counts(grid, length(test) * B)
    full_oracle <- full_oracle + counts$oracle
    full_working <- full_working + counts$working
    priors[j] <- storey_pi(p[-test])
    fitted[test] <- select_rho(grid$working[test], counts$working[test], priors[j], B)
  }
  decisions <- list(
    BH_two_sided = bh_rule(p, alpha)$de,
    BH_one_sided = bh_rule(pnorm(x, lower.tail = FALSE), alpha)$de,
    Gaussian_split_Storey = fitted,
    Gaussian_known_pi = select_rho(grid$working, full_working, pi_true, B),
    Oracle = select_rho(grid$oracle, full_oracle, pi_true, B)
  )
  raw <- do.call(rbind, lapply(names(decisions), function(method) {
    de <- decisions[[method]]
    data.frame(design = design_name, rep = rep_id, seed = seed, n_signal = sum(theta), V = sum(de & theta == 0L),
               S = sum(de & theta == 1L), method_metrics(method, de, theta))
  }))
  k <- sum(decisions$Oracle)
  work_top <- head(order(grid$working, decreasing = TRUE), k)
  paired <- data.frame(design = design_name, rep = rep_id, seed = seed, oracle_k = k,
                       displaced_at_oracle_k = k - sum(decisions$Oracle[work_top]),
                       spearman = cor(grid$working, grid$oracle, method = "spearman"),
                       oracle_minus_gaussian_power = raw$power[raw$method == "Oracle"] -
                         raw$power[raw$method == "Gaussian_known_pi"],
                       storey_fold_1 = priors[1], storey_fold_2 = priors[2],
                       gaussian_bh_two_sided_spearman = cor(grid$working, abs(x), method = "spearman"))
  list(raw = raw, paired = paired)
}

invisible(validate_calibration(design))
message("Literal null counts and reference rejection rules agree for the validation draws.")
if (.Platform$OS.type == "windows") workers <- 1L
input <- seq_len(reps)
res <- parallel::mclapply(input, one_rep, mc.cores = workers, mc.set.seed = FALSE)
stopifnot(all(vapply(res, function(row) is.list(row) && !is.null(row$paired), logical(1))))
raw <- do.call(rbind, lapply(res, "[[", "raw"))
paired <- do.call(rbind, lapply(res, "[[", "paired"))
se <- function(x) sd(x) / sqrt(length(x))
summarize_method <- function(d) {
  data.frame(design = d$design[1], method = d$method[1], replications = nrow(d), FDR = mean(d$fdp), SE_FDR = se(d$fdp),
             mFDR = sum(d$V) / sum(d$rejections), power = mean(d$power), SE_power = se(d$power),
             mean_R = mean(d$rejections))
}
summary <- do.call(rbind, lapply(unique(raw$method), function(method) {
  summarize_method(raw[raw$method == method, ])
}))
stopifnot(nrow(raw) == 5L * reps, nrow(paired) == reps, all(summary$replications == reps),
          identical(paired$rep, input), all(raw$seed == 12000000L + 101L * raw$rep + 13L),
          all(paired$seed == 12000000L + 101L * paired$rep + 13L),
          !anyDuplicated(raw[c("rep", "method")]), all(raw$S + raw$V == raw$rejections),
          all(raw$S <= raw$n_signal), !anyNA(raw), !anyNA(paired), all(paired$displaced_at_oracle_k >= 0L))
paired_summary <- data.frame(design = design_name, replications = reps, mean_spearman = mean(paired$spearman),
                             reps_changed_top_k = sum(paired$displaced_at_oracle_k > 0),
                             mean_displaced = mean(paired$displaced_at_oracle_k),
                             oracle_minus_gaussian_power = mean(paired$oracle_minus_gaussian_power),
                             SE_paired_power = se(paired$oracle_minus_gaussian_power),
                             mean_gaussian_bh_two_sided_spearman = mean(paired$gaussian_bh_two_sided_spearman))
labels <- c(BH_two_sided = "Two-sided BH", BH_one_sided = "One-sided BH",
            Gaussian_split_Storey = "Matched Gaussian, split-sample",
            Gaussian_known_pi = "Matched Gaussian, known $\\pi$", Oracle = "Oracle mixture, known $\\pi$")
stopifnot(identical(summary$method, names(labels)))
fmt <- function(x, digits) formatC(x, digits = digits, format = "f", decimal.mark = ".")
power_text <- fmt(summary$power, 5)
data_driven <- summary$method %in% c("BH_two_sided", "BH_one_sided", "Gaussian_split_Storey")
best <- data_driven & summary$power == max(summary$power[data_driven])
power_text[best] <- paste0("\\textbf{", power_text[best], "}")
rows <- paste0(labels, " & ", fmt(summary$FDR, 4), " & ", power_text, " \\\\")
tex <- c(
  "% Table D.2, asymmetric mixture",
  paste0("\\def\\AsymRows{", paste(rows, collapse = "\n"), "}"),
  paste0("\\def\\AsymRankCor{", fmt(paired_summary$mean_spearman, 3), "}"),
  paste0("\\def\\AsymBHRankCor{", fmt(paired_summary$mean_gaussian_bh_two_sided_spearman, 3), "}"),
  paste0("\\def\\AsymPowerGap{", fmt(100 * paired_summary$oracle_minus_gaussian_power, 2), "}")
)
for (k in c("replicates", "paired", "summary", "paired_summary", "tex")) {
  is_tex <- k == "tex"
  path <- file.path(out, if (is_tex) "asymmetric_mixture.tex" else paste0("asymmetric_mixture_", k, ".csv"))
  temp <- tempfile(tmpdir = out)
  if (is_tex) writeLines(tex, temp) else {
    value <- switch(k, replicates = raw, paired = paired, summary = summary, paired_summary = paired_summary)
    write.csv(value, temp, row.names = FALSE)
  }
  stopifnot(file.rename(temp, path))
}
print(summary, row.names = FALSE, digits = 6)
print(paired_summary, row.names = FALSE, digits = 6)
