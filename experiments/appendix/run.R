# Rscript --vanilla experiments/appendix/run.R D6 [first_id] [last_id] [output_root]
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1L || length(args) > 4L)
  stop("Usage: run.R {D1,D3,D4,D5,D6,D7,D8} [first] [last] [output_root]. See D2_asymmetric.R for D2.")
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
here <- dirname(normalizePath(gsub("~+~", " ", script, fixed = TRUE)))
files <- c(D1 = "wrong_direction", D3 = "sparse", D4 = "variance", D5 = "symmetric",
           D6 = "uninformative", D7 = "dimensions", D8 = "split_stability")
table <- match.arg(args[1], names(files))
source(file.path(here, "../../R/fit.R"))
source(file.path(here, "comparators.R"))
source(file.path(here, paste0(table, "_", files[[table]], ".R")))
RNGversion("4.0.3")
first <- if (length(args) >= 2L) as.integer(args[2]) else 1L
last <- if (length(args) >= 3L) as.integer(args[3]) else nrow(grid)
stopifnot(first >= 1L, last >= first, last <= nrow(grid))
out <- if (length(args) == 4L) args[4] else file.path(here, "../../output/appendix")
out <- file.path(out, table)
dir.create(out, recursive = TRUE, showWarnings = FALSE)
# Record the same cross-fitted estimates that generated the decisions.
reference_fit <- rho_dd
rho_dd <- function(...) {
  fit <- reference_fit(...)
  fitted_pi <<- fit$pi_hat
  fit
}
method_metrics <- function(name, de, theta) {
  row <- data.frame(method = name, as.list(metrics(de, theta)), V = sum(de & theta == 0),
                    S = sum(de & theta == 1), n_signal = sum(theta), check.names = FALSE)
  if (name == "rhoBH.DD") {
    p <- fitted_pi
    row$pi_hat <- mean(p)
    row$local_sd <- sd(p)
    row$local_min <- min(p)
    row$local_max <- max(p)
    row$local_lower <- mean(p <= 1e-16)
    row$local_upper <- mean(p >= 1 - 1e-16)
    row$global_lower <- as.integer(all(p <= 1e-16))
    row$global_upper <- as.integer(all(p >= 1 - 1e-16))
  } else {
    for (key in c("pi_hat", "local_sd", "local_min", "local_max", "local_lower",
                  "local_upper", "global_lower", "global_upper")) row[[key]] <- NA_real_
  }
  row
}
atomic_csv <- function(x, name) {
  tmp <- tempfile(tmpdir = dirname(name))
  on.exit(unlink(tmp))
  write.csv(x, tmp, row.names = FALSE, na = "")
  stopifnot(file.rename(tmp, name))
}
for (id in seq.int(first, last)) {
  file <- file.path(out, sprintf("dataset_%05d.csv", id))
  split_file <- file.path(out, sprintf("splits_%05d.csv", id))
  if (file.exists(file)) {
    saved <- read.csv(file)
    stopifnot(nrow(saved) == 3L, length(unique(saved$method)) == 3L, all(saved$grid_id == id))
    if (table != "D8") next
    if (file.exists(split_file)) {
      splits <- read.csv(split_file)
      stopifnot(nrow(splits) == 300L, !anyDuplicated(splits[c("split", "method")]),
                all(splits$grid_id == id), all(splits$split_seed == 55000000L + id * 1000L + splits$split))
      next
    }
  }
  fitted_pi <- NULL
  fit <- one_dataset(grid[id, , drop = FALSE], id)
  if (table == "D8") {
    atomic_csv(fit$splits, split_file)
    fit <- fit$dataset
  }
  fit$grid_id <- id
  stopifnot(nrow(fit) == 3L, length(unique(fit$method)) == 3L)
  atomic_csv(fit, file)
  message(table, " dataset ", id, "/", nrow(grid))
}
