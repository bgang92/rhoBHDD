args <- commandArgs(trailingOnly = TRUE)
source(file.path(args[1], "code", "camt.R"))
d <- read.csv(gzfile(file.path(args[1], "data", "mwas.csv.gz")))
p <- pmax(d$p, 1e-8)
X <- splines::ns(d$zero_count, df = 6)
adjusted <- camt(p, X, X)
levels <- seq_len(20) / 200
rows <- data.frame(dataset = "MWAS", alpha = levels, method = "CAMT",
                   rejections = vapply(levels, function(a) sum(adjusted <= a), integer(1)))
write.csv(rows, args[2], row.names = FALSE)
