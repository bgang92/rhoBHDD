# Preserve the archived R random-number streams while allowing the numerical
# implementation to operate on the supplied summaries without any R add-on packages.
args <- commandArgs(trailingOnly=TRUE)
cache <- args[1]; data <- args[2]
dir.create(cache,recursive=TRUE,showWarnings=FALSE)
nm <- nrow(read.csv(gzfile(file.path(data,'mwas.csv.gz'))))
RNGkind('Mersenne-Twister','Inversion','Rejection')
write_doubles <- function(x,name) writeBin(as.double(x), file.path(cache,name),size=8L,endian='little')
write_bytes <- function(x,name) writeBin(as.raw(x), file.path(cache,name))
split <- function(n) sample(rep(0:1,length.out=n))
mwas_sign <- function(i) {
  set.seed(64001000L+i)
  sample(c(0L,1L),nm,replace=TRUE)
}
# Figure 1 uses the same sign vectors as Table 4 and fresh splits and null draws.
if (length(args) == 3L) {
  i <- as.integer(args[3])
  stopifnot(i %in% 1:100)
  write_bytes(mwas_sign(i),'sign.bin')
  set.seed(64002000L+i)
  write_bytes(split(nm),'split.bin')
  set.seed(64003000L+i)
  write_doubles(rnorm(nm*1000L),'null.bin')
  quit(save='no')
}
set.seed(64000001L)
write_bytes(split(nm),'mwas_fixed_split.bin')
write_doubles(rnorm(nm*1000),'mwas_null.bin')
mwas_signs <- sapply(1:100, mwas_sign)
write_bytes(mwas_signs,'mwas_signs.bin')
splits <- sapply(1:20, function(i) { set.seed(32001000L + i); split(nm) })
write_bytes(splits, 'mwas_splits.bin')
