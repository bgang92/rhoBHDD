args <- commandArgs(trailingOnly=TRUE)
source(file.path(args[1], 'camt.R'))
path <- args[2]
out <- vector('list', length(args)-2L)
for (j in seq_along(out)) {
  filename <- args[j+2L]
  con <- file(filename,'rb')
  input <- matrix(readBin(con,'double',n=20000L,size=8L,endian='little'),ncol=4)
  close(con)
  id <- as.integer(substr(basename(filename),1,2))
  repno <- as.integer(substr(basename(filename),4,6))
  p <- input[,1]; truth <- as.logical(input[,4])
  if (id <= 20) {
    X <- input[,2]; Z <- input[,3]
  } else {
    X <- Z <- spline_matrix(input[,2])
  }
  decision <- camt(p,X,Z) <= .05
  out[[j]] <- data.frame(cell=id,rep=repno,method='CAMT',signals=sum(truth),
                         rejected=sum(decision),false=sum(decision & !truth))
}
write.csv(do.call(rbind,out),path,row.names=FALSE)
