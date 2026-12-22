# Check all published numerical tables, including missing values and row order.
verify_outputs <- function(reference="expected/run_all",actual="results",tol=1e-6) {
  files <- list.files(reference,recursive=TRUE)
  stopifnot(length(files)>0L)
  for (f in files) {
    path <- file.path(actual,f)
    if (!file.exists(path) || file.size(path)==0) stop("Missing or empty output: ",f)
    if (!endsWith(f,".csv")) next
    a <- read.csv(file.path(reference,f),check.names=FALSE)
    b <- read.csv(path,check.names=FALSE)
    if (!identical(names(a),names(b)) || nrow(a)!=nrow(b)) stop("Layout mismatch: ",f)
    for (i in seq_along(a)) {
      x <- a[[i]]
      y <- b[[i]]
      ok <- if (is.numeric(x) && is.numeric(y)) {
        identical(is.na(x),is.na(y)) && all(abs(x-y)<=tol*pmax(1,abs(x)),na.rm=TRUE) &&
          identical(x[!is.finite(x)],y[!is.finite(y)])
      } else identical(x,y)
      if (!ok) stop("Mismatch: ",f," / ",names(a)[i])
    }
  }
  cat("PASS:",sum(endsWith(files,".csv")),"CSV comparisons and",
      sum(!endsWith(files,".csv")),"nonempty figure/text files.\n")
}
verify_outputs()
