# Offline check against the validated dependency snapshot.
options(warn=2)
lock <- read.delim("docs/packages.tsv",colClasses="character")
stopifnot(nrow(lock)>0,!anyDuplicated(lock$package))
actual <- vapply(lock$package,function(p) {
  path <- find.package(p,quiet=TRUE)
  if (!length(path)) return(NA_character_)
  read.dcf(file.path(path,"DESCRIPTION"),"Version")[1,1]
},character(1))
bad <- is.na(actual) | actual!=lock$version
if (any(bad)) print(data.frame(lock,installed=unname(actual))[bad,],row.names=FALSE)
if (getRversion()!="4.6.2" || any(bad)) stop("Dependency snapshot mismatch")
cat("R",as.character(getRversion()),R.version$platform,"|",nrow(lock),"versions match\n")
cat("DelayedArray:",find.package("DelayedArray"),"\n")
probe <- function() {
  options(warn=2)
  suppressPackageStartupMessages(library(DESeq2))
  f <- S4Arrays::makeNindexFromArrayViewport
  stopifnot(identical(f,DelayedArray::makeNindexFromArrayViewport),
            identical(f,get("makeNindexFromArrayViewport",asNamespace("SummarizedExperiment"))))
  normalizePath(find.package("DelayedArray"),winslash="/")
}
main <- probe()
check_worker <- function() {
  cl <- parallel::makePSOCKcluster(1)
  on.exit(parallel::stopCluster(cl))
  worker <- parallel::clusterCall(cl,probe)[[1]]
  stopifnot(identical(main,worker))
}
check_worker()
cat("PASS: DESeq2 loaded without warnings, matching exports and PSOCK library\n")
