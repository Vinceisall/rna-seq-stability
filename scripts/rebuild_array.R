# Rebuild only the pinned pure-R package into a new, project-local library.
args <- commandArgs(TRUE)
if (length(args)>1L) stop("Usage: Rscript scripts/rebuild_array.R [source.tar.gz]")
lib <- ".array-lib"
if (!file.exists("docs/packages.tsv")) stop("Run from the repository root")
if (file.exists(lib)) stop("Refusing to overwrite .array-lib")
if (getRversion()!="4.6.2" || packageVersion("S4Arrays")!="1.14.3")
  stop("This rebuild was validated for R 4.6.2 and S4Arrays 1.14.3")
if (length(args)) {
  src <- args[1]
} else {
  src <- tempfile(fileext=".tar.gz")
  download.file(paste0("https://mirrors.tuna.tsinghua.edu.cn/bioconductor/packages/",
                       "3.24/bioc/src/contrib/DelayedArray_0.40.0.tar.gz"),src,mode="wb")
}
expected <- "256e3699d8d7012d0af4e19ce7c31119d43d2a1a9811464bd075eb7126c6e63c"
if (!identical(unname(tools::sha256sum(src)),expected)) stop("Source SHA-256 mismatch")
if (!dir.create(lib)) stop("Cannot create local library")
install.packages(src,repos=NULL,type="source",lib=lib,
                 INSTALL_opts=c("--no-multiarch","--no-docs","--no-html"))
stopifnot(file.exists(file.path(lib,"DelayedArray","DESCRIPTION")),
          packageVersion("DelayedArray",lib.loc=lib)=="0.40.0")
cat("Built .array-lib. Set R_LIBS and run scripts/check_env.R in a fresh process.\n")
