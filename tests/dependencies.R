# Exercise a missing package without changing the user's library.
local({
  source("R/stability.R", local=TRUE)
  source("R/batch.R", local=TRUE)
  counts <- "examples/counts.tsv"
  samples <- "examples/samples.tsv"
  installed.packages <- function(...) {
    db <- utils::installed.packages(...)
    db[rownames(db) != "DESeq2", , drop=FALSE]
  }
  msg <- tryCatch(build_batch(counts, samples), error=conditionMessage)
  stopifnot(is.character(msg), grepl("DESeq2 is missing", msg, fixed=TRUE),
            grepl("BiocManager::install", msg, fixed=TRUE))
  study <- read_study(counts, samples)
  plan <- make_plan(study)
  stopifnot(nrow(plan$tasks)==61)
  isNamespaceLoaded <- function(name) FALSE
  loadNamespace <- function(name) stop("simulated load failure")
  msg <- tryCatch(fit_task(study, plan, plan$tasks$task[1]), error=conditionMessage)
  stopifnot(is.character(msg), grepl("Cannot load DESeq2", msg, fixed=TRUE),
            grepl("simulated load failure", msg, fixed=TRUE))
})
cat("PASS: missing DESeq2, load failure and dependency-free planning\n")
