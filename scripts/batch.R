args <- commandArgs(trailingOnly=TRUE)
if (length(args)<5) stop("Usage: Rscript scripts/batch.R counts samples output workers ALL|task [task ...]")
source("R/stability.R")
source("R/batch.R")
ctx <- build_batch(args[1],args[2])
ids <- args[-(1:4)]
if (identical(ids,"ALL")) ids <- ctx$rows$task
run_batch(ctx,args[3],as.numeric(args[4]),ids)
