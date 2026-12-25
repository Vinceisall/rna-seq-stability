# Compare the fixed GSE107988 panel against trusted prior checkpoints.
args <- commandArgs(TRUE)
if(length(args)!=3) stop("Expected counts.tsv samples.tsv previous_version_folder")
options(warn=2)
suppressPackageStartupMessages(library(DESeq2))
source("R/stability.R")
source("R/batch.R")
ctx <- build_batch(args[1],args[2])
old <- read.delim(file.path(args[3],"manifest.tsv"),quote="",colClasses="character")
rows <- ctx$rows
panel <- rows[rows$mode=="full"|rows$task %in% c("B001_0002","B001_0010","B001_0026"),]
stopifnot(nrow(panel)==18,!anyDuplicated(old$task))
for (i in seq_len(nrow(panel))) {
  r <- panel[i,]
  prior <- old[match(r$task,old$task),]
  for(k in c("task","scenario","mode","line","included","filter"))
    stopifnot(identical(prior[[k]],r[[k]]))
  genes <- rownames(ctx$study$counts)[ctx$plan$blocks[[r$block]]$retained]
  ref <- load_fit(file.path(args[3],paste0(prior$source_task,".rds")),prior$key,genes)
  x <- fit_task(ctx$study,ctx$plan,r$task)
  stopifnot(identical(x[names(ref)],ref))
  cat(r$task,r$scenario,r$mode,nrow(x),"identical\n")
}
cat("PASS: all 18 refits exactly match the previous data frames\n")
