# Run from the repository root. Optional task ID requests one model fit.
args <- commandArgs(trailingOnly=TRUE)
if (!length(args) %in% 3:4) stop("Usage: Rscript scripts/plan.R counts.tsv samples.tsv output_dir [task]")
source("R/stability.R")
study <- read_study(args[1],args[2])
plan <- make_plan(study)
out <- args[3]
if (!dir.exists(out) && !dir.create(out,recursive=TRUE)) stop("Cannot create output directory")
save_table <- function(x,name) {
  file <- file.path(out,name)
  if (file.exists(file)) stop("Output exists: ",file)
  write.table(x,file,sep="\t",quote=FALSE,row.names=FALSE)
}
if (length(args)==3L) {
  save_table(plan$tasks,"tasks.tsv")
  print(table(plan$tasks$scenario,plan$tasks$mode))
} else {
  result <- fit_task(study,plan,args[4])
  save_table(result,paste0(args[4],".tsv"))
}
