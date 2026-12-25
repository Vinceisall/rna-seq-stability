# Run from the repository root. Reuse only validated checkpoints.
source("R/stability.R")
source("R/batch.R")
source("R/analysis.R")
args <- commandArgs(TRUE)
workers <- if(length(args)) as.integer(args[1]) else 1L
stopifnot(length(args)<=1L,workers>=1L)
stage <- function(file,...) {
  old <- setwd("study")
  on.exit(setwd(old))
  node <- endsWith(file,".cjs")
  exe <- if(node) "node" else file.path(R.home("bin"),"Rscript")
  if(system2(exe,c(if(!node) "--vanilla",file,...))!=0) stop("Failed: ",file)
}
for(d in c("phase05","phase08/data","phase08/png","phase085/png","phase10/inputs"))
  dir.create(file.path("study",d),recursive=TRUE,showWarnings=FALSE)
archives <- read.csv("study/annotations.csv")
stopifnot(all(toupper(tools::sha256sum(file.path("study/phase06GO/data",archives$File)))==archives$Hash))
stage("phase02/prepare.R")
ctx <- build_batch("study/phase02/prepared/audit_only_all_counts.tsv","study/phase02/prepared/all_samples.tsv")
rows <- ctx$rows
stopifnot(nrow(rows)==915,length(unique(rows$key))==869)
root <- "study/phase04/bench2"
run_batch(ctx,root,workers)
folder <- file.path(root,ctx$version)
files <- paste0(unique(rows$source_task),".rds")
paths <- file.path(folder,files)
writeLines(ctx$version,"study/phase05/version.txt")
write.csv(data.frame(File=files,Bytes=file.size(paths),SHA256=toupper(unname(tools::sha256sum(paths)))),
          "study/phase05/model_hashes.csv",row.names=FALSE)
metrics <- t(vapply(seq_len(nrow(rows)),function(i){
  r <- rows[i,]
  genes <- rownames(ctx$study$counts)[ctx$plan$blocks[[r$block]]$retained]
  x <- load_fit(file.path(folder,paste0(r$source_task,".rds")),r$key,genes)
  hit <- which(x$padj<.05)
  c(significant=length(hit),positive=sum(x$log2FoldChange[hit]>0),
    negative=sum(x$log2FoldChange[hit]<0),missing=sum(is.na(x$padj)))
},numeric(4)))
rows <- cbind(rows,metrics)
put <- function(x,f) write.table(x,file.path("study/phase05",f),quote=FALSE,row.names=FALSE,sep="\t")
put(rows,"results.tsv")
put(subset(rows,mode=="full"),"baseline.tsv")
analyze_batch(ctx,folder,"study/phase06/results")
for(f in c("phase06/check.R","phase06/candidates.R","phase06GO/map.cjs","phase06GO/enrich.R",
           "phase06GO/sensitivity.R","phase085/analysis.R","phase085/check.cjs","phase08/prepare.R")) stage(f)
stage("phase08/figures.R","png")
stage("phase085/plot.R","png")
for(f in c("phase10/export.R","phase10/build.cjs","phase10/audit.cjs")) stage(f)
