source("R/stability.R")
source("R/batch.R")
source("R/analysis.R")
ctx <- build_batch("examples/counts.tsv","examples/samples.tsv")
folder <- tempfile()
dir.create(folder)
genes <- rownames(ctx$study$counts)[ctx$plan$blocks[[1]]$retained]
stopifnot(length(genes)>3,nrow(ctx$rows)==61)
for (i in 1:61) {
  x <- data.frame(gene_id=genes,baseMean=50,log2FoldChange=1,lfcSE=.5,stat=2,pvalue=.5,padj=.5)
  if(i==1) x$padj[1:3] <- .01
  if(i==2) {
    x$padj[1:4] <- c(.01,.01,NA,.01)
    x$log2FoldChange[2] <- -1
  }
  save_fit(x,file.path(folder,paste0(ctx$rows$task[i],".rds")),ctx$rows$key[i],genes)
}
check <- function(out) {
  analyze_batch(ctx,folder,out)
  tab <- read.delim(file.path(out,"run_metrics.tsv"))
  stopifnot(nrow(tab)==244)
  subset(tab,alpha==.05)
}
r <- check(tempfile())
stopifnot(r$jaccard[2]==.5,abs(r$retention[2]-1/3)<1e-12,r$retention_evaluable[2]==.5,
          r$significant_reversals[2]==1,r$retention[1]==1)
# Replace only the full fit to exercise empty selections.
f <- file.path(folder,paste0(ctx$rows$task[1],".rds"))
stopifnot(file.remove(f))
save_fit(x,f,ctx$rows$key[1],genes)
out <- tempfile()
r <- check(out)
stopifnot(all(is.na(r$retention)),nrow(read.delim(file.path(out,"gene_rates.tsv")))==0,
          nrow(read.delim(file.path(out,"quartiles.tsv")))==0)
cat("PASS: overlap, reversal, missing padj and zero discoveries\n")
