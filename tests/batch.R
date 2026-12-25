# Deliberate errors and interruptions use temporary synthetic data only.
source("R/stability.R")
source("R/batch.R")
tmp <- tempfile()
dir.create(tmp)
counts <- file.path(tmp,"counts.tsv")
samples <- file.path(tmp,"samples.tsv")
x <- data.frame(gene_id=c("g1","g2"),matrix(11L,2,8))
s <- data.frame(sample_id=names(x)[-1],condition=rep(c("reference","low_nitrate"),each=4))
put <- function(x,f) write.table(x,f,sep="\t",row.names=FALSE,quote=FALSE)
put(x,counts)
put(s,samples)
ctx <- build_batch(counts,samples)
ids <- ctx$rows$task[1:3]
out <- file.path(tmp,ctx$version)
original <- fit_task
made <- character()
fit_task <- function(study,plan,task) {
  made <<- c(made,task)
  data.frame(task=task,gene_id=c("g1","g2"),baseMean=11,log2FoldChange=1,
             lfcSE=.5,stat=2,pvalue=.04,padj=.04)
}
fake <- fit_task
fit_task <- function(study,plan,task) {
  if (task==ids[2]) signalCondition(structure(list(message="test interrupt",call=NULL),
                                               class=c("interrupt","condition")))
  fake(study,plan,task)
}
interrupted <- tryCatch({run_batch(ctx,tmp,1,ids);FALSE},interrupt=function(e) TRUE)
stopifnot(interrupted,identical(made,ids[1]))
fit_task <- function(study,plan,task) {
  if (task==ids[2]) stop("injected failure")
  fake(study,plan,task)
}
stopifnot(inherits(try(run_batch(ctx,tmp,1,ids),silent=TRUE),"try-error"),
          identical(made,ids[c(1,3)]))
fit_task <- fake
res <- run_batch(ctx,tmp,1,ids)
stopifnot(identical(res$state,c("cached","fitted","cached")))
f <- file.path(out,paste0(ids[1],".rds"))
rec <- readRDS(f)
rec$data$padj[1] <- .6
saveRDS(rec,f)
writeLines("partial",file.path(out,paste0(ids[3],".rds")))
stopifnot(identical(run_batch(ctx,tmp,1,ids)$state,c("fitted","cached","fitted")),
          length(list.files(out,pattern="^invalid-"))==2)
stopifnot(all(run_batch(ctx,tmp,1,ids)$state=="cached"))
x[1,2] <- 12L
put(x,counts)
stopifnot(build_batch(counts,samples)$version!=ctx$version)
fit_task <- original
cat("PASS: interrupted, failed, resumed, tampered, truncated, cached, input changed\n")
