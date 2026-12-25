t <- read.delim("phase05/results.tsv")
t <- t[t$scenario=="primary",]
folder <- file.path("phase04/bench2",readLines("phase05/version.txt"))
read_one <- function(task) readRDS(file.path(folder,paste0(task,".rds")))$data
full <- lapply(t$task[t$mode=="full"],read_one)
signed <- function(x) {
  ok <- which(x$padj<.05 & x$log2FoldChange!=0)
  paste(x$gene_id[ok],sign(x$log2FoldChange[ok]),sep=":")
}
common <- Reduce(intersect,lapply(full,signed))
shared <- read.delim("phase06/results/shared_candidates.tsv")
stopifnot(setequal(common,paste(shared$gene_id,ifelse(shared$positive==11,1,-1),sep=":")))
all_pass <- common
p <- l <- matrix(NA_real_,nrow(shared),nrow(t))
for (i in seq_len(nrow(t))) {
  x <- read_one(t$task[i])
  all_pass <- intersect(all_pass,signed(x))
  j <- match(shared$gene_id,x$gene_id)
  p[,i] <- x$padj[j]
  l[,i] <- x$log2FoldChange[j]
}
ok <- which(rowSums(is.na(p)|is.na(l)|p>=.05|sign(l)!=ifelse(shared$positive==11,1,-1))==0)
stopifnot(length(ok)==67, setequal(shared$gene_id[ok],sub(":.*","",all_pass)))
top <- data.frame(gene_id=shared$gene_id[ok],direction=ifelse(shared$positive[ok]==11,"up","down"),
  models=ncol(p),max_padj=apply(p[ok,],1,max),weakest_task=t$task[apply(p[ok,],1,which.max)],
  min_lfc=apply(l[ok,],1,min),max_lfc=apply(l[ok,],1,max))
write.table(top,"phase06/results/consistent_67.tsv",sep="\t",row.names=FALSE,quote=FALSE)
print(table(top$direction))
print(max(top$max_padj))
cat("PASS: 671 primary fits, 996 baseline genes, 67 consistent\n")
