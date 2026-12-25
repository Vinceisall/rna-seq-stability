options(scipen=99)
suppressPackageStartupMessages(library(DESeq2))
read <- function(x) read.delim(x,quote="",check.names=FALSE)
put <- function(x,k) write.table(x,paste0("phase08/data/",k,".tsv"),sep="\t",row.names=FALSE,quote=FALSE)
s <- read("phase02/prepared/primary_samples.tsv")
x <- read("phase02/prepared/primary_counts.tsv")
m <- as.matrix(x[,-1]);rownames(m) <- x$gene_id
stopifnot(identical(colnames(m),s$sample_id),ncol(m)==88,nrow(m)==33602)
genes <- read("phase06/results/cross_line.tsv")
m <- m[genes$gene_id,]
rownames(s) <- s$sample_id
d <- DESeqDataSetFromMatrix(m,s,~1)
v <- assay(vst(d,blind=TRUE))
top <- order(apply(v,1,var),decreasing=TRUE)[1:500]
pc <- prcomp(t(v[top,]))
varpc <- pc$sdev^2/sum(pc$sdev^2)*100
put(data.frame(s[,c("sample_id","line","kno3_mM","biological_replicate")],pc$x[,1:2]),"pca")
put(data.frame(PC=seq_along(varpc),percent=varpc),"variance")
put(data.frame(gene_id=rownames(v)[top]),"variable_genes")
r <- cor(v)
put(data.frame(id=colnames(r),r,check.names=FALSE),"correlation")
b <- read("phase05/baseline.tsv")
b <- b[b$scenario=="primary",]
folder <- file.path("phase04/bench2",readLines("phase05/version.txt"))
f <- read.csv("phase05/model_hashes.csv")
stopifnot(all(toupper(tools::sha256sum(file.path(folder,f$File)))==f$SHA256))
full <- lapply(seq_len(nrow(b)),function(i){
 a <- readRDS(file.path(folder,paste0(b$task[i],".rds")))$data
 stopifnot(sum(a$padj<.05,na.rm=TRUE)==b$significant[i])
 a
})
names(full) <- b$line
a <- full$Col
put(a,"Col")
hits <- sapply(full,function(y) {j <- match(genes$gene_id,y$gene_id);stopifnot(!anyNA(j));y$padj[j]<.05})
stopifnot(identical(complete.cases(hits),genes$complete))
hits <- hits[genes$complete,]
patterns <- sort(table(apply(hits,1,function(x)paste(as.integer(x),collapse=""))),decreasing=TRUE)
put(data.frame(pattern=names(patterns),count=as.integer(patterns)),"intersections")
target <- read("phase06/results/consistent_67.tsv")
lfc <- sapply(full,function(y)y$log2FoldChange[match(target$gene_id,y$gene_id)])
rownames(lfc) <- target$gene_id
stopifnot(all((lfc>0)==(target$direction=="up")),sum(rowSums(hits)==11)==996)
put(data.frame(id=rownames(lfc),lfc,check.names=FALSE),"effects")
cat(varpc[1:2],"cor",range(r),"lfc",range(lfc),"Col",range(a$log2FoldChange),range(-log10(a$padj),na.rm=TRUE),range(log10(a$baseMean)),"PCA\n")
print(summary(pc$x[,1:2]));print(head(patterns,15))
