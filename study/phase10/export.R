baseline=read.delim("phase05/baseline.tsv")
folder=file.path("phase04/bench2",readLines("phase05/version.txt"))
h=read.csv("phase05/model_hashes.csv")
for(i in which(baseline$scenario=="primary")){
 f=paste0(baseline$task[i],".rds");file=file.path(folder,f)
 stopifnot(toupper(tools::sha256sum(file))==h$SHA256[match(f,h$File)])
 x=readRDS(file)$data
 stopifnot(sum(x$padj<.05,na.rm=TRUE)==baseline$significant[i])
 write.table(x[,c("gene_id","baseMean","log2FoldChange","padj")],file.path("phase10/inputs",paste0(baseline$line[i],".tsv")),sep="\t",quote=FALSE,row.names=FALSE)
}
