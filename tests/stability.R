source("R/stability.R")
folder <- tempfile()
dir.create(folder)
cfile <- file.path(folder,"counts.tsv")
sfile <- file.path(folder,"samples.tsv")
ids <- paste0("s",1:16)
x <- data.frame(gene_id=c("a","b","c"),matrix(15L,3,16))
names(x)[-1] <- ids
x[2,-1] <- 0
x[2,2:5] <- 20
s <- data.frame(sample_id=ids,condition=rep(c("ctrl","test"),each=4,length.out=16),
                line=rep(c("A","B"),each=8))
s$file_line <- s$line
s$file_line[c(1,9)] <- c("B","A")
read_case <- function(count=x,sheet=s) {
  write.table(count,cfile,quote=FALSE,sep="\t",row.names=FALSE)
  write.table(sheet,sfile,quote=FALSE,sep="\t",row.names=FALSE)
  read_study(cfile,sfile,"ctrl","test")
}
fails <- function(expr) stopifnot(inherits(try(force(expr),silent=TRUE),"try-error"))
d <- read_case(sheet=s[16:1,])
p <- make_plan(d)
stopifnot(identical(rownames(d$samples),ids),nrow(p$tasks)==244,
          sum(p$blocks[[1]]$retained)==3,sum(p$blocks[[2]]$retained)==2,
          "s9" %in% p$blocks[[2]]$sets[[1]],!"s1" %in% p$blocks[[2]]$sets[[1]])
q <- make_plan(d,shared_filter=TRUE)
stopifnot(identical(q$blocks[[1]]$retained,q$blocks[[2]]$retained))
one <- read_case(x[,1:9],s[1:8,1:2])
stopifnot(nrow(make_plan(one)$tasks)==61)
fails(read_case(sheet=s[-1,]))
fails(read_case(sheet=transform(s,sample_id="dup")))
fails(read_case(sheet=transform(s,condition="ctrl")))
fails(read_case(sheet=transform(s,status="OK")))
fails(read_case(transform(x,gene_id="dup")))
fails(read_case(transform(x,s1=-1)))
fails(read_case(transform(x,s1=1.2)))
fails(read_case(transform(x,s1=0)))
fails(make_plan(d,sizes=4))
fails(make_plan(d,min_count=100))
fails(make_plan(read_case(sheet=transform(s,file_line=replace(file_line,1,"A")))))
fails(fit_task(d,p,"missing"))
cat("PASS: custom conditions, mappings, filters, single study and rejected inputs\n")
