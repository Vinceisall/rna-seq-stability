args <- commandArgs(TRUE)
stopifnot(length(args)==1)
read <- function(k) read.delim(file.path(args[1],paste0(k,".tsv")))
r <- read("run_metrics")
s <- read("stability")
z <- subset(r,alpha==.05)
stopifnot(nrow(r)==244,nrow(s)==12,all(table(r$task,r$alpha)==1),nrow(z)==61,
          sum(z$mode=="loo")==8,sum(z$mode=="3v3")==16,sum(z$mode=="2v2")==36,
          z$retention[z$mode=="full"]==1,all(z$same_sig<=z$shared),
          nrow(read("influence"))==8,all(s$strict<=s$n_base))
cat("PASS: example batch and summaries\n")
