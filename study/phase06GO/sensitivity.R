setwd("phase06GO")
d <- read.delim("all_tests.tsv",quote="",comment.char="")
legacy <- read.delim("term_status.tsv",quote="",comment.char="")
d$legacy <- d$go_id %in% legacy$go_id
active <- d[!d$legacy,]
active$q_active <- ave(active$p,active$reference,active$group,FUN=function(x)p.adjust(x,"BH"))
stopifnot(all(active$q_active>=.05))
out <- aggregate(cbind(q,q_joint)~reference+group,d,min)
out <- merge(out,aggregate(q_active~reference+group,active,min))
out$tests <- length(unique(d$go_id))
out$tests_active <- length(unique(active$go_id))
write.table(out,"summary.tsv",sep="\t",quote=FALSE,row.names=FALSE)
write.table(subset(d,reference=="all_tested" & !legacy & target_hits>0),"hits.tsv",sep="\t",quote=FALSE,row.names=FALSE)
print(out)
