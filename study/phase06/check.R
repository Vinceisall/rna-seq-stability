setwd("phase06/results")
gettab <- function(k) read.delim(paste0(k,".tsv"),quote="",comment.char="")
put <- function(x,k) write.table(x,paste0(k,".tsv"),quote=FALSE,sep="\t",row.names=FALSE)
runs <- gettab("run_metrics")
t5 <- read.delim("../../phase05/results.tsv")
s <- gettab("stability")
g <- gettab("gene_rates")
q <- gettab("quartiles")
p <- gettab("label_pairs")
x <- gettab("cross_line")
y <- gettab("shared_candidates")
i <- gettab("influence")
z <- subset(runs,alpha==.05)
ix <- match(t5$task,z$task)
stopifnot(nrow(runs)==3660,all(table(runs$task,runs$alpha)==1),nrow(s)==180,
 nrow(p)==122,all(table(p$line)==61),sum(p$same_inputs)==46,all(p$symmetric_diff[p$same_inputs]==0),
 all(p$geo_sig==p$both+p$geo_only),all(p$file_sig==p$both+p$file_only),
 all(p$geo_sig==t5$significant[match(p$geo,t5$task)]),all(p$file_sig==t5$significant[match(p$file,t5$task)]),
 all(p$geo_only+p$file_only==p$symmetric_diff),all(z$n_sig[ix]==t5$significant),all(z$missing[ix]==t5$missing),
 all(runs$same_sig<=runs$shared),all(abs(runs$jaccard-runs$shared/(runs$n_base+runs$n_sig-runs$shared))<1e-12),
 all(runs$base_evaluable<=runs$n_base),all(runs$reversals>=runs$significant_reversals),
 nrow(i)==120,all(x$positive+x$negative==x$significant),nrow(y)==sum(x$same_direction_all))
for (j in which(s$alpha==.05)) {
  u <- g[g$block==s$block[j] & g$mode==s$mode[j],]
  r <- z[z$block==s$block[j] & z$mode==s$mode[j],]
  stopifnot(nrow(u)==s$n_base[j],sum(u$rate==1)==s$strict[j],
     sum(u$same_sig)==sum(r$same_sig),sum(u$reversals)==sum(r$reversals),sum(u$evaluable)==sum(r$base_evaluable))
}
print(c(common=nrow(x),complete=sum(x$complete),atleast10=sum(x$complete & x$significant>=10),
 sig11=sum(x$complete&x$significant==11),same=nrow(y),pos=sum(y$positive==11),neg=sum(y$negative==11),
 loo=sum(y$strict_loo==11),three=sum(y$strict_3v3==11),two=sum(y$strict_2v2==11),
 all=sum(y$strict_loo==11 & y$strict_3v3==11 & y$strict_2v2==11)))
print(head(subset(y,strict_2v2==11)))
a <- subset(s,scenario=="primary" & alpha==.05)
tab <- reshape(a[,c("line","mode","n_base","median_jaccard","median_retention","strict","strict_rate")],idvar=c("line","n_base"),timevar="mode",direction="wide")
put(tab,"line_comparison")
print(tab[,c("line","strict.loo","strict.3v3","strict.2v2","median_jaccard.loo","median_jaccard.3v3","median_jaccard.2v2")])
print(sum(tab$median_retention.loo>tab$median_retention.3v3 & tab$median_retention.3v3>tab$median_retention.2v2))
top <- subset(i,scenario=="primary" & rank==1)
print(top[order(top$jaccard),c("omitted","lost","gained","jaccard","spearman")])
put(top,"most_influential")
bins <- aggregate(cbind(mean_rate,overall_rho)~feature+mode+quartile,subset(q,scenario=="primary"),median)
print(bins)
put(bins,"quartile_summary")
print(aggregate(symmetric_diff~line+same_inputs,p,median))
print(aggregate(missing_base_pairs~mode,a,sum))
cat("PASS\n")
