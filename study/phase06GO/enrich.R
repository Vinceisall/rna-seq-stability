setwd("phase06GO")
tab <- function(f) read.delim(paste0(f,".tsv"),quote="",comment.char="",stringsAsFactors=FALSE)
put <- function(x,f) write.table(x,paste0(f,".tsv"),sep="\t",row.names=FALSE,quote=FALSE)
terms <- tab("members")
targets <- tab("../phase06/results/consistent_67")
cross <- tab("../phase06/results/cross_line")
bg <- cross$gene_id[cross$complete]
shared <- cross$gene_id[cross$same_direction_all]
stopifnot(length(bg)==17812,length(shared)==996,all(targets$gene_id %in% shared))
sets <- strsplit(terms$genes,",",fixed=TRUE)
universe <- lapply(split(sets,terms$aspect),function(x) unique(unlist(x)))
keep <- lengths(sets)>=10 & lengths(sets)<=500
terms <- terms[keep,1:3]
sets <- sets[keep]
stopifnot(!anyDuplicated(terms$go_id))
ans <- list()
for (ref in c("all_tested","annotated","shared996")) {
  for (group in c("all","up","down")) {
    ids <- targets$gene_id[group=="all" | targets$direction==group]
    chunks <- lapply(names(universe),function(asp){
      background <- switch(ref,all_tested=bg,annotated=universe[[asp]],shared996=shared)
      target <- intersect(ids,background)
      i <- which(terms$aspect==asp)
      pool <- if(ref=="shared996") lapply(sets[i],intersect,shared) else sets[i]
      found <- lapply(pool,intersect,target)
      N <- length(background); n <- length(target); K <- lengths(pool); k <- lengths(found)
      data.frame(reference=ref,group=group,terms[i,],background_size=N,target_size=n,background_hits=K,target_hits=k,
                 fold=ifelse(K>0,k*N/(n*K),NA_real_),p=phyper(k-1,K,N-K,n,lower.tail=FALSE),
                 genes=vapply(found,paste,character(1),collapse=","))
    })
    z <- do.call(rbind,chunks)
    z$q <- p.adjust(z$p,"BH")
    ans[[length(ans)+1]] <- z
  }
}
d <- do.call(rbind,ans)
d$q_joint <- ave(d$p,d$reference,FUN=function(x)p.adjust(x,"BH"))
d <- d[order(d$reference,d$group,d$q,d$p,d$go_id),]
put(d,"all_tests")
put(subset(d,q<.05),"significant")
put(subset(d,reference=="all_tested" & group=="all" & q<.05),"primary")
print(table(d$reference,d$group,d$q<.05))
print(table(d$reference,d$group,d$q_joint<.05))
print(unique(d[d$reference=="annotated",c("group","aspect","background_size","target_size")]))
for(g in c("all","up","down")){
 z <- subset(d,reference=="all_tested" & group==g)
 print(head(z[,c("group","aspect","go_id","term","background_hits","target_hits","fold","q","q_joint")],8),row.names=FALSE)
}
print(subset(d,reference=="shared996" & group=="all" & q<.05,select=c("term","background_hits","target_hits","fold","q")))
