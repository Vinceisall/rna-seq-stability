# Exploratory protocol fixed before computing the five comparison results.
read_tsv <- function(p) read.delim(p,quote="",comment.char="")
put <- function(x,n) write.table(x,paste0("phase085/",n,".tsv"),sep="\t",quote=FALSE,row.names=FALSE)
d <- read_tsv("phase06/results/cross_line.tsv")
d <- d[d$complete,]
stopifnot(nrow(d)==17812,!anyDuplicated(d$gene_id))
B <- d$same_direction_all
m <- cbind(A=d$significant>=10,B=B,C=B&d$strict_loo==11,D=B&d$strict_3v3==11,
           E=B&d$strict_loo==11&d$strict_3v3==11&d$strict_2v2==11)
stopifnot(all(colSums(m)==c(1352,996,621,405,67)),
          setequal(d$gene_id[m[,"E"]],read_tsv("phase06/results/consistent_67.tsv")$gene_id))
put(data.frame(gene_id=d$gene_id,m),"membership")
overlap <- crossprod(m*1)
put(data.frame(group=rownames(overlap),overlap),"overlap")
print(overlap)
terms <- read_tsv("phase06GO/members.tsv")
members <- strsplit(terms$genes,",",fixed=TRUE)
keep <- lengths(members)>=10 & lengths(members)<=500
terms <- terms[keep,1:3];members <- members[keep]
stopifnot(nrow(terms)==3030,!anyDuplicated(terms$go_id),all(unlist(members)%in%d$gene_id))
terms$legacy <- terms$go_id %in% read_tsv("phase06GO/term_status.tsv")$go_id
ans <- lapply(colnames(m),function(g){
 selected <- d$gene_id[m[,g]]
 k <- lapply(members,intersect,selected)
 N <- nrow(d);n <- length(selected);K <- lengths(members);h <- lengths(k)
 p <- phyper(h-1,K,N-K,n,lower.tail=FALSE)
 data.frame(group=g,terms,N_bg=N,n_set=n,K_bg=K,k_set=h,fold=h*N/(n*K),p=p,
     q_group=p.adjust(p,"BH"),genes=vapply(k,paste,character(1),collapse=","))
})
all <- do.call(rbind,ans)
all$q_global <- p.adjust(all$p,"BH")
all$q_active <- NA_real_
all$q_active[!all$legacy] <- p.adjust(all$p[!all$legacy],"BH")
all <- all[order(all$group,all$p,all$go_id),]
put(all,"tests")
put(subset(all,q_global<.05),"significant")
s <- do.call(rbind,lapply(split(all,all$group),function(x)
 data.frame(group=x$group[1],genes=x$n_set[1],within_BH=sum(x$q_group<.05),global_BH=sum(x$q_global<.05),
 active_BH=sum(x$q_active<.05,na.rm=TRUE),min_global=min(x$q_global))))
print(s);put(s,"summary")
# Select 10 active terms by smallest pooled adjusted P, then raw P, then GO id.
a <- subset(all,!legacy)
ids <- head(unique(a$go_id[order(a$q_global,a$p,a$go_id)]),10)
print(a[a$group=="A"&a$go_id%in%ids,c("go_id","term")])
writeLines(ids,"phase085/heatmap_ids.txt")
print(subset(all,go_id=="GO:0042128",select=c(group,k_set,fold,p,q_group,q_global)))
