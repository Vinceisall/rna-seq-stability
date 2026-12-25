# Run from the original workspace root after extracting GSE107988_RAW.tar to phase02/raw
options(scipen=99)
rawdir="phase02/raw"
out="phase02/prepared"
dir.create(out,showWarnings=FALSE)
f=gzfile("GSE107988_series_matrix.txt.gz","rt")
meta=readLines(f)
close(f)
getrow=function(key){
 z=grep(paste0("^!Sample_",key,"\t"),meta,value=TRUE)
 m=do.call(rbind,strsplit(z,"\t",fixed=TRUE))
 stopifnot(ncol(m)==209L)
 gsub('^"|"$',"",m[,-1,drop=FALSE])
}
a=getrow("characteristics_ch1")
field=function(k) sub(paste0("^",k,": "),"",a[startsWith(a[,1],paste0(k,": ")),])
line=field("line")
dose=as.integer(sub("mM$","",field("kno3")))
repno=as.integer(sub("^rep","",field("replicate")))
run=as.integer(field("run"))
gsm=c(getrow("geo_accession"))
files=basename(c(getrow("supplementary_file_1")))
title=c(getrow("title"))
alias=sub("_.*","",title)
num=c(1,2,5,6)[repno]+ifelse(dose==10,2,0)
stub=paste(line,dose,num,sep="_")
expected=paste0(gsm,"_",stub,"_seqrun",run,".txt.gz")
bad=files!=expected
stopifnot(setequal(gsm[bad],paste0("GSM",c(2885232,2885233,2885336,2885337))))
fileline=line
fileline[bad]=ifelse(line[bad]=="SALK_035980","SALK_085964C","SALK_035980")
stub=paste(fileline,dose,num,sep="_")
stopifnot(all(field("tissue")=="roots"),length(unique(line))==13,
 all(dose%in%c(1,10)),all(repno%in%1:4),all(run%in%1:2),all(table(line,dose,repno,run)==1),
 !anyDuplicated(gsm),!anyDuplicated(files),all(grepl("^GSM[0-9]+$",gsm)),
 all(files==paste0(gsm,"_",stub,"_seqrun",run,".txt.gz")),identical(sort(files),sort(list.files(rawdir))),
 all(grepl(paste0("^[A-Za-z0-9]+_[0-9]+mM_rep[1-4]_str[0-9]+ \\(run[12]\\)$"),title)),
 all(sub("_str[0-9]+ "," ",title)==sprintf("%s_%dmM_rep%d (run%d)",alias,dose,repno,run)),
 sum(table(line,alias)>0)==13,length(unique(alias))==13)
readone=function(i){
 z=gzfile(file.path(rawdir,files[i]),"rt")
 on.exit(close(z))
 s=readLines(z)
 stopifnot(length(s)==33603L,s[1]==paste0("\t",chartr("_",".",stub[i]),"_seqrun",run[i]),
 all(grepl("^[^[:space:]]+\t[0-9]+$",s[-1])))
 id=sub("\t.*","",s[-1])
 x=as.integer(sub(".*\t","",s[-1]))
 stopifnot(!anyDuplicated(id),!anyNA(x),sum(x)>0)
 setNames(x,id)
}
genes=sort(names(readone(1)),method="radix")
saveTSV=function(x,file) write.table(x,file.path(out,file),quote=FALSE,sep="\t",row.names=FALSE)
allmeta=list(); qc=list(); matrices=list()
for(l in unique(line)){
 name=if(l=="Col") "Col0" else l
 idx=which(line==l)
 idx=idx[order(run[idx],dose[idx],repno[idx])]
 i=idx[1:8]; j=idx[9:16]
 stopifnot(all(sub("run1","run2",title[i])==title[j]),all(stub[i]==stub[j]),all(bad[i]==bad[j]))
 ids=sprintf("%s_%dmM_rep%d",name,dose[i],repno[i])
 x=vapply(idx,function(k){
  v=readone(k)
  stopifnot(setequal(names(v),genes))
  unname(v[genes])
 },integer(length(genes)))
 u=x[,1:8];v=x[,9:16];m=u+v
 colnames(m)=ids
 stopifnot(!anyNA(m),all(colSums(m)==colSums(u)+colSums(v)))
 tab=data.frame(sample_id=ids,condition=ifelse(dose[i]==10,"reference","low_nitrate"),kno3_mM=dose[i],
 biological_replicate=repno[i],run1_gsm=gsm[i],run2_gsm=gsm[j],run1_file=files[i],run2_file=files[j])
 if(any(bad[i])) name=paste0("HOLD_",name)
 saveTSV(tab,paste0(name,"_samples.tsv"))
 saveTSV(data.frame(gene_id=genes,m,check.names=FALSE),paste0(name,"_counts.tsv"))
 allmeta[[name]]=data.frame(line=l,file_line=fileline[i],status=ifelse(bad[i],"CONFLICT","OK"),tab,title1=title[i],title2=title[j])
 matrices[[name]]=m
 q=cor(log2(1+sweep(m,2,colSums(m),"/")*1e6))
 diag(q)=NA
 qc[[name]]=data.frame(line=l,status=ifelse(bad[i],"CONFLICT","OK"),sample_id=ids,run1_total=colSums(u),run2_total=colSums(v),
 total=colSums(m),nonzero=colSums(m>0),technical_log1p_r=diag(cor(log1p(u),log1p(v))),
 within_group_mean_r=rowMeans(ifelse(outer(dose[i],dose[i],"=="),q,NA),na.rm=TRUE),
 retained_in_line=sum(rowSums(m>=10)>=4))
 message(name," OK")
}
mat=do.call(cbind,unname(matrices))
samples=do.call(rbind,allmeta)
checks=do.call(rbind,qc)
stopifnot(identical(colnames(mat),samples$sample_id),!anyDuplicated(samples$sample_id),ncol(mat)==104)
saveTSV(data.frame(gene_id=genes,mat,check.names=FALSE),"audit_only_all_counts.tsv")
saveTSV(samples,"all_samples.tsv")
saveTSV(checks,"sample_qc.tsv")
ok=!samples$line %in% line[bad]
saveTSV(samples[!ok & samples$status=="CONFLICT",],"conflicts.tsv")
saveTSV(samples[ok,],"primary_samples.tsv")
saveTSV(data.frame(gene_id=genes,mat[,ok],check.names=FALSE),"primary_counts.tsv")
print(summary(checks[,4:10]))
print(checks[which.min(checks$within_group_mean_r),])
print(sum(mat))
