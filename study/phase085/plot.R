options(scipen=99,warn=1)
tab=function(p) read.delim(p,quote="",check.names=FALSE,comment.char="")
res=function(k) tab(paste0("phase06/results/",k,".tsv"))
dat=function(k) tab(paste0("phase08/data/",k,".tsv"))
base=subset(tab("phase05/baseline.tsv"),scenario=="primary")
L=base$line
display=function(v) ifelse(v=="Col","Col-0",v)
modes=c("loo","3v3","2v2")
labs=c("逐一留出","3 对 3","2 对 2")
navy="#112F47";ink="#234461";gray="#506A7B";pale="#EEF5F7";grid="#D7E3E8"
teal="#007F78";red="#C6433C";blue="#2467AD";gold="#B8650C"
cols=c(teal,blue,gold)
pct=function(x) sprintf("%.1f%%",100*x)
num=function(x) format(x,big.mark=",",trim=TRUE,scientific=FALSE)
boxx=function(x,y,w,h,c=pale) rect(x,y,x+w,y+h,col=c,border=NA)
seg=function(x,y,x1,y1,c=grid,w=1.3,lt=1) segments(x,y,x1,y1,col=c,lwd=w,lty=lt)
tx=function(x,y,s,z=18,c=ink,a=0,b=FALSE,rot=0) {
 text(x,y,s,adj=c(a,.5),cex=z/16.66667,col=c,font=if(b)2 else 1,srt=rot)
}
pt=function(x,y,c=teal,size=1.4,shape=16) points(x,y,pch=shape,cex=size,col=c)
key=function(x,y,label,col) {boxx(x,y-6,13,13,col);tx(x+22,y,label,17)}
ramp=function(x,pal,lo=0,hi=1) colorRampPalette(pal)(256)[round(pmax(0,pmin(1,(x-lo)/(hi-lo)))*255)+1]
grad=function(x,y,w,pal) {xx=x+(0:199)*w/200;boxx(xx,y,w/200+.5,15,colorRampPalette(pal)(200))}
tri=function(x,y,c=teal) polygon(x+c(-7,6,-7),y+c(-7,0,7),col=c,border=NA)
axes=function(xlim,ylim,xt,yt,xlab,ylab,xf=xt,yf=yt,left=115,right=1132,top=183,bottom=654){
 X=function(v) left+diff(c(left,right))*(v-xlim[1])/diff(xlim)
 Y=function(v) bottom-(bottom-top)*(v-ylim[1])/diff(ylim)
 seg(left,Y(yt),right,Y(yt));tx(left-16,Y(yt),yf,17,gray,1)
 seg(left,bottom,right,bottom,gray);seg(left,top,left,bottom,gray)
 seg(X(xt),bottom,X(xt),bottom+6,gray)
 tx(X(xt),bottom+25,xf,17,gray,.5);tx((left+right)/2,bottom+63,xlab,19,ink,.5,TRUE)
 tx(38,(bottom+top)/2,ylab,18,ink,.5,TRUE,90)
 list(X=X,Y=Y)
}
labels=c("研究设计与计算流程","稳定候选基因筛选","主成分分析","样本相关性热图","差异表达火山图","MA 图","品系间差异表达比较","基因名单稳定性热图","同向再检出率分布","样本量与稳定性","显著性阈值敏感性","效应量与稳定性","表达量与稳定性","跨品系交集","候选基因聚类热图","GO 功能富集","样本标签敏感性","并行计算性能")
args=commandArgs(TRUE)
types=strsplit(args[1],",")[[1]]
ids=if(length(args)>1)as.integer(args[-1]) else c(16,19)
fig=function(i,title,sub,foot,fun,h=800){
 if(!i%in%ids)return()
 message(i," ",title)
 for(type in types){
  path=sprintf("phase085/%s/%02d.%s",type,i,if(type=="svg")"svg" else "png")
  font="Microsoft YaHei"
  if(type=="svg")svg(path,width=12,height=h/100,family=font,pointsize=12,bg="white") else
    png(path,width=12,height=h/100,units="in",res=if(type=="png")300 else 86,type="cairo",family=font,pointsize=12,bg="white")
  par(mar=rep(0,4),xaxs="i",yaxs="i",lend="round",family=font)
  plot.new();plot.window(c(0,1200),c(h,0))
  boxx(42,36,6,68,teal);tx(66,55,title,32,navy,0,TRUE);tx(66,94,sub,18,gray)
  tx(1154,52,sprintf("FIG.  %02d",i),18,teal,1,TRUE)
  seg(44,h-59,1156,h-59)
  tx(45,h-30,foot,16,gray);tx(1155,h-30,"GSE107988",16,teal,1,TRUE)
  fun()
  dev.off()
 }
}
d=tab("phase085/tests.tsv")
fmt=function(v) ifelse(v<.001,sprintf("%.1e",v),sprintf("%.3f",v))
fig(16,"67 个稳定候选基因的 GO 富集结果","非废弃条目按原始 P 值排序，展示前 8 项   /   气泡面积对应命中数   /   背景 17,812 个基因",
 "组内 BH 校正 3,030 项，五组联合 BH 校正 15,150 项。联合结果仅作探索，不能替代组内结论。",function(){
 z=head(subset(d,group=="E" & !legacy),8)
 stopifnot(identical(z$go_id,head(subset(tab("phase06GO/hits.tsv"),group=="all")$go_id,8)))
 names=c("茉莉酸响应","脂肪酸响应","次生代谢过程","苯丙烷代谢过程","硝酸盐代谢过程","硝酸盐同化","L-色氨酸生物合成","吲哚烷基胺生物合成")
 boxx(45,122,1110,52,"#FFF1DE");tx(65,148,"组内无显著条目    /    最小校正 P = 0.391",19,"#895216",0,TRUE)
 tx(1132,148,"联合校正下 12 项达标，其中 2 项已废弃",18,"#895216",1,TRUE)
 y=257+0:7*52
 X=function(x)385+x*8
 tx(c(55,264),208,c("生物过程","GO 编号"),17,gray,0,TRUE)
 tx(c(545,800,945,1090),208,c("富集倍数","原始 P","组内校正 P","联合校正 P"),17,gray,.5,TRUE)
 seg(X(0:4*10),229,X(0:4*10),650);seg(385,y,712,y,grid,1,3)
 tx(55,y,names,16,ink,0,TRUE);tx(262,y,z$go_id,15,gray)
 pt(X(z$fold),y,teal,sqrt(z$k_set)*1.96);tx(X(z$fold),y,z$k_set,14,"white",.5,TRUE)
 tx(800,y,sprintf("%.5f",z$p),17,ink,.5);tx(945,y,fmt(z$q_group),18,navy,.5,TRUE)
 tx(1090,y,fmt(z$q_global),18,teal,.5,TRUE)
 tx(X(0:4*10),672,0:4*10,16,gray,.5)
 tx(55,706,"图中两列校正值的检验范围不同。硝酸盐同化仅命中 NIA2 和 NLP2 两个基因。",16,gray)
})
fig(19,"五组候选基因的 GO 富集比较","单元格为五组联合 BH 校正 P 值   /   深色表示统计证据较强   /   星号表示联合校正 P < 0.05",
 "展示最小联合校正 P 值排名前 10 的非废弃条目及硝酸盐同化。各组重叠，不能视为独立重复。",function(){
 id=c(readLines("phase085/heatmap_ids.txt"),"GO:0042128")
 dict=c("0036294"="细胞对氧水平降低的响应","0071453"="细胞对氧水平的响应","0071456"="细胞对缺氧的响应","0036293"="氧水平降低响应","0070482"="氧水平响应","0001666"="缺氧响应","0019748"="次生代谢过程","0006979"="氧化应激响应","0009617"="细菌响应","0042430"="含吲哚化合物代谢","0042128"="硝酸盐同化")
 y=212+(0:10)*44
 tx(50,y,unname(dict[sub("GO:","",id)]),17,navy,0,TRUE);tx(383,y,id,15,gray,1)
 pal=c("#EEF4F6","#89CFC2","#0B777B","#103752")
 for(i in 1:5){
 z=d[d$group==LETTERS[i],];v=z$q_global[match(id,z$go_id)]
 x=406+(i-1)*150
 tx(x+73,141,c("至少 10 个品系","11 个品系同向","逐一留出稳定","3 对 3 稳定","最严格筛选")[i],16,ink,.5,TRUE)
 tx(x+73,170,paste0(LETTERS[i],"  ·  ",num(z$n_set[1])),16,gray,.5)
 t=pmin(1,sqrt(-log10(v)/30))
 boxx(x,y-20,146,40,ramp(t,pal));tx(x+73,y,paste0(fmt(v),ifelse(v<.05," *","")),16,ifelse(t>.51,"white",navy),.5,TRUE)
 }
 tx(50,711,"组内校正后显著条目数",17,navy,0,TRUE)
 tx(479+0:4*150,711,tab("phase085/summary.tsv")$within_BH,19,teal,.5,TRUE)
})
