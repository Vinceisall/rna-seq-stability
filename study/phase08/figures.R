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
ids=if(length(args)>1)as.integer(args[-1]) else 1:18
fig=function(i,title,sub,foot,fun,h=800){
 if(!i%in%ids)return()
 message(i," ",title)
 for(type in types){
  path=sprintf("phase08/%s/%02d.%s",type,i,if(type=="svg")"svg" else "png")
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
fig(1,labels[1],"拟南芥根组织   /   1 mM 与 10 mM 硝酸钾处理   /   每个品系每组 4 个生物学重复",
 "同一研究内的重采样共享样本。两套争议标签方案分别报告。",function(){
 for(i in 1:3){
 x=55+(i-1)*378
 boxx(x,147,326,129,pale);boxx(x,147,326,4,teal)
 tx(x+20,185,c("208 份计数表","104 个样本","13 个品系")[i],25,navy,0,TRUE)
 tx(x+20,233,c("核对表头、编号与原始计数","两次技术测序按基因合并","每品系 8 个生物学样本")[i],18)
 if(i<3){seg(x+332,212,x+362,212,teal,2);tri(x+363,212)}
 }
 seg(970,276,970,307,teal,2);seg(310,307,970,307,teal,2);seg(c(310,895),307,c(310,895),339,teal,2)
 for(i in 1:2){
 x=c(55,637)[i];co=c(teal,blue)[i]
 boxx(x,338,500,143,if(i==1)"#E0F3EF" else "#EAF1FB")
 tx(x+20,372,c("主分析    /    11 个品系","标签敏感性    /    2 个品系")[i],22,co,0,TRUE)
 tx(x+20,415,c("11 × 61 = 671 项","2 套标签 × 2 × 61 = 244 项")[i],24,navy,0,TRUE)
 tx(x+20,452,c("88 个样本，分组标识一致","按 GEO 注释与计数文件标识分别拟合")[i],17)
 }
 seg(c(310,895),481,c(310,895),508,teal,2);seg(310,508,895,508,teal,2);seg(600,508,600,535,teal,2)
 boxx(55,535,1082,74,navy);tx(596,572,"915 项分析任务     /     46 对任务复用计算     /     869 个不同模型",24,"white",.5,TRUE)
 tx(55,650,"每套分组的 61 个组合",19,teal,0,TRUE)
 tx(55,694,"1 次全样本基准     +     8 次逐一留出     +     16 次 3 对 3     +     36 次 2 对 2",23,navy,0,TRUE)
})
fig(2,labels[2],"11 个主分析品系   /   跨品系比较限定在全部基准模型都有有效校正值的基因",
 "逐行列出筛选条件及数量。最后一步同时要求 671 项主分析全部显著且方向一致。",function(){
 cross=res("cross_line")
 n=c(33602,nrow(cross),sum(cross$complete),sum(cross$complete & cross$significant>=10),sum(cross$same_direction_all),nrow(res("consistent_67")))
 stopifnot(all(n==c(33602,17827,17812,1352,996,67)))
 y=seq(181,660,length.out=6)
 seg(93,y[1],93,y[6],grid,4)
 for(i in 1:6){
 co=if(i==6)teal else navy
 boxx(135,y[i]-37,993,74,if(i==6)"#D9F2EC" else pale)
 pt(93,y[i],co,3.6);tx(93,y[i],i,17,"white",.5,TRUE)
 tx(165,y[i],c("原始计数表中的基因","通过全部 11 个品系的计数过滤","全部品系的全样本校正 P 值均有效","至少 10 个品系显著","11 个品系均显著且表达方向一致","所有重采样组合也均显著且方向一致")[i],21,co,0,i==6)
 tx(1095,y[i],num(n[i]),30,co,1,TRUE)
 }
 key(690,660,"28 上调",red);key(815,660,"39 下调",blue)
})
fig(3,"88 个样本的主成分分析","盲法方差稳定化后，按跨样本方差选择前 500 个基因   /   每个点代表一个生物学样本",
 "虚线框标出 GABI_699B09 的 8 个样本。主成分仅描述样本差异，不用于直接剔除样本。",function(){
 d=dat("pca");v=dat("variance")$percent
 key(115,145,"1 mM",teal);key(248,145,"10 mM",gold)
 a=axes(c(-31,31),c(-18,8),seq(-30,30,10),seq(-15,5,5),sprintf("PC1   (%.2f%%)",v[1]),sprintf("PC2   (%.2f%%)",v[2]))
 seg(a$X(0),183,a$X(0),654,grid,1.6,2)
 pt(a$X(d$PC1),a$Y(d$PC2),adjustcolor(ifelse(d$kno3_mM==1,teal,gold),.75),1.5)
 rect(a$X(-28),a$Y(-10),a$X(27),a$Y(-17),border=gray,lty=2,lwd=1.6)
 tx(610,a$Y(-13.5),"GABI_699B09",19,gray,.5,TRUE)
})
fig(4,"样本间表达相关性","88 个样本按浓度、品系与重复编号排列   /   17,827 个共同保留基因的方差稳定化表达值",
 "两轴排序一致。每个色块代表一对样本的 Pearson 相关系数，色阶从 0.91 开始。",function(){
 d=dat("pca");o=order(d$kno3_mM,match(d$line,L),d$biological_replicate)
 r=as.matrix(dat("correlation")[,-1])[o,o];pal=c("#F4F5EC","#A9DDD3","#218D91","#143956")
 x=144;y=175;w=6.1
 for(i in 1:88)boxx(x+0:87*w,y+(i-1)*w,w+.25,w+.25,ramp(r[i,],pal,.91,1))
 seg(x+44*w,y,x+44*w,y+88*w,"white",2.8);seg(x,y+44*w,x+88*w,y+44*w,"white",2.8)
 tx(x+c(22,66)*w,145,c("1 mM","10 mM"),19,ink,.5,TRUE)
 tx(60,y+c(22,66)*w,c("1 mM","10 mM"),19,ink,.5,TRUE,90)
 for(k in 0:1){tx(x+(2+4*(0:10)+44*k)*w,163,1:11,12,gray,.5);tx(126,y+(2+4*(0:10)+44*k)*w,1:11,13,gray,1)}
 tx(756,170,"品系编号",20,navy,0,TRUE)
 tx(756,212+31*(0:10),sprintf("%02d",1:11),16,teal,0,TRUE);tx(803,212+31*(0:10),display(L),17)
 tx(756,578,"Pearson 相关系数",19,navy,0,TRUE);grad(756,608,330,pal)
 tx(756+c(0,110,220,330),646,c("0.91","0.94","0.97","1.00"),16,gray,.5)
 tx(756,691,sprintf("最小值 %.3f",min(r)),17,gray)
})
for(i in 5:6)fig(i,if(i==5)"Col-0 差异表达火山图" else "Col-0 平均表达量与表达变化",
 "1 mM 相对 10 mM   /   4 对 4   /   DESeq2 Wald 检验，BH 校正 P < 0.05",
 "18,602 个受检基因中，5 个缺少校正值，图中展示其余 18,597 个。颜色仅按显著性与方向划分。",function(){
 d=dat("Col");d=d[!is.na(d$padj),];lf=d$log2FoldChange
 stopifnot(nrow(d)==18597,all(d$padj>0))
 key(115,143,"上调  2,054",red);key(320,143,"下调  1,555",blue);key(512,143,"未达显著  14,988","#A1B3BD")
 if(i==5){
 a=axes(c(-8,8),c(-3,150),seq(-8,8,2),seq(0,150,30),"log2 倍数变化","-log10 (校正 P 值)")
 x=a$X(lf);y=a$Y(-log10(d$padj))
 }else{
 a=axes(c(.6,5.2),c(-8,8),1:5,seq(-8,8,2),"归一化平均计数（对数刻度）","log2 倍数变化",xf=c("10","100","1,000","10,000","100,000"))
 x=a$X(log10(d$baseMean));y=a$Y(lf)
 }
 u=ifelse(d$padj>=.05,1,ifelse(lf>0,2,3))
 for(k in 1:3)pt(x[u==k],y[u==k],adjustcolor(c("#9BAFBD",red,blue)[k],c(.3,.58,.58)[k]),if(k==1).36 else .53)
 if(i==5){seg(115,a$Y(-log10(.05)),1132,a$Y(-log10(.05)),gray,1.4,2);tx(1120,618,"P 校正值 = 0.05",16,gray,1)}else seg(115,a$Y(0),1132,a$Y(0),gray,1.3,2)
})
fig(7,"各品系的显著差异表达基因数","11 个品系的 4 对 4 基准模型   /   1 mM 相对 10 mM   /   按显著基因总数降序排列",
 "上调与下调均以 BH 校正 P < 0.05 判定。各品系受检基因范围略有差异。",function(){
 d=base[order(-base$significant),];stopifnot(all(d$positive+d$negative==d$significant))
 key(275,142,"上调",red);key(405,142,"下调",blue);tx(1107,142,"总数",17,gray,.5)
 y=196+(0:10)*44;X=function(x)275+x*.195
 for(v in 0:3*1000){seg(X(v),172,X(v),664);tx(X(v),691,num(v),16,gray,.5)}
 tx(252,y,display(d$line),18,ink,1,TRUE)
 boxx(275,y-14,.195*d$positive,28,red);boxx(X(d$positive),y-14,.195*d$negative,28,blue)
 tx(X(d$positive/2),y,num(d$positive),16,"white",.5,TRUE)
 tx(X(d$positive+d$negative/2),y,num(d$negative),16,"white",.5,TRUE);tx(1107,y,num(d$significant),20,navy,.5,TRUE)
})
fig(8,"不同品系的显著基因名单稳定性","每轮显著基因集合与本品系全样本基准的 Jaccard 相似度中位数   /   数值越大，重合度越高",
 "阈值为 BH 校正 P < 0.05。每个品系分别汇总 8、16、36 次重采样，按 3 对 3 中位数降序排列。",function(){
 d=res("line_comparison");d=d[order(-d$median_jaccard.3v3),]
 y=199+(0:10)*43;tx(242,y,display(d$line),18,ink,1,TRUE)
 pal=c("#EDF6F5","#9EDCD0","#298D8C","#103959")
 for(k in 1:3){
 x=268+(k-1)*230;v=d[[paste0("median_jaccard.",modes[k])]]
 tx(x+113,150,labs[k],20,navy,.5,TRUE)
 boxx(x,y-20,226,40,ramp(v,pal,.3,.81))
 tx(x+113,y,sprintf("%.3f",v),19,ifelse(v>.59,"white",navy),.5,TRUE)
 }
 tx(997,203,"Jaccard",17,navy,0,TRUE)
 boxx(1005,242+0:299,26,1.5,colorRampPalette(rev(pal))(300))
 tx(1045,242+300*(.81-c(.8,.7,.6,.5,.4,.3))/.51,sprintf("%.2f",.8-0:5*.1),16,gray)

})
fig(9,"同向再检出率的分布","每轮计算全样本显著基因中仍显著且方向相同的比例   /   11 个主分析品系",
 "宽度表示每组内的相对密度，白点为中位数，粗线为四分位距。各轮共享样本。",function(){
 d=subset(res("run_metrics"),alpha==.05 & scenario=="primary")
 a=axes(c(.4,3.6),c(0,1),1:3,0:5/5,"重采样方式","同向再检出率",paste0(labs,"  (n = ",c(88,176,396),")"),paste0(0:5*20,"%"),top=158)
 for(k in 1:3){
 v=d$retention[d$mode==modes[k]];dens=density(v,from=min(v),to=max(v))
 w=dens$y/max(dens$y)*91;x=a$X(k);y=a$Y(dens$x)
 polygon(c(x-w,rev(x+w)),c(y,rev(y)),col=adjustcolor(cols[k],.33),border=cols[k],lwd=2)
 q=a$Y(quantile(v,c(.25,.5,.75)));seg(x,a$Y(min(v)),x,a$Y(max(v)),cols[k],1.5)
 seg(x,q[1],x,q[3],cols[k],10);pt(x,q[2],"white",1.25)
 tx(x+105,q[2],pct(median(v)),19,cols[k],0,TRUE)
 }
})
fig(10,"样本量减少时，显著基因的再检出率下降","细线表示各品系的同向再检出率中位数，粗线表示同一模式下全部主分析任务的中位数",
 "逐一留出包含 3 对 4 和 4 对 3。不同模式共享样本，连线仅展示变化趋势。",function(){
 a=axes(c(1.72,3.87),c(.15,.95),c(2,3,3.5),seq(.2,.9,.1),"每组平均样本数","同向再检出率",c("2   (2 对 2)","3   (3 对 3)","3.5   (逐一留出)"),paste0(2:9*10,"%"),top=162)
 d=res("line_comparison");s=subset(res("primary_summary"),alpha==.05)
 x=a$X(c(2,3,3.5))
 for(j in 1:11){
 y=a$Y(unlist(d[j,paste0("median_retention.",rev(modes))]))
 lines(x,y,col="#97B9CA",lwd=1.5);pt(x,y,"#85ACBF",.85)
 }
 v=s$median_retention[match(rev(modes),s$mode)]
 lines(x,a$Y(v),col=teal,lwd=4.5);pt(x,a$Y(v),teal,1.8)
 tx(x,a$Y(v)-65,pct(v),21,teal,.5,TRUE)
})
fig(11,"不同显著性阈值下的再检出率","每个阈值均重新确定全样本显著基因集合   /   每个点表示对应重采样模式下的任务中位数",
 "虚线为主分析阈值 0.05。阈值按类别等距排列，阈值改变时分母也随之改变。",function(){
 d=res("primary_summary")
 a=axes(c(.7,4.55),c(.25,.89),1:4,3:8/10,"BH 校正 P 值阈值","同向再检出率",c("0.001","0.01","0.05","0.10"),paste0(3:8*10,"%"),top=184)
 seg(a$X(3),c(183,245,334,552),a$X(3),c(217,302,520,654),gray,1.5,2)
 for(k in 1:3){
 key(125+189*(k-1),142,labs[k],cols[k])
 u=d[d$mode==modes[k],];v=u$median_retention[order(u$alpha)]
 x=a$X(1:4);y=a$Y(v)
 lines(x,y,col=cols[k],lwd=3);pt(x,y,cols[k],1.6,c(16,17,15)[k])
 boxx(x-36,y-38,72,23,"white");tx(x,y-26,pct(v),18,cols[k],.5,TRUE)
 }
})
for(i in 12:13)fig(i,if(i==12)"效应量与同向再检出频率" else "平均表达量与同向再检出频率",
 if(i==12)"按基准显著基因的绝对 log2 倍数变化，在品系内分为四组" else "按基准显著基因的归一化平均计数，在品系内分为四组",
 "先计算每个基因的同向再检出频率，再取组内均值及 11 个品系的中位数。仅描述关联。",function(){
 feature_id=if(i==12)"abs_lfc" else "expression"
 u=res("quartile_summary");d=u[u$feature==feature_id,]
 a=axes(c(.45,4.55),c(0,1.06),1:4,0:5/5,if(i==12)"绝对效应量四分组" else "表达量四分组","同向再检出频率",c("Q1  最低","Q2","Q3","Q4  最高"),paste0(0:5*20,"%"),top=181)
 for(k in 1:3){
 key(125+190*(k-1),141,labs[k],cols[k])
 b=d[d$mode==modes[k],];v=b$mean_rate[order(b$quartile)]
 x=a$X(1:4)+(k-2)*62;y=a$Y(v)
 boxx(x-27,y,54,654-y,cols[k]);tx(x,y-17,pct(v),16,cols[k],.5,TRUE)
 }
})

fig(14,"跨品系显著基因交集","按互斥交集的基因数降序展示前 15 组   /   仅纳入全部 11 个品系校正值均有效的 17,812 个基因",
 "实心点表示显著，浅色点表示未达显著。未显示全部品系均不显著的基因及其余较小交集。",function(){
 d=read.delim("phase08/data/intersections.tsv",colClasses=c("character","integer"))
 stopifnot(sum(d$count)==17812)
 d=head(d[d$pattern!="00000000000",],15)
 x=273+0:14*60;y=392+0:10*30
 for(v in c(0,500,1000)){yy=350-.18*v;seg(238,yy,1147,yy);tx(215,yy,num(v),16,gray,1)}
 tx(56,245,"基因数",19,navy,0,TRUE)
 boxx(x-19,350-.18*d$count,38,.18*d$count,c(teal,rep("#507BA4",14)))
 tx(x,330-.18*d$count,d$count,16,navy,.5,TRUE)
 boxx(49,y[seq(1,11,2)]-14,1100,28,pale)
 tx(222,y,display(L),17,navy,1,TRUE)
 for(j in seq_along(x)){
 v=which(strsplit(d$pattern[j],"")[[1]]=="1")
 pt(rep(x[j],11),y,"#D1DFE7",1.1)
 co=if(j==1)teal else navy
 seg(x[j],min(y[v]),x[j],max(y[v]),co,3)
 pt(rep(x[j],length(v)),y[v],co,1.55)
 }
})
fig(15,"67 个稳定候选基因的跨品系表达变化","11 个品系全样本模型   /   按 log2 倍数变化向量的欧氏距离进行平均连接层次聚类",
 "红色表示 1 mM 组上调，蓝色表示下调。色阶显示原始 log2 倍数变化，未按行标准化。",function(){
 d=dat("effects");m=as.matrix(d[,-1]);rownames(m)=d$id
 h=hclust(dist(m),method="average");m=m[h$order,]
 y=279+0:66*21;xx=389+0:10*68
 pal=c("#15447A","#639CCE","#F6F7F4","#EC9A83","#A92C3F")
 grad(781,120,324,pal);tx(781+0:4*81,151,c("-6","-3","0","3","6"),16,gray,.5)
 tx(755,128,"log2 倍数变化",17,ink,1,TRUE)
 key(53,148,"上调 28",red);key(196,148,"下调 39",blue)
 nodeX=nodeY=numeric(66)
 for(i in 1:66){
 children=h$merge[i,]
 childY=sapply(children,function(j)if(j<0)y[match(-j,h$order)] else nodeY[j])
 childX=sapply(children,function(j)if(j<0)187 else nodeX[j])
 nodeX[i]=187-137*h$height[i]/max(h$height);nodeY[i]=mean(childY)
 seg(nodeX[i],childY[1],nodeX[i],childY[2],gray,1.1)
 seg(nodeX[i],childY,childX,childY,gray,1.1)
 }
 tx(352,y,rownames(m),15,navy,1)
 for(j in 1:11){
 boxx(xx[j]-28,y-9.8,66,19.6,ramp(m[,j],pal,-6.02,6.02))
 tx(xx[j]-14,257,display(colnames(m)[j]),14,navy,0,TRUE,44)
 }
},h=1750)
fig(16,"GO 功能富集的探索性结果","67 个候选基因   /   背景为 17,812 个可评价基因   /   按原始 P 值展示前 8 个非废弃条目",
 "气泡面积与命中数成正比。BH 校正涵盖 3,030 个条目，图中条目均未达到显著水平。",function(){
 d=head(subset(tab("phase06GO/hits.tsv"),group=="all"),8)
 stopifnot(all(d$go_id==paste0("GO:",c("0009753","0070542","0019748","0009698","0042126","0042128","0000162","0046219"))),all(d$q>.05))
 names=c("茉莉酸响应","脂肪酸响应","次生代谢过程","苯丙烷代谢过程","硝酸盐代谢过程","硝酸盐同化","L-色氨酸生物合成","吲哚烷基胺生物合成")
 y=221+0:7*56
 X=function(v)426+v*12
 boxx(47,130,1103,55,"#FFF2DF")
 tx(67,157,"所有条目均未通过多重检验校正",19,"#925209",0,TRUE)
 tx(1125,157,sprintf("最小校正 P 值  %.3f",min(d$q)),19,"#925209",1,TRUE)
 seg(X(0:4*10),195,X(0:4*10),652)
 tx(50,y,names,17,ink,0,TRUE);tx(398,y,d$go_id,15,gray,1)
 seg(425,y,931,y,grid,1,3)
 pt(X(d$fold),y,adjustcolor(teal,.84),sqrt(d$target_hits)*1.90)
 tx(X(d$fold),y,d$target_hits,14,"white",.5,TRUE)
 tx(1115,y,sprintf("P = %.5f",d$p),17,ink,1)
 tx(X(0:4*10),671,0:4*10,16,gray,.5);tx(X(20),710,"富集倍数",19,navy,.5,TRUE)
})
fig(17,"标签归属改变了哪些显著基因？","两种标签方案的 4 对 4 基准结果   /   每个品系使用两套标签下共同通过过滤的基因",
 "名单差异总数为两侧独有基因之和。两套标识的真实归属仍待核实，未纳入主分析。",function(){
 d=subset(res("label_pairs"),mode=="full");stopifnot(all(d$geo_only+d$file_only==d$symmetric_diff))
 key(69,154,"仅 GEO 注释方案显著",blue);key(394,154,"两套方案均显著",teal);key(676,154,"仅计数文件方案显著",gold)
 for(i in 1:2){
 y=228+(i-1)*247
 tx(69,y,d$line[i],23,navy,0,TRUE)
 tx(1129,y,sprintf("Jaccard  %.3f",d$jaccard[i]),19,gray,1,TRUE)
 v=as.numeric(d[i,c("geo_only","both","file_only")])
 x=69+c(0,cumsum(v)[1:2])*.32
 boxx(x,y+34,v*.32,61,c(blue,teal,gold));tx(x+v*.16,y+64,num(v),18,"white",.5,TRUE)
 tx(69,y+135,sprintf("显著总数     %s  vs  %s",num(d$geo_sig[i]),num(d$file_sig[i])),18)
 tx(507,y+135,sprintf("数量净差   %d",abs(diff(c(d$geo_sig[i],d$file_sig[i])))),18,gray)
 tx(1129,y+135,sprintf("名单差异   %d 个基因",d$symmetric_diff[i]),21,navy,1,TRUE)
 }
 seg(69,425,1131,425)
 tx(69,692,"两品系中，共同显著但表达方向相反的基因均为 0 个。",18,gray)
})
fig(18,"双进程计算的时间与内存开销","相同的 9 项任务，对应 8 个不同模型   /   计入启动时间   /   两种模式的模型文件完全一致",
 "工作集每 250 毫秒采样一次，可能重复计算共享内存。本次小批测试结果不代表全量运行性能。",function(){
 d=rbind(read.csv("phase04/clean.csv"),read.csv("phase04/performance.csv")[2,])
 stopifnot(identical(d$Workers,1:2))
 for(k in 1:2){
 x=68+(k-1)*572;v=if(k==1)d$Seconds else d$PeakMiB
 lim=if(k==1)60 else 2500
 tx(x,167,c("整批耗时  /  秒","采样工作集峰值  /  MiB")[k],22,navy,0,TRUE)
 Y=function(a)580-342*a/lim
 ticks=if(k==1)0:3*20 else 0:5*500
 seg(x+65,Y(ticks),x+475,Y(ticks));tx(x+51,Y(ticks),num(ticks),15,gray,1)
 bx=x+c(174,366)
 boxx(bx-59,Y(v),118,580-Y(v),c("#507BA4",teal))
 tx(bx,Y(v)-23,if(k==1)sprintf("%.2f",v) else sprintf("%.1f",v),20,navy,.5,TRUE)
 tx(bx,610,c("单进程","双进程"),18,ink,.5)
 boxx(x,652,478,58,pale)
 txt=if(k==1)sprintf("耗时缩短 %.1f%%",100*(1-v[2]/v[1])) else sprintf("采样峰值为单进程的 %.2f 倍",v[2]/v[1])
 tx(x+239,680,txt,21,teal,.5,TRUE)
 }
})
