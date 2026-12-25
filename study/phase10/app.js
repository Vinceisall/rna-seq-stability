'use strict';
const $=id=>document.getElementById(id), text=(cn,en)=>english?en:cn
let D,english=false,page=0,line='Col',alpha=.05,mode='loo',group='E',metric='median_jaccard',adjust='q_group',view='volcano',feature='abs_lfc',aspect='all',crossMin=11,dir='all',labelLine='SALK_035980',charts=[],timer
const esc=s=>String(s).replaceAll('&','&amp;').replaceAll('<','&lt;').replaceAll('>','&gt;').replaceAll('"','&quot;')
const titles=()=>text(['研究总览','样本质量','差异表达','稳定性比较','样本量分析','阈值敏感性','跨品系比较','候选基因','GO 功能富集','标签敏感性','方法与性能','科研图册'],['Overview','Sample quality','Expression','Stability','Sample size','Thresholds','Across lines','Candidates','GO enrichment','Label sensitivity','Methods','Figure library'])
const art=JSON.parse($('art').textContent)

const urls=new Map(),indexByLine=new Map(),queryByPage=new Map()
function decode64(s){
 if(typeof Uint8Array.fromBase64==='function')return Uint8Array.fromBase64(s)
 const raw=atob(s),out=new Uint8Array(raw.length)
 for(let i=0;i<raw.length;i++)out[i]=raw.charCodeAt(i)
 return out
}
function imageURL(i){
 if(!urls.has(i))urls.set(i,URL.createObjectURL(new Blob([decode64(art[i])],{type:'image/png'})))
 return urls.get(i)
}
function lookup(k,id){
 if(!indexByLine.has(k))indexByLine.set(k,new Map(D.model[k].map(row=>[row[0],row])))
 return indexByLine.get(k).get(id)
}
function resetPageState(){queryByPage.delete(page)}
const name=x=>x==='Col'?'Col-0':x
const modeNames=()=>text({loo:'逐一留出','3v3':'3 对 3','2v2':'2 对 2',full:'全样本'},{loo:'Leave one out','3v3':'3 vs 3','2v2':'2 vs 2',full:'Full'})
const modes=['loo','3v3','2v2'],thresholds=[.001,.01,.05,.1]
const nf=x=>Number(x).toLocaleString('en-US'),pct=x=>(100*x).toFixed(1)+'%',fmt=x=>x==null||x==='NA'?'—': +x===0?'0':+x<.001&&+x>0?(+x).toExponential(2):(+x).toFixed(3)
let palette={};const css=k=>palette[k]??(palette[k]=getComputedStyle(document.body).getPropertyValue('--'+k).trim())
const legend=(...rows)=>'<div class="legend">'+rows.map(([col,v])=>'<span><i style="background:var(--'+col+')"></i>'+esc(v)+'</span>').join('')+'</div>'
const card=(k,v,h='')=>'<div class="card"><p>'+k+'</p><strong>'+v+'</strong><small>'+h+'</small></div>'
const cards=rows=>'<div class="cards">'+rows.map(a=>card(...a)).join('')+'</div>'
const note=x=>'<div class="note">'+x+'</div>'
const panel=(title,content,hint='')=>'<section><h2>'+title+'</h2>'+(hint?'<p>'+hint+'</p>':'')+content+'</section>'
const png=i=>'<a class="btn" href="'+imageURL(i-1)+'" download="GSE107988-Fig'+i+'.png">'+text('下载图 ','Figure ')+i+' · PNG</a>'
const figbar=(...ids)=>'<div class="bar">'+ids.map(png).join('')+'</div>'
const picker=(id,label,options,val)=>'<label>'+label+'<select id="'+id+'">'+options.map(a=>'<option value="'+a[0]+'" '+(String(a[0])===String(val)?'selected':'')+'>'+esc(a[1])+'</option>').join('')+'</select></label>'
const selLine=()=>picker('line',text('品系','Line'),D.base.map(x=>[x.line,name(x.line)]),line)
const selAlpha=()=>picker('alpha',text('校正 P <','Adjusted P <'),thresholds.map(x=>[x,x]),alpha)
const selMode=()=>picker('mode',text('重采样','Resampling'),modes.map(x=>[x,modeNames()[x]]),mode)
const bar=(...items)=>'<div class="bar">'+items.join('')+'</div>'
const directions=()=>picker('dir',text('方向','Direction'),[['all',text('全部','All')],['up',text('上调','Up')],['down',text('下调','Down')]],dir)
const graph=(id,h,wide=false)=>'<div class="chart '+(wide?'chartwide':'')+'"><canvas id="'+id+'" style="height:'+h+'px"></canvas></div>'
function csv(rows,keys,file){
 const cell=v=>'"'+String(v??'').replace(/^[=+@]/,"'$&").replaceAll('"','""')+'"'
 const content=[keys,...rows.map(r=>keys.map(k=>r[k]))].map(x=>x.map(cell).join(',')).join('\r\n')
 const a=document.createElement('a');a.href=URL.createObjectURL(new Blob(['\ufeff',content],{type:'text/csv;charset=utf-8'}));a.download=file+'.csv';a.click();setTimeout(()=>URL.revokeObjectURL(a.href),1500)
}
function table(rows,cols,filename,action,placeholder){
 const root=$('table');const state=queryByPage.get(page)||{};let filtered,sort=state.sort||'',sign=state.sign||1,p=state.p||0
 root.innerHTML='<div class="row"><h2>'+text('数据明细','Records')+'</h2><div class="tools"><input type="search" aria-label="Search" id="search" placeholder="'+(placeholder||text('搜索表格…','Search records…'))+'"><button id="csv">'+text('导出筛选结果','Export')+' CSV</button></div></div><div class="scroll"><table><thead></thead><tbody></tbody></table></div><div class="pager"><span id="total"></span><button id="prev">←</button><b id="pages"></b><button id="next">→</button></div>'
 const keys=Object.keys(rows[0]||{})
 function show(){
  const count=Math.max(1,Math.ceil(filtered.length/12))
  p=Math.min(p,count-1)
  queryByPage.set(page,{q:$('search').value,sort,sign,p})
  $('csv').disabled=filtered.length===0
  root.querySelector('thead').innerHTML='<tr>'+cols.map(([k,h])=>'<th><button data-sort="'+k+'">'+h+(k==sort?(sign==1?' ↑':' ↓'):' ↕')+'</button></th>').join('')+'</tr>'
  root.querySelector('tbody').innerHTML=filtered.slice(p*12,p*12+12).map((r,i)=>'<tr>'+cols.map(([k,h,fn],j)=>{
   const val=esc(fn?fn(r[k],r):r[k]??'—')
   return '<td class="'+(['term','symbols','genes'].includes(k)?'term':'')+'">'+(!j&&action?'<button class="link" data-i="'+i+'">'+val+'</button>':val)+'</td>'
  }).join('')+'</tr>').join('')
  $('total').textContent=nf(filtered.length)+text(' 条记录',' records');$('pages').textContent=(p+1)+' / '+count;$('prev').disabled=!p;$('next').disabled=p>=count-1
  if(!filtered.length)root.querySelector('tbody').innerHTML='<tr><td colspan="'+cols.length+'">'+text('未找到记录，请尝试其他关键词。','No matches. Try another search.')+'</td></tr>';root.querySelector('.scroll').scrollTop=0
 }
 function filter(restore=false){
  const q=$('search').value.toLowerCase().trim()
  filtered=q?rows.filter(r=>Object.values(r).some(v=>String(v??'').toLowerCase().includes(q))):rows.slice()
  if(sort)filtered.sort((a,b)=>{let x=a[sort],y=b[sort];const left=x==null||x==='NA',right=y==null||y==='NA';if(left||right)return Number(left)-Number(right);return sign*(isFinite(x)&&isFinite(y)?x-y:String(x).localeCompare(String(y)))})
  if(!restore)p=0;show()
 }
 root.onclick=e=>{
 const b=e.target.closest('button');if(!b)return
 if(b.dataset.sort){sign=sort===b.dataset.sort?-sign:1;sort=b.dataset.sort;filter()}
 if(b.dataset.i!=null)action(filtered[p*12+Number(b.dataset.i)])
 }
 $('csv').onclick=()=>csv(filtered,keys,filename);$('search').oninput=()=>filter()
 $('prev').onclick=()=>{p--;show()};$('next').onclick=()=>{p++;show()};$('search').value=state.q||'';filter(true)
}
function popup(html){$('body').innerHTML=html;$('detail').showModal()}
$('close').onclick=()=>$('detail').close()
function gene(r){
 const id=r.gene_id,a=D.annotations.find(x=>x.gene_id===id),c=D.consistent_67.find(x=>x.gene_id===id)
 const lines=D.base.map(x=>[name(x.line),lookup(x.line,id)]).filter(x=>x[1])
 popup('<h2>'+esc(id)+'</h2>'+(c?note((c.direction==='up'?text('稳定上调','Consistent up'):text('稳定下调','Consistent down'))+' · 671 '+text('项主分析','primary fits')+' · max BH '+fmt(c.max_padj)):'')+(a?'<h3>'+esc(a.symbols=='NA'?id:a.symbols)+'</h3>'+['BP','MF','CC'].map(k=>'<p><b>'+k+'</b>　'+esc(a[k]==='NA'?'—':a[k])+'</p>').join(''):'')+'<div class="scroll"><table><tr><th>'+text('品系','Line')+'</th><th>log2 FC</th><th>BH P</th></tr>'+lines.map(([k,v])=>'<tr><td>'+k+'</td><td>'+fmt(v[2])+'</td><td>'+fmt(v[3])+'</td></tr>').join('')+'</table></div>')
}
function chart(id,draw){
 function paint(){
 const el=$(id);if(!el)return
 const w=el.clientWidth,h=el.clientHeight,scale=Math.max(2,window.devicePixelRatio||1)
 el.width=w*scale;el.height=h*scale;const c=el.getContext('2d');c.scale(scale,scale)
 const hits=[],bins=new Map(),txt=(x,y,s,color='sub',align='left',size=12)=>{c.fillStyle=css(color);c.font=size+'px "Segoe UI","Microsoft YaHei",sans-serif';c.textAlign=align;c.textBaseline='middle';c.fillText(s,x,y)}
 const box=(x,y,a,b,col)=>{c.fillStyle=col.startsWith('#')||col.startsWith('rgb')?col:css(col);c.fillRect(x,y,a,b)}
 const path=(xy,col='line',width=1)=>{c.beginPath();xy.forEach(([x,y],i)=>i?c.lineTo(x,y):c.moveTo(x,y));c.strokeStyle=css(col);c.lineWidth=width;c.stroke()}
 const dot=(x,y,r,col,hint,click)=>{c.beginPath();c.arc(x,y,r,0,Math.PI*2);c.fillStyle=css(col);c.fill();if(hint)hits.push({x,y,r:Math.max(6,r),hint,click})}
 const area=(x,y,a,b,hint,click)=>hits.push({x:x+a/2,y:y+b/2,a:a/2,b:b/2,hint,click})
 draw({c,w,h,txt,box,path,dot,area})
 const gridKey=(x,y)=>Math.floor(x/16)+':'+Math.floor(y/16)
 for(const p of hits){
   const dx=p.a||p.r,dy=p.b||p.r
   for(let x=Math.floor((p.x-dx)/16);x<=Math.floor((p.x+dx)/16);x++)
    for(let y=Math.floor((p.y-dy)/16);y<=Math.floor((p.y+dy)/16);y++){
     const k=x+':'+y
     if(!bins.has(k))bins.set(k,[])
     bins.get(k).push(p)
    }
 }
 function hit(e){const rect=el.getBoundingClientRect(),x=e.clientX-rect.left,y=e.clientY-rect.top;let best,dist=Infinity
 for(const p of bins.get(gridKey(x,y))||[]){const dx=Math.abs(x-p.x),dy=Math.abs(y-p.y),d=dx*dx+dy*dy;if((p.a?dx<=p.a&&dy<=p.b:d<=p.r*p.r)&&d<dist){dist=d;best=p}}return best}
 el.onpointermove=e=>{const p=hit(e),tip=$('tip');tip.hidden=!p;el.style.cursor=p?.click?'pointer':'default';if(p){tip.textContent=p.hint;tip.style.left=Math.max(4,Math.min(innerWidth-tip.offsetWidth-6,e.clientX+12))+'px';tip.style.top=Math.max(5,Math.min(innerHeight-tip.offsetHeight-6,e.clientY+12))+'px'}}
 el.onpointerleave=()=>$('tip').hidden=true
 el.onclick=e=>{let p=hit(e);$('tip').hidden=true;if(p?.click)p.click()}
 }
 charts.push(paint);paint()
 const canvas=$(id),save=document.createElement('button')
 save.className='export';save.textContent=text('保存当前图形 PNG','Save current plot PNG')
 canvas.parentElement.after(save)
 save.onclick=()=>{
   const output=document.createElement('canvas'),mult=canvas.width/canvas.clientWidth
   output.width=canvas.width;output.height=canvas.height+Math.round(110*mult)
   const gr=output.getContext('2d')
   gr.fillStyle=css('paper');gr.fillRect(0,0,output.width,output.height)
   gr.drawImage(canvas,0,Math.round(78*mult))
   gr.scale(mult,mult);gr.fillStyle=css('ink');gr.font='bold 16px Microsoft YaHei'
   const head=canvas.closest('section').querySelector('h2').textContent
   gr.fillText(head,10,24,canvas.clientWidth-20)
   gr.font='12px Microsoft YaHei';gr.fillStyle=css('sub')
   const settings=Array.from(document.querySelectorAll('#main select')).map(x=>x.selectedOptions[0].textContent)
   const legendText=canvas.closest('section').querySelector('.legend')?.innerText.replaceAll('\n','  ')
   const info=id==='bubbles'?settings.join(' · '):id==='quartile'?settings[1]+' · BH < 0.05':id==='scatter'?'BH < '+alpha+' · 1 mM vs 10 mM':canvas.closest('section').querySelector('p')?.textContent||''
   gr.fillText(info,10,46,canvas.clientWidth-20)
   gr.fillText(legendText||titles()[page],10,66,canvas.clientWidth-20)
   gr.fillText('GSE107988   /   RNA-seq Stability Explorer',10,canvas.clientHeight+99,canvas.clientWidth-20)
   const link=document.createElement('a');link.href=output.toDataURL();link.download='GSE107988-'+id+'.png';link.click()
 }
}
const colors=['sea','dn','ochre']
function trend(id,names,series,max=1){
 chart(id,({w,h,path,txt,dot})=>{
 const x=i=>49+(w-89)*i/(names.length-1),y=v=>h-42-v/max*(h-71)
 for(let i=0;i<=4;i++){let v=max*i/4;path([[47,y(v)],[w-16,y(v)]]);txt(40,y(v),max==1?pct(v):fmt(v),'sub','right')}
 names.forEach((v,i)=>txt(x(i),h-19,v,'sub','center'))
 series.forEach(([label,values],j)=>{const co=colors[j];path(values.map((v,i)=>[x(i),y(v)]),co,2.8);values.forEach((v,i)=>{dot(x(i),y(v),5,co,label+'\n'+names[i]+' · '+pct(v));if(series.length===1)txt(x(i),y(v)-18,pct(v),co,'center',14)})})
 })
}
const tablePanel='<section id="table"></section>'
const trio=()=>legend(...modes.map((m,i)=>[colors[i],modeNames()[m]]))
const methodNote=()=>text('全样本作内部基准。各组合共享样本，2 对 2 仅作探索。','Full data are the internal reference. Subsets share samples. The 2 vs 2 results are exploratory.')
function bars(id){
 chart(id,({w,h,box,txt,area})=>{
 const left=111,scale=(w-left-45)/3800
 D.base.slice().sort((a,b)=>b.significant-a.significant).forEach((r,i)=>{
 const y=(i+.5)*h/11,a=r.positive*scale,b=r.negative*scale
 txt(left-8,y,name(r.line),'ink','right',11);box(left,y-6,a,12,'up');box(left+a,y-6,b,12,'dn')
 txt(left+a+b+5,y,r.significant,'sub');area(left,y-11,a+b,22,name(r.line)+'\n↑ '+r.positive+'   ↓ '+r.negative,()=>{line=r.line;alpha=.05;queryByPage.delete(2);go(2)})
 })
 })
}

function drawScatter(id,points,xLabel,yLabel,range,ref){
 chart(id,({w,h,path,txt,dot,c})=>{
 const [x0,x1,y0,y1]=range,X=v=>65+(v-x0)/(x1-x0)*(w-97),Y=v=>h-56-(v-y0)/(y1-y0)*(h-92)
 txt(10,13,yLabel,'ink');txt(w/2,h-12,xLabel,'ink','center')
 for(let i=0;i<=4;i++){
 let x=x0+(x1-x0)*i/4,y=y0+(y1-y0)*i/4
 path([[65,Y(y)],[w-27,Y(y)]]);txt(56,Y(y),+y.toFixed(2),'sub','right');txt(X(x),h-35,+x.toFixed(2),'sub','center')
 }
 
 for(const v of points){c.globalAlpha=v[2]==='muted'?.38:.81;dot(X(v[0]),Y(v[1]),v[3],v[2],v[4],v[5])}c.globalAlpha=1
 if(ref!=null){c.setLineDash([5,4]);path([[65,Y(ref)],[w-27,Y(ref)]],'sub');c.setLineDash([])}
 })
}
function scatter(rows,volcano){
 const pts=rows.filter(r=>r.padj!=null).map(r=>[volcano?r.lfc:Math.log10(r.mean),volcano?-Math.log10(Math.max(1e-300,r.padj)):r.lfc,r.padj>=alpha?'muted':r.lfc>0?'up':'dn',r.padj>=alpha?1.7:2.6,r.gene_id+'\nlog2 FC '+fmt(r.lfc)+' · BH '+fmt(r.padj),()=>gene(r)])
 pts.sort((a,b)=>a[3]-b[3])
 const xs=pts.map(v=>v[0]),ys=pts.map(v=>v[1])
 const low=x=>Math.floor(Math.min(...x,0)),hi=x=>Math.max(1,Math.ceil(Math.max(...x,0)))
 const bound=Math.max(hi(xs),-low(xs)),ymax=hi(ys)
 drawScatter('scatter',pts,volcano?'log2 FC':'log10 (baseMean)',volcano?'-log10 (BH P)':'log2 FC',volcano?[-bound,bound,0,Math.ceil(ymax/20)*20]:[low(xs),hi(xs),-Math.max(-low(ys),ymax),Math.max(-low(ys),ymax)],volcano?-Math.log10(alpha):0)
}
function heat(){
 chart('corr',({w,h,box,txt,area})=>{
 const s=D.pca.slice().sort((a,b)=>a.kno3_mM-b.kno3_mM),sz=Math.min(w-44,h-42)/88,x0=(w-88*sz)/2
 const map=Object.fromEntries(D.correlation.map(r=>[r.id,r]))
 for(let i=0;i<88;i++)for(let j=0;j<88;j++){
 const x=x0+j*sz,y=30+i*sz,a=s[i].sample_id,b=s[j].sample_id,v=+map[a][b],f=(v-.91)/.09
 box(x,y,sz+.3,sz+.3,'rgb('+[225-206*f,244-163*f,241-133*f].join(',')+')')
 area(x,y,sz,sz,a+'\n'+b+'\nr = '+v.toFixed(5))
 }
 box(x0+44*sz,30,1,88*sz,'paper');box(x0,30+44*sz,88*sz,1,'paper')
 txt(x0+22*sz,13,'1 mM','sub','center');txt(x0+66*sz,13,'10 mM','sub','center')
 })
}
const summary=()=>D.primary_summary.filter(r=>+r.alpha===alpha)
const metricNames=()=>text({median_jaccard:'Jaccard 相似度',median_retention:'同向再检出率',median_spearman:'Spearman 相关',median_abs_shift:'绝对效应量偏移'}, {median_jaccard:'Jaccard',median_retention:'Same-sign retention',median_spearman:'Spearman',median_abs_shift:'Absolute LFC shift'})
function paint(){
 charts=[];palette={};$('tip').hidden=true;const t=text
 const nav=titles()
 $('nav').innerHTML=nav.map((k,i)=>'<button class="'+(i===page?'on':'')+'" data-page="'+i+'"><span>'+String(i+1).padStart(2,'0')+'</span>'+k+'</button>').join('')
 $('stamp').textContent=t('GSE107988  /  离线研究报告','GSE107988  /  Offline report')
 $('lang').textContent=english?'中文':'EN';$('theme').textContent=document.body.classList.contains('dark')?t('浅色','Light'):t('深色','Dark')
 const render=(hint,html)=>{$('main').innerHTML='<h1>'+nav[page]+'</h1><p class="intro">'+hint+'</p>'+html}
 const idCol=['gene_id',t('基因','Gene')],lineCol=['line',t('品系','Line'),name],up=t('上调','Up'),down=t('下调','Down')
 const runColumns=[['task',t('任务','Task')],lineCol,['mode',t('模式','Mode'),k=>modeNames()[k]],['n_sig',t('显著数','Significant')],['retention',t('同向再检出','Retention'),pct],['jaccard','Jaccard',fmt],['spearman','Spearman',fmt],['reversals',t('反转','Reversals')],['omitted',t('移除样本','Omitted')]]
 const condition=(r)=>r.scenario==='primary'&&+r.alpha===alpha
 if(page===0){
 render(t('拟南芥根组织 · 1 mM 相对 10 mM 硝酸钾 · DESeq2 差异表达与样本敏感性','Arabidopsis roots · 1 vs 10 mM potassium nitrate · DESeq2 & sample sensitivity'),
 cards([[t('研究品系','Lines'),'13',t('11 主分析 · 2 争议','11 primary · 2 disputed')],[t('生物学样本','Biological samples'),'104',t('主分析 88 个','88 primary')],[t('分析任务','Tasks'),'915',t('869 个不同模型','869 distinct fits')],[t('稳定候选基因','Stable genes'),'67',t('28 上调 · 39 下调','28 up · 39 down')]])+
 '<div class="dual">'+panel(t('显著差异表达基因','Differentially expressed genes'),legend(['up',up],['dn',down])+graph('base',311),t('全样本 BH < 0.05 · 点击色条查看品系','Full fits · BH < 0.05 · Select a bar for details'))+panel(t('同向再检出率','Same-sign retention'),graph('ret',296)+note(t('全样本显著基因在 2 对 2 组合中的同向再检出率中位数为 36.6%。','Median same-sign retention is 36.6% in the 2 vs 2 subsets.')),t('11 个主分析品系 · 各模式任务中位数','11 primary lines · Median across tasks'))+'</div>'+
 panel(t('如何理解这 67 个基因？','What makes these 67 genes stable?'),'<p>'+t('这 67 个基因在全部 671 项主分析中显著且方向一致。所有组合来自同一研究，尚无外部独立验证。','All 671 primary tasks agree on significance and direction. All subsets come from one study, without external validation.')+'</p>'+bar('<button data-page="7">'+t('查看候选基因 →','Explore candidates →')+'</button>','<button data-page="8">'+t('核对 GO 校正结果 →','Review GO adjustments →')+'</button>')))
 bars('base');trend('ret',modes.map(k=>modeNames()[k]),[['BH < 0.05',modes.map(k=>+D.primary_summary.find(x=>x.mode===k&&+x.alpha===.05).median_retention)]])
 }
 if(page===1){
 render(t('88 个主分析样本 · 盲法方差稳定化 · 悬停查看样本信息','88 primary samples · Blind VST · Hover for sample details'),'<div class="dual">'+panel(t('主成分分析','Principal components'),legend(['sea','1 mM'],['ochre','10 mM'])+graph('pc',375),t('跨样本方差最高的 500 个基因','500 highest-variance genes'))+panel(t('样本相关性','Sample correlation'),graph('corr',411),t('深色表示相关性较高 · Pearson r 0.91–1.00','Darker means higher correlation · Pearson r 0.91–1.00'))+'</div>'+figbar(3,4)+tablePanel)
 drawScatter('pc',D.pca.map(r=>[+r.PC1,+r.PC2,r.kno3_mM==='1'?'sea':'ochre',5,r.sample_id+'\nPC1 '+fmt(r.PC1)+' · PC2 '+fmt(r.PC2)]),'PC1 (81.18%)','PC2 (4.25%)',[-32,32,-18,10])
 heat();table(D.pca,[['sample_id',t('样本','Sample')],lineCol,['kno3_mM','mM'],['PC1','PC1',fmt],['PC2','PC2',fmt]],'PCA')
 }
 if(page===2){
 const rows=D.model[line].map(([gene_id,mean,lfc,padj])=>({line,gene_id,mean,lfc,padj,alpha,significant:padj==null?'NA':padj<alpha})),hit=rows.filter(x=>x.padj!=null&&x.padj<alpha)
 const v=view==='volcano',n=hit.filter(x=>x.lfc>0).length
 render(t('全样本 4 对 4 · 点击散点或基因编号查看跨品系效应','Full 4 vs 4 · Select a point or gene for effects across lines'),bar(selLine(),selAlpha(),picker('view',t('图形','Chart'),[['volcano',t('火山图','Volcano')],['ma','MA']],view))+
 panel(name(line)+'  /  '+(v?t('火山图','Volcano'):'MA'),legend(['up',up+' '+nf(n)],['dn',down+' '+nf(hit.length-n)],['muted',t('未达显著','Not significant')])+graph('scatter',420),nf(rows.length)+t(' 个受检基因，图中排除缺失校正值的基因',' genes tested. Missing adjusted P values omitted from plot.'))+tablePanel)
 scatter(rows,v);table(rows,[idCol,['mean','baseMean',fmt],['lfc','log2 FC',fmt],['padj','BH P',fmt],['significant',t('达到阈值','Significant')]],'DE-'+line,gene)
 }
 if(page===3){
 const s=D.stability.filter(condition),m=metricNames()
 render(methodNote(),bar(selAlpha(),picker('metric',t('指标','Metric'),Object.entries(m),metric),selMode())+
 panel(m[metric],'<div class="scroll"><table><tr><th>'+lineCol[1]+'</th>'+modes.map(k=>'<th>'+modeNames()[k]+'</th>').join('')+'</tr>'+D.base.map(r=>'<tr><td>'+name(r.line)+'</td>'+modes.map(k=>{
 let x=s.find(y=>y.line===r.line&&y.mode===k),v=+x[metric],f=metric==='median_abs_shift'?v*5:metric==='median_spearman'?(v-.94)*16:v
 return '<td title="'+esc(x[metric])+'" style="background:rgba(18,163,151,'+Math.min(.65,Math.max(.03,f*.65))+')">'+(metric==='median_retention'?pct(v):fmt(v))+'</td>'
 }).join('')+'</tr>').join('')+'</table></div>',t('各模式中位数。深色表示数值更大。下方明细按所选重采样方式筛选。','Median by mode. Darker shades indicate larger values. Mode selects the table below.'))+tablePanel)
 table(D.run_metrics.filter(x=>condition(x)&&x.mode===mode),runColumns,'stability-'+mode)
 }
 if(page===4){
 const series=summary()
 render(methodNote(),bar(selAlpha(),picker('feature',t('下方分组依据','Quartiles by'),[['abs_lfc',t('绝对效应量','Absolute LFC')],['expression',t('平均表达量','Mean expression')]],feature))+
 '<div class="dual">'+panel(t('各模式同向再检出率','Retention by mode'),graph('sample',293),'BH < '+alpha)+panel(t('基因特征与再检出频率','Gene features & retention'),trio()+graph('quartile',260),t('四分组由低至高 · 固定 BH < 0.05','Low to high · Fixed BH < 0.05'))+'</div>'+tablePanel)
 trend('sample',modes.map(k=>modeNames()[k]),[['BH < '+alpha,modes.map(k=>+series.find(x=>x.mode==k).median_retention)]])
 trend('quartile',['Q1','Q2','Q3','Q4'],modes.map(k=>[modeNames()[k],D.quartile_summary.filter(x=>x.mode===k&&x.feature===feature).map(x=>+x.mean_rate)]))
 table(series,[['mode',t('模式','Mode'),k=>modeNames()[k]],['tasks',t('次数','Tasks')],['median_sig',t('显著数中位数','Median hits')],['median_retention',t('再检出率','Retention'),pct],['median_jaccard','Jaccard',fmt],['median_spearman','Spearman',fmt],['reversals',t('反转次数','Reversals')]],'sample-size')
 }
 if(page===5){
 render(t('按每个阈值重新确定基准集合，横轴按类别等距排列。','Baseline sets change at every threshold. The axis is categorical.'),panel(t('同向再检出率中位数','Median same-sign retention'),trio()+graph('threshold',340),'BH P')+tablePanel)
 trend('threshold',thresholds.map(String),modes.map(k=>[modeNames()[k],thresholds.map(a=>+D.primary_summary.find(x=>x.mode==k&&+x.alpha===a).median_retention)]))
 table(D.primary_summary,[['alpha','BH P'],['mode',t('模式','Mode'),k=>modeNames()[k]],['tasks',t('次数','Tasks')],['median_sig',t('显著数中位数','Median hits')],['median_retention',t('再检出率','Retention'),pct],['median_jaccard','Jaccard',fmt],['median_abs_shift','|Δ LFC|',fmt]],'thresholds')
 }

 if(page===6){
 const rows=D.cross_line.filter(r=>r.complete==='TRUE'&&+r.significant>=crossMin)
 render(t('仅比较 17,812 个共同可评价基因。选择基因查看 11 个品系的 log2 倍数变化。','17,812 genes with valid adjusted P across all lines. Select a gene to compare effects.'),
 bar(picker('crossMin',t('至少在几个品系显著','Minimum lines with hits'),Array.from({length:12},(_,i)=>[11-i,11-i]),crossMin))+
 panel(t('共同显著基因','Shared hits'),'<p>'+nf(rows.length)+t(' 个基因满足条件。方向按 1 mM 相对 10 mM 计算。',' genes match. Direction is 1 mM relative to 10 mM.')+'</p>'+figbar(14))+tablePanel)
 table(rows,[idCol,['significant',t('显著品系数','Significant lines')],['positive',up],['negative',down],['strict_loo',t('留一稳定品系数','Stable LOO lines')],['strict_3v3','3 vs 3'],['strict_2v2','2 vs 2']],'cross-line',gene)
 }
 if(page===7){
 const items=D.consistent_67.map(x=>({...x,...D.annotations.find(y=>y.gene_id===x.gene_id)})).filter(x=>dir==='all'||x.direction===dir)
 render(t('67 个基因在 671 项主分析中均显著且方向一致。点击编号查看功能和各品系效应量。','67 genes passed all 671 primary tasks in the same direction. Select an ID for annotations and effects.'),
 cards([[t('候选基因','Candidates'),67],[up,28],[down,39],[t('有直接 GO 注释','Direct GO annotations'),61]])+bar(directions(),png(15))+tablePanel)
 table(items,[idCol,['direction',t('方向','Direction'),v=>v==='up'?up:down],['symbols',t('符号与别名','Symbols')],['max_padj',t('最大校正 P','Max BH P'),fmt],['min_lfc','Min LFC',fmt],['max_lfc','Max LFC',fmt]],'candidates',gene,t('基因、别名或 GO 编号','Gene, alias or GO ID'))
 }
 if(page===8){
 const names=t(['至少 10 个品系','11 个品系同向','逐一留出稳定','3 对 3 稳定','全部模式稳定'],['≥ 10 lines','All 11 concordant','Stable LOO','Stable 3 vs 3','All modes stable'])
 const full=D.tests.filter(x=>x.group===group)
 const rows=full.filter(x=>(aspect==='all'||x.aspect===aspect)&&(adjust!=='q_active'||x.legacy==='FALSE')).sort((a,b)=>a[adjust]-b[adjust]||a.p-b.p)
 const shown=rows.filter(x=>x.legacy==='FALSE'&&+x.k_set>0).slice(0,9)
 const qNames=t({q_group:'组内 BH',q_global:'联合 BH（探索）',q_active:'去废弃后联合 BH'}, {q_group:'Within BH',q_global:'Pooled BH (exploratory)',q_active:'Pooled, active only'})
 const describe=r=>popup('<h2>'+esc(r.go_id)+'</h2><p>'+esc(r.term)+'</p><h3>'+t('命中基因','Hits')+' · '+r.k_set+'</h3>'+r.genes.split(',').filter(Boolean).map(id=>'<button data-gene="'+id+'">'+id+'</button>').join(' ')+'<p>'+t('原始 P','Raw P')+' '+fmt(r.p)+' · '+qNames.q_group+' '+fmt(r.q_group)+' · '+qNames.q_global+' '+fmt(r.q_global)+'</p>')
 render(t('17,812 个背景基因 · 3,030 个条目 × 5 个重叠集合。分类筛选仅影响显示。','17,812 background genes · 3,030 terms × 5 overlapping sets. Aspect filters change display only.'),
 bar(picker('group',t('集合','Set'),D.summary.map((s,j)=>[s.group,s.group+' · '+names[j]+' ('+s.genes+')']),group),picker('adjust',t('校正范围','Correction'),Object.entries(qNames),adjust),picker('aspect',t('类别','Aspect'),['all','BP','MF','CC'].map(k=>[k,k==='all'?t('全部','All'):k]),aspect))+
 note(t('E 组单独校正为 0 项显著。五组联合校正为 12 项，其中 2 项已废弃。联合校正控制整个检验集合，不能替代组内结论。','E has no within-set hits. Pooled BH gives 12 hits in E, including 2 obsolete terms. This exploratory family does not establish within-set significance.'))+
 panel(qNames[adjust]+' < 0.05　·　'+rows.filter(x=>+x[adjust]<.05).length+' / '+rows.length,graph('bubbles',400,true)+figbar(16,19),t('前 9 个有命中的非废弃条目 · 横轴为富集倍数 · 面积表示命中数 · 青色为达标项，点击圆点查看基因','First 9 active terms with hits · x = fold enrichment · area = hits · teal = significant; select a dot for genes'))+tablePanel)
 chart('bubbles',({w,txt,box,area,dot})=>{
 const start=Math.min(w*.5,410),max=Math.max(...shown.map(x=>+x.fold),1)*1.1
 for(let i=0;i<=4;i++){
 const x=start+i*(w-start-72)/4
 box(x,20,1,345,'line');txt(x,382,(max*i/4).toFixed(1)+'×','sub','center')
 }
 shown.forEach((r,i)=>{
 const y=30+39*i,x=start+(w-start-72)*r.fold/max,hint=r.go_id+'\n'+r.term+'\n'+r.k_set+' / '+r.n_set+' · '+fmt(r.fold)+'×\n'+qNames[adjust]+' '+fmt(r[adjust])
 txt(0,y-7,r.go_id,'ink');const n=Math.floor((start-22)/6.4);txt(0,y+8,r.term.slice(0,n)+(r.term.length>n?'…':''),'sub','left',11)
 area(0,y-15,start-8,32,hint,()=>describe(r))
 dot(x,y,Math.sqrt(+r.k_set/Math.max(...shown.map(v=>+v.k_set)))*16,+r[adjust]<.05?'sea':'muted',hint,()=>describe(r))
 txt(w-1,y,r.k_set,'ink','right')
 })
 })
 table(rows,[['go_id','GO ID'],['term',t('功能条目','Term')],['aspect',t('类别','Aspect')],['k_set',t('命中','Hits')],['fold',t('倍数','Fold'),fmt],['p','P',fmt],['q_group',qNames.q_group,fmt],['q_global',qNames.q_global,fmt],['q_active',qNames.q_active,fmt]],'GO-'+group+'-'+adjust,describe)
 }
 if(page===9){
 const rows=D.label_pairs.filter(x=>x.line===labelLine),f=rows[0]
 render(t('10 mM 第 3 个重复的品系标识存在冲突。按浓度与重复编号配对，单列于主分析之外。','Line IDs disagree for 10 mM replicate 3. Pairs are matched by dose and replicate, outside the primary analysis.'),
 bar(picker('labelLine',t('争议品系','Disputed line'),['SALK_035980','SALK_085964C'].map(k=>[k,k]),labelLine))+
 cards([[t('仅 GEO 显著','GEO only'),f.geo_only],[t('仅文件显著','File only'),f.file_only],[t('共同显著','Both'),nf(f.both)],[t('名单差异','Symmetric difference'),f.symmetric_diff]])+
 note(t('上方为全样本结果。两种标识的真实归属尚未确定，不能根据显著数选择标签。','Full data above. Neither mapping is verified. Hit counts cannot resolve these labels.'))+figbar(17)+tablePanel)
 table(rows,[['mode',t('模式','Mode'),k=>modeNames()[k]],['geo','GEO'],['file',t('文件','File')],['geo_sig',t('GEO 显著','GEO hits')],['file_sig',t('文件显著','File hits')],['symmetric_diff',t('名单差异','Difference')],['jaccard','Jaccard',fmt],['same_inputs',t('相同输入','Same input')]],labelLine)
 }
 if(page===10){
 render(t('数据来源、统计口径与运行性能','Provenance, methods and runtime'),
 panel(t('实验设计','Study design'),'<p>'+t('拟南芥根组织。每个品系每种浓度有 4 个生物学重复，每个样本两次技术测序按基因相加。每个完整分组保留至少 4 个样本计数达到 10 的基因。争议品系取两种映射的共同过滤基因。','Arabidopsis roots, four biological replicates per line and dose. Counts are summed over two technical runs. At least four samples must have counts ≥10. Disputed lines share the intersection of filtered genes.')+'</p>'+figbar(1,2))+
 panel(t('统计方法','Statistical methods'),'<p>'+t('R 4.6.2 · DESeq2 1.54.2。每轮重新拟合，使用 Wald 检验和 BH 校正，关闭独立过滤。再检出率分母为基准显著基因数，分子要求仍显著且方向相同。缺失值不记作检出。Jaccard 为显著名单交集大小除以并集大小。','R 4.6.2 · DESeq2 1.54.2. Models refitted per subset. Wald tests and BH correction with independent filtering off. Retention counts same-sign significant hits divided by all baseline hits. Missing values do not count as hits. Jaccard is intersection over union.')+methodNote()+'</p><p>'+t('GO 使用 org.At.tair.db 3.22.0 的关系与 GO.db 3.24.0 的名称。检验背景中命中 10 至 500 个基因的条目，单侧超几何检验。联合校正仅供探索。','GO uses associations from org.At.tair.db 3.22.0 and labels from GO.db 3.24.0. One-sided hypergeometric tests include terms with 10–500 background genes. Pooled BH is exploratory.')+'</p>')+
 panel(t('双进程性能抽测','Two-worker benchmark'),'<p>'+t('9 项任务、8 个不同模型。单进程耗时 48.51 秒，双进程 29.37 秒，采样工作集峰值从 938.8 增至 2,230.2 MiB。不能据此外推全量性能。','9 tasks, 8 unique fits. Runtime changed from 48.51 to 29.37 s. Sampled peak working set rose from 938.8 to 2,230.2 MiB. This is a small benchmark.')+'</p>'+figbar(18))+
 panel(t('数据来源','Sources'),bar('<a class="btn" href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE107988" target="_blank" rel="noopener">NCBI GEO · GSE107988 ↗</a>','<a class="btn" href="https://geneontology.org/docs/go-enrichment-analysis/" target="_blank" rel="noopener">Gene Ontology ↗</a>')))
 }
 if(page===11){
 const names=t('实验流程|基因筛选|主成分分析|样本相关性|Col-0 火山图|Col-0 MA 图|差异表达比较|稳定性热图|再检出率分布|样本量与稳定性|阈值敏感性|效应量与稳定性|平均表达量|跨品系交集|候选基因聚类|GO 富集双口径|标签敏感性|计算性能|五组 GO 比较','Workflow|Gene filtering|PCA|Correlation|Col-0 volcano|Col-0 MA|Differential expression|Jaccard heatmap|Retention distribution|Sample size|Thresholds|Effect size|Expression levels|Intersections|Gene clusters|GO adjustments|Label sensitivity|Runtime|Five-set GO').split('|')
 render(t('点击图名下载 300 DPI 中文原图。图 16 为更新版，图 19 展示跨组比较。','Select a title to download a 300 dpi Chinese figure. Fig. 16 includes both corrections and Fig. 19 compares sets.'),'<div class="gallery">'+art.map((src,i)=>'<section><img loading="lazy" alt="'+names[i]+'" data-art="'+i+'" style="cursor:zoom-in" src="'+imageURL(i)+'"><a href="'+imageURL(i)+'" download="GSE107988-'+(i+1)+'.png">'+String(i+1).padStart(2,'0')+'　'+names[i]+' ↓</a></section>').join('')+'</div>')
 }
}
function go(i){if(i!==page)queryByPage.delete(i);page=i;paint();scrollTo(0,0);document.querySelector('nav .on')?.scrollIntoView({block:'nearest',inline:'nearest'})}
document.addEventListener('click',e=>{
 const b=e.target.closest('[data-page]');if(b)go(+b.dataset.page)
 if(e.target.dataset.art!=null){let i=+e.target.dataset.art;popup(png(i+1)+'<img class="bigpic" src="'+imageURL(i)+'">')}
 if(e.target.dataset.gene){$('detail').close();gene({gene_id:e.target.dataset.gene})}
})
$('lang').onclick=()=>{english=!english;document.documentElement.lang=english?'en':'zh-CN';paint()}
$('theme').onclick=()=>{document.body.classList.toggle('dark');paint()}
$('main').onchange=e=>{
 if(e.target.tagName!=='SELECT')return
 const f={line:v=>line=v,alpha:v=>alpha=+v,view:v=>view=v,metric:v=>metric=v,mode:v=>mode=v,group:v=>group=v,adjust:v=>adjust=v,feature:v=>feature=v,dir:v=>dir=v,crossMin:v=>crossMin=+v,labelLine:v=>labelLine=v,aspect:v=>aspect=v}
 f[e.target.id](e.target.value);resetPageState();paint()
}
window.onresize=()=>{clearTimeout(timer);timer=setTimeout(()=>charts.forEach(fn=>fn()),130)}
async function boot(){
 const buffer=decode64($('dataset').textContent)
 D=await new Response(new Blob([buffer]).stream().pipeThrough(new DecompressionStream('gzip'))).json()
 $('dataset').remove();$('art').remove();paint();document.body.dataset.ready='1'
}
boot().catch(e=>{$('main').textContent='无法读取本地数据，请用新版 Chrome 或 Edge 打开。 / Use recent Chrome or Edge. '+e.message;console.error(e)})
