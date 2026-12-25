const fs=require('fs'),{gzipSync}=require('zlib'),assert=require('assert/strict')
const read=f=>fs.readFileSync(f,'utf8')
function table(f){
 const [header,...rows]=read(f+'.tsv').trimEnd().split(/\r?\n/),cols=header.split('\t')
 return rows.map(s=>{const cells=s.split('\t');return Object.fromEntries(cols.map((k,i)=>[k,cells[i]??'']))})
}
const d={}
for(let k of ['stability','primary_summary','cross_line','consistent_67','label_pairs','quartile_summary','run_metrics'])d[k]=table('phase06/results/'+k)
for(let k of ['membership','tests','summary'])d[k]=table('phase085/'+k)
for(let k of ['pca','correlation'])d[k]=table('phase08/data/'+k)
d.annotations=table('phase06GO/annotations')
d.base=table('phase05/baseline').filter(r=>r.scenario==='primary')
d.model={}
for(const b of d.base){
 let v=table('phase10/inputs/'+b.line)
 assert.equal(v.length,+b.n_genes)
 assert.equal(v.filter(x=>x.padj!=='NA'&&+x.padj<.05).length,+b.significant)
 d.model[b.line]=v.map(x=>[x.gene_id,+x.baseMean,+x.log2FoldChange,x.padj==='NA'?null:+x.padj])
}
assert.equal(d.tests.length,15150);assert.equal(d.membership.length,17812);assert.equal(d.run_metrics.length,3660)
let figs=[]
for(let i=1;i<=19;i++){
 const folder=i===16||i===19?'phase085':'phase08'
 figs.push(fs.readFileSync(folder+'/png/'+String(i).padStart(2,'0')+'.png').toString('base64'))
}
const data=gzipSync(JSON.stringify(d),{level:7}).toString('base64')
let html=read('phase10/page.html').replace('/*STYLE*/',()=>read('phase10/style.css')).replace('/*APP*/',()=>read('phase10/app.js')).replace('PAYLOAD',()=>data).replace('FIGURES',()=>JSON.stringify(figs))
assert(!html.includes('</script><script src='))
fs.writeFileSync('phase10/RNA-Seq-Stability-Explorer.html',html)
console.log('bytes',Buffer.byteLength(html),'baseline genes',Object.values(d.model).reduce((n,a)=>n+a.length,0))
