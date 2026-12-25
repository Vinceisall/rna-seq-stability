const {fs,assert,read}=require('../phase07/util.cjs')
const {gunzipSync}=require('node:zlib')
function extract(dir){
 const html=fs.readFileSync(dir+'/RNA-Seq-Stability-Explorer.html','utf8')
 const tag=id=>html.match(new RegExp('<script id="'+id+'"[^>]*>([^<]+)</script>'))[1]
 return {payload:Buffer.from(tag('dataset'),'base64'),art:JSON.parse(tag('art'))}
}
const cur=extract('phase10')

const d=JSON.parse(gunzipSync(cur.payload))
assert.equal(cur.art.length,19)
cur.art.forEach((s,i)=>{
 const n=i+1,dir=[16,19].includes(n)?'phase085':'phase08'
 assert(Buffer.from(s,'base64').equals(fs.readFileSync(dir+'/png/'+String(n).padStart(2,'0')+'.png')))
})
for(const k of ['run_metrics','primary_summary','quartile_summary','stability','cross_line','consistent_67','label_pairs'])assert.deepEqual(d[k],read('phase06/results/'+k+'.tsv'))
for(const k of ['summary','membership','tests'])assert.deepEqual(d[k],read('phase085/'+k+'.tsv'))
for(const k of ['correlation','pca'])assert.deepEqual(d[k],read('phase08/data/'+k+'.tsv'))
assert.deepEqual(d.annotations,read('phase06GO/annotations.tsv'))
assert.deepEqual(d.base,read('phase05/baseline.tsv').filter(x=>x.scenario==='primary'))
let count=0,n=0
for(const b of d.base){
 const rows=d.model[b.line],ref=read('phase10/inputs/'+b.line+'.tsv')
 assert.equal(rows.length,ref.length)
 for(const [i,v] of rows.entries()){
  const r=ref[i];assert.deepEqual(v,[r.gene_id,+r.baseMean,+r.log2FoldChange,r.padj==='NA'?null:+r.padj]);count++
 }
 for(const r of d.run_metrics.filter(x=>x.task===b.task)){
  assert.equal(rows.filter(x=>x[3]!=null&&x[3]<+r.alpha).length,+r.n_sig);n++
 }
}
assert.equal(n,44)
for(const s of d.summary){
 const z=d.tests.filter(r=>r.group===s.group)
 assert.equal(z.length,3030)
 for(const [k,col] of [['q_group','within_BH'],['q_global','global_BH'],['q_active','active_BH']])assert.equal(z.filter(r=>+r[k]<.05).length,+s[col])
}
console.log('PASS: 19 PNG byte matches, 14 tables,',count,'expression rows,',n,'threshold counts and 15 GO counts')

