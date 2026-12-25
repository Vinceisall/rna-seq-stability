const {read,near,bh,assert,fs}=require('../phase07/util.cjs')
const {DatabaseSync}=require('node:sqlite')
const d=new DatabaseSync('phase06GO/data/org.At.tair.db/inst/extdata/org.At.tair.sqlite',{readOnly:true})
const primary=new Set(read("phase05/baseline.tsv").filter(r=>r.scenario=='primary').map(r=>r.line))
const full=new Map(),strict=new Map()
for(const r of read("phase06/results/cross_effects.tsv")){
 if(!full.has(r.gene_id))full.set(r.gene_id,[])
 if(r.padj!='NA')full.get(r.gene_id).push(+r.padj<.05?Math.sign(+r.log2FoldChange):0)
}
for(const r of read("phase06/results/gene_rates.tsv")){
 if(!primary.has(r.line)||r.same_sig!=r.runs)continue
 if(!strict.has(r.gene_id))strict.set(r.gene_id,{})
 const a=strict.get(r.gene_id);a[r.mode]=(a[r.mode]||0)+1
}
const groups=Object.fromEntries([...'ABCDE'].map(g=>[g,new Set()]))
const bg=new Set()
for(const [id,a] of full){
 if(a.length!=11)continue
 bg.add(id)
 if(a.filter(Boolean).length>=10)groups.A.add(id)
 if(Math.abs(a.reduce((x,y)=>x+y,0))!==11)continue
 groups.B.add(id)
 const b=strict.get(id)||{}
 if(b.loo===11)groups.C.add(id)
 if(b['3v3']===11)groups.D.add(id)
 if(b.loo===11&&b['3v3']===11&&b['2v2']===11)groups.E.add(id)
}
const m=read('phase085/membership.tsv')
assert.deepEqual(bg,new Set(m.map(x=>x.gene_id)))
for(const g of Object.keys(groups))assert.deepEqual(groups[g],new Set(m.filter(x=>x[g]=='TRUE').map(x=>x.gene_id)))
const sets=new Map()
for(const a of ['bp','mf','cc'])for(const {gene_id:id,go_id:k} of d.prepare('SELECT DISTINCT gene_id,go_id FROM go_'+a+'_all JOIN genes USING(_id) WHERE evidence<>?').iterate('ND')){
 if(!bg.has(id))continue
 if(!sets.has(k))sets.set(k,new Set())
 sets.get(k).add(id)
}
// Normalize hypergeometric probability masses around their mode.
function tail(N,n,K,k){
 const hi=Math.min(n,K),mode=Math.floor((K+1)*(n+1)/(N+2))
 let w=1,total=1,sum=+(mode>=k)
 for(let j=mode;j<hi;j++){w*=(K-j)*(n-j)/((j+1)*(N-K-n+j+1));total+=w;if(j+1>=k)sum+=w}
 w=1
 for(let j=mode;j>0;j--){w*=j*(N-K-n+j)/((K-j+1)*(n-j+1));total+=w;if(j-1>=k)sum+=w}
 return sum/total
}
let maxRel=0
const rows=read('phase085/tests.tsv')
const eligible=new Set([...sets].filter(([k,v])=>v.size>=10&&v.size<=500).map(([k])=>k))
assert.equal(rows.length,15150)
function check(x,y){maxRel=Math.max(maxRel,Math.abs(x/y-1));assert(maxRel<1e-10);assert.equal(x<.05,+y<.05)}
for(const r of rows){
 const a=sets.get(r.go_id),b=groups[r.group],z=a.intersection(b)
 assert.deepEqual([bg.size,b.size,a.size,z.size],[+r.N_bg,+r.n_set,+r.K_bg,+r.k_set])
 assert.equal([...z].sort().join(','),r.genes)
 r.t=tail(bg.size,b.size,a.size,z.size);check(r.t,r.p)
}
function adjust(sub,k){let q=bh(sub.map(r=>r.t));sub.forEach((r,i)=>check(q[i],r[k]))}
for(const g in groups){
 const sub=rows.filter(r=>r.group===g)
 assert.deepEqual(new Set(sub.map(r=>r.go_id)),eligible)
 adjust(sub,'q_group')
}
adjust(rows,'q_global');adjust(rows.filter(r=>r.legacy==='FALSE'),'q_active')
const old=new Map(read('phase06GO/all_tests.tsv').filter(r=>r.reference==='all_tested'&&r.group==='all').map(r=>[r.go_id,r]))
for(const r of rows.filter(r=>r.group==='E'))check(+r.q_group,old.get(r.go_id).q)
console.log('PASS',rows.length,'tests. Maximum relative error',maxRel)
