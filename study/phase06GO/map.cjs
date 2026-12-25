const fs=require('node:fs'), {DatabaseSync}=require('node:sqlite'),assert=require('node:assert/strict')
process.chdir(__dirname)
const read=f=>fs.readFileSync(f,'utf8').trimEnd().split(/\r?\n/).slice(1).map(x=>x.split('\t'))
const db=new DatabaseSync('data/org.At.tair.db/inst/extdata/org.At.tair.sqlite',{readOnly:true})
const path='data/GO.db/inst/extdata/GO.sqlite'
const go=new DatabaseSync(path,{readOnly:true})
const metadata=d=>Object.fromEntries(d.prepare('select * from metadata').all().map(r=>[r.name,r.value]))
const meta={tair:metadata(db),terms:metadata(go)}
console.log(meta.tair.GOSOURCEDATE,meta.terms.GOSOURCEDATE)
fs.writeFileSync('sources.json',JSON.stringify(meta,null,2))
const bg=new Set(read('../phase06/results/cross_line.tsv').filter(r=>r[5]=='TRUE').map(r=>r[0]))
const sel=new Map(read('../phase06/results/consistent_67.tsv').map(r=>[r[0],r[1]]))
assert.equal(bg.size,17812);assert.equal(sel.size,67)
const terms=new Map(go.prepare('select go_id,term,ontology from go_term').all().map(r=>[r.go_id,r]))
const obsolete=new Map(go.prepare('select go_id,term,ontology from go_obsolete').all().map(x=>[x.go_id,x.term]))
const label=id=>terms.get(id)?.term??obsolete.get(id)??'unresolved'
const annotations=new Map([...sel].map(([g,d])=>[g,{direction:d,symbol:new Set(),name:new Set(),BP:new Set(),MF:new Set(),CC:new Set()}]))
for(let {gene_id:g,symbol,gene_name} of db.prepare('select gene_id,symbol,gene_name from genes join gene_info using(_id)').iterate()){
 if(sel.has(g)){if(symbol)annotations.get(g).symbol.add(symbol);if(gene_name)annotations.get(g).name.add(gene_name)}
}
const missing=new Set(),members=['aspect\tgo_id\tterm\tgenes'],direct=['gene_id\tdirection\taspect\tgo_id\tterm\tevidence']
for(let aspect of ['BP','MF','CC']){
 const groups=new Map()
 for(let {gene_id:g,go_id:id} of db.prepare('select gene_id,go_id from genes join go_'+aspect+'_all using(_id) where evidence != ?').iterate('ND')){
  if(!bg.has(g))continue
  if(!terms.has(id)||terms.get(id).ontology!==aspect){missing.add(id)}
  if(!groups.has(id))groups.set(id,new Set())
  groups.get(id).add(g)
 }
 for(let [id,genes] of groups)members.push([aspect,id,label(id),[...genes].sort().join(',')].join('\t'))
 for(let {gene_id:g,go_id:id,evidence:e} of db.prepare('select distinct gene_id,go_id,evidence from genes join go_'+aspect+' using(_id) where evidence != ?').iterate('ND')){
  if(!sel.has(g))continue
  let term=label(id)
  direct.push([g,sel.get(g),aspect,id,term,e].join('\t'))
  annotations.get(g)[aspect].add(term+' ('+id+')')
 }
}
let table=['gene_id\tdirection\tsymbols\tgene_names\tBP\tMF\tCC']
for(let [g,r] of annotations)table.push([g,r.direction,...['symbol','name','BP','MF','CC'].map(k=>[...r[k]].sort().join(' | ')||'NA')].join('\t'))
for(let [f,lines] of Object.entries({members,direct,annotations:table}))fs.writeFileSync(f+'.tsv',lines.join('\n')+'\n')
console.log('legacy IDs',missing.size,'terms',members.length-1,'direct',direct.length-1)
fs.writeFileSync('term_status.tsv',['go_id\tterm',...[...missing].map(id=>id+'\t'+label(id))].join('\n')+'\n')
