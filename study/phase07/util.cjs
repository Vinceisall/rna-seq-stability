const fs=require('fs'), assert=require('assert/strict')
function read(file) {
 const [head,...rows]=fs.readFileSync(file,'utf8').trimEnd().split(/\r?\n/)
 const names=head.split('\t')
 return rows.map(line=>{let items=line.split('\t');return Object.fromEntries(names.map((k,i)=>[k,items[i]]))})
}
function near(x,y,tol=1e-10){
 if(Number.isNaN(x) && y==='NA')return
 assert(Math.abs(x-Number(y))<=tol, x+' != '+y)
}
function bh(ps){
 const order=Array.from(ps.keys()).filter(i=>Number.isFinite(ps[i])).sort((a,b)=>ps[a]-ps[b])
 const q=new Float64Array(ps.length).fill(NaN)
 let v=1
 for(let j=order.length-1;j>=0;j--){const i=order[j];q[i]=v=Math.min(v,ps[i]*order.length/(j+1))}
 return q
}
module.exports={read,near,bh,assert,fs}
