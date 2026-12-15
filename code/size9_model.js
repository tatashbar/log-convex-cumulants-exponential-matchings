const bulk=(()=>{

const C=x=>new Map(x?[[0,BigInt(x)]]:[]),V=x=>new Map([[x,1n]]);
const add=(a,b)=>{let r=new Map(a);for(const [k,v] of b){let q=(r.get(k)||0n)+v;if(q)r.set(k,q);else r.delete(k)}return r};
const mul=(a,b)=>{let r=new Map;for(const [k,v] of a)for(const [l,w] of b){let s=k+l,q=(r.get(s)||0n)+v*w;if(q)r.set(s,q);else r.delete(s)}return r};
const times=(...a)=>a.reduce(mul,C(1)),pw=(a,n)=>times(...Array(n).fill(a)),M=V(1),N=V(1000),T=V(1000000),F={};
for(let i=0;i<9;i++){F['M'+i]=add(M,C(-i));F['N'+i]=add(N,C(-i))}
for(let i=1;i<=9;i++)for(let j=0;j<i;j++)F['D'+i+j]=add(mul(F['M'+j],F['N'+(9-i)]),mul(C(j-i),T));
const rat=(p=C(0),d={})=>({p,d}),common=(a,b)=>Object.fromEntries([...new Set([...Object.keys(a),...Object.keys(b)])].map(k=>[k,Math.max(a[k]||0,b[k]||0)]));
const lift=(a,d)=>times(a.p,...Object.entries(d).map(([k,v])=>pw(F[k],v-(a.d[k]||0))));
const sum=(a,b)=>{if(!a.p.size)return b;if(!b.p.size)return a;let d=common(a.d,b.d);return rat(add(lift(a,d),lift(b,d)),d)};
const scale=(a,p,...fs)=>{let d={...a.d};for(let f of fs)d[f]=(d[f]||0)+1;return rat(mul(a.p,p),d)};
let L=[[rat(C(1))]];
for(let i=1;i<=9;i++){L[i]=[];for(let j=0;j<=i;j++){
let a=j<i?scale(L[i-1][j],C(1),'M'+j):rat();
let b=j?scale(L[i][j-1],mul(C(i-j+1),T),'N'+(9-i)):rat();
let c=j?L[i-1][j-1]:rat();
let v=sum(sum(a,b),c);L[i][j]=j<i?scale(v,mul(F['M'+j],F['N'+(9-i)]),'D'+i+j):v;
}}

function divide(P,key,shift){let buckets=[],out=new Map;const degree=k=>key===1?k%1000:Math.floor(k/1000)%1000;
 for(let [k,v] of P){let d=degree(k);if(!buckets[d])buckets[d]=new Map;buckets[d].set(k,v);}
 for(let d=buckets.length-1;d>=1;d--){if(!buckets[d])continue;if(!buckets[d-1])buckets[d-1]=new Map;
  for(let [k,v]of buckets[d]){out.set(k-key,v);let h=k-key,a=(buckets[d-1].get(h)||0n)+v*BigInt(shift);if(a)buckets[d-1].set(h,a);else buckets[d-1].delete(h);}
 }
 if(buckets[0]?.size)throw Error('remainder');return out;
}
let P=L[9][9].p;
for(let j=0;j<9;j++){for(let a=0;a<(L[9][9].d['M'+j]||0)+1;a++)P=divide(P,1,j);for(let a=0;a<(L[9][9].d['N'+j]||0)+1;a++)P=divide(P,1000,j);}
const rows9=[...P].map(([k,v])=>{let i=k%1000,j=Math.floor(k/1000)%1000,z=Math.floor(k/1000000);return [36-i-z,36-j-z,z,String(v*9n**BigInt(36-z))]});

if(rows9.length!==15283)throw Error('unexpected bulk terms');return rows9;})();
const edge=(()=>{

const C=x=>new Map(x?[[0,BigInt(x)]]:[]),V=x=>new Map([[x,1n]]);
const add=(a,b)=>{let r=new Map(a);for(const [k,v] of b){let q=(r.get(k)||0n)+v;if(q)r.set(k,q);else r.delete(k)}return r};
const mul=(a,b)=>{let r=new Map;for(const [k,v] of a)for(const [l,w] of b){let s=k+l,q=(r.get(s)||0n)+v*w;if(q)r.set(s,q);else r.delete(s)}return r};
const times=(...a)=>a.reduce(mul,C(1)),pw=(a,n)=>times(...Array(n).fill(a)),M=C(9),N=V(1000),T=V(1000000),F={};
for(let i=0;i<9;i++){F['M'+i]=add(M,C(-i));F['N'+i]=add(N,C(-i))}
for(let i=1;i<=9;i++)for(let j=0;j<i;j++)F['D'+i+j]=add(mul(F['M'+j],F['N'+(9-i)]),mul(C(j-i),T));
const rat=(p=C(0),d={})=>({p,d}),common=(a,b)=>Object.fromEntries([...new Set([...Object.keys(a),...Object.keys(b)])].map(k=>[k,Math.max(a[k]||0,b[k]||0)]));
const lift=(a,d)=>times(a.p,...Object.entries(d).map(([k,v])=>pw(F[k],v-(a.d[k]||0))));
const sum=(a,b)=>{if(!a.p.size)return b;if(!b.p.size)return a;let d=common(a.d,b.d);return rat(add(lift(a,d),lift(b,d)),d)};
const scale=(a,p,...fs)=>{let d={...a.d};for(let f of fs)d[f]=(d[f]||0)+1;return rat(mul(a.p,p),d)};
let L=[[rat(C(1))]];
for(let i=1;i<=9;i++){L[i]=[];for(let j=0;j<=i;j++){
let a=j<i?scale(L[i-1][j],C(1),'M'+j):rat();
let b=j?scale(L[i][j-1],mul(C(i-j+1),T),'N'+(9-i)):rat();
let c=j?L[i-1][j-1]:rat();
let v=sum(sum(a,b),c);L[i][j]=j<i?scale(v,mul(F['M'+j],F['N'+(9-i)]),'D'+i+j):v;
}}

function divide(P,key,shift){let buckets=[],out=new Map;const degree=k=>key===1?k%1000:Math.floor(k/1000)%1000;
 for(let [k,v] of P){let d=degree(k);if(!buckets[d])buckets[d]=new Map;buckets[d].set(k,v);}
 for(let d=buckets.length-1;d>=1;d--){if(!buckets[d])continue;if(!buckets[d-1])buckets[d-1]=new Map;
  for(let [k,v]of buckets[d]){out.set(k-key,v);let h=k-key,a=(buckets[d-1].get(h)||0n)+v*BigInt(shift);if(a)buckets[d-1].set(h,a);else buckets[d-1].delete(h);}
 }
 if(buckets[0]?.size)throw Error('remainder');return out;
}
let P=L[9][9].p;
for(let j=0;j<9;j++){for(let a=0;a<(L[9][9].d['M'+j]||0)+1;a++){let d=BigInt(9-j);P=new Map([...P].map(([k,v])=>{if(v%d)throw Error('constant remainder');return[k,v/d]}));}for(let a=0;a<(L[9][9].d['N'+j]||0)+1;a++)P=divide(P,1000,j);}
const rows9edge=[...P].map(([k,v])=>{let i=k%1000,j=Math.floor(k/1000)%1000,z=Math.floor(k/1000000);return [36-j-z,0,z,String(v)]});

if(rows9edge.length!==667)throw Error('unexpected edge terms');return rows9edge;})();
const A=new Map(),B=new Map();for(const [x,y,z,v] of bulk){const q=x+1000*z;A.set(q,(A.get(q)??0n)+BigInt(v)*9n**BigInt(28-y));}for(const [x,y,z,v] of edge){B.set(x+1000*z,BigInt(v)*9n**28n);}for(const q of new Set([...A.keys(),...B.keys()]))if((A.get(q)??0n)!==(B.get(q)??0n))throw Error('edge mismatch');
if(require.main===module)console.log({model:'exact',bulk:bulk.length,edge:edge.length});module.exports={bulk,edge};
