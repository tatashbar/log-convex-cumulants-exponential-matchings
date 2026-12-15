

const C=x=>new Map(x?[[0,BigInt(x)]]:[]),V=x=>new Map([[x,1n]]);
const add=(a,b)=>{let r=new Map(a);for(const [k,v] of b){let q=(r.get(k)||0n)+v;if(q)r.set(k,q);else r.delete(k)}return r};
const mul=(a,b)=>{let r=new Map;for(const [k,v] of a)for(const [l,w] of b){let s=k+l,q=(r.get(s)||0n)+v*w;if(q)r.set(s,q);else r.delete(s)}return r};
const times=(...a)=>a.reduce(mul,C(1)),pw=(a,n)=>times(...Array(n).fill(a)),M=V(1),N=V(100),T=V(10000),F={};
for(let i=0;i<8;i++){F['M'+i]=add(M,C(-i));F['N'+i]=add(N,C(-i))}
for(let i=1;i<=8;i++)for(let j=0;j<i;j++)F['D'+i+j]=add(mul(F['M'+j],F['N'+(8-i)]),mul(C(j-i),T));
const rat=(p=C(0),d={})=>({p,d}),common=(a,b)=>Object.fromEntries([...new Set([...Object.keys(a),...Object.keys(b)])].map(k=>[k,Math.max(a[k]||0,b[k]||0)]));
const lift=(a,d)=>times(a.p,...Object.entries(d).map(([k,v])=>pw(F[k],v-(a.d[k]||0))));
const sum=(a,b)=>{if(!a.p.size)return b;if(!b.p.size)return a;let d=common(a.d,b.d);return rat(add(lift(a,d),lift(b,d)),d)};
const scale=(a,p,...fs)=>{let d={...a.d};for(let f of fs)d[f]=(d[f]||0)+1;return rat(mul(a.p,p),d)};
let L=[[rat(C(1))]];
for(let i=1;i<=8;i++){L[i]=[];for(let j=0;j<=i;j++){
let a=j<i?scale(L[i-1][j],C(1),'M'+j):rat();
let b=j?scale(L[i][j-1],mul(C(i-j+1),T),'N'+(8-i)):rat();
let c=j?L[i-1][j-1]:rat();
let v=sum(sum(a,b),c);L[i][j]=j<i?scale(v,mul(F['M'+j],F['N'+(8-i)]),'D'+i+j):v;
}}

function divide(P,key,shift){let H=new Map(P),out=new Map;const degree=k=>key===1?k%100:Math.floor(k/100)%100;
 while(H.size){let max=Math.max(...[...H.keys()].map(degree));if(!max)throw Error('remainder');
 for(let [k,v] of H)if(degree(k)===max){H.delete(k);out.set(k-key,v);let h=k-key,a=(H.get(h)||0n)+v*BigInt(shift);if(a)H.set(h,a);else H.delete(h);}}
 return out;
}
let P=L[8][8].p;
for(let j=0;j<8;j++){for(let a=0;a<(L[8][8].d['M'+j]||0)+1;a++)P=divide(P,1,j);for(let a=0;a<(L[8][8].d['N'+j]||0)+1;a++)P=divide(P,100,j);}
const rows8=[...P].map(([k,v])=>{let i=k%100,j=Math.floor(k/100)%100,z=Math.floor(k/10000);return [28-i-z,28-j-z,z,String(v*8n**BigInt(28-z))]});

if(rows8.length!==7183)throw Error('numerator size');module.exports=rows8;

