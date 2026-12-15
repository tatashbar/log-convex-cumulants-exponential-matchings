// square_signs.js
// Low-order signs on large square assignments (orders p = 2, 3, 4, 5).
// Exact reduction of the scaled limit equation to rational functions times
// iterated integrals in the letters 0, 1; values at 1 by the split at 1/2,
// with nested sums truncated after 192 terms and an explicit tail; directed
// rounding at scale 10^80. Prints the boxes for beta_1..beta_6 (scale 10^80)
// and the determinant intervals for Delta_2..Delta_5 (scale 10^160).
// Run: node square_signs.js > square_signs.out   (Node.js 18 or later)
function evaluate(){
const z=[0n,1n], one=[1n,1n];
function rat(a,b=1n){a=BigInt(a);b=BigInt(b);if(!a)return z;if(b<0){a=-a;b=-b;}let p=a<0n?-a:a,q=b;while(q)[p,q]=[q,p%q];return [a/p,b/p];}
const add=(a,b)=>rat(a[0]*b[1]+b[0]*a[1],a[1]*b[1]), times=(a,b)=>rat(a[0]*b[0],a[1]*b[1]),neg=a=>[-a[0],a[1]];
const mono=(w,a=1)=>({[w]:rat(a)}),unit=mono('');
function plus(...v){let o={};for(let p of v)for(let [k,a] of Object.entries(p))o[k]=add(o[k]??z,a);return Object.fromEntries(Object.entries(o).filter(([,q])=>q[0]));}
function sc(o,a){a=Array.isArray(a)?a:rat(a);return Object.fromEntries(Object.entries(o).map(([k,q])=>[k,times(a,q)]));}
function sh(a,b){if(!a)return [b];if(!b)return [a];return sh(a.slice(1),b).map(w=>a[0]+w).concat(sh(a,b.slice(1)).map(w=>b[0]+w));}
function mul(a,b){return plus(...Object.entries(a).flatMap(([w,x])=>Object.entries(b).flatMap(([v,y])=>sh(w,v).map(t=>({[t]:times(x,y)})))));}

const memo=new Map();
function reg(w){
 if(memo.has(w))return memo.get(w);if(!w)return unit;
 if(!w.includes('0')||!w.includes('1'))return {};
 let k=w.endsWith('0')?0:w.startsWith('1')?1:-1;
 if(k===-1)return mono(w);
 let v=k===0?w.slice(0,-1):w.slice(1),L=sh(v,String(k)),a=L.filter(x=>x===w).length;
 let out=plus(...L.filter(x=>x!==w).map(x=>sc(reg(x),rat(-1,a))));memo.set(w,out);return out;
}
const sm=new Map();
function series(w,side){
 if(!w)return {'0,0':unit};
 let ky=w+'/'+side;if(sm.has(ky))return sm.get(ky);
 let s={'0,0':side===0?{}:reg(w)},singular=w[0]===String(side),sgn=side===0?1:-1;
 function put(i,j,A){let key=i+','+j;s[key]=plus(s[key]??{},A);}
 for(let [ij,A] of Object.entries(series(w.slice(1),side))){let [i,j]=ij.split(',').map(Number);
 for(let p=singular?i:i+1;p<=12;p++){
 if(p===0)put(0,j+1,sc(A,rat(sgn,j+1)));
 else{let c=rat(sgn,p);for(let q=j;q>=0;q--){put(p,q,sc(A,c));c=times(c,rat(-q,p));}}
 if(singular)break;
 }}
 sm.set(ky,s);return s;
}

const e=(i=0,j=0,w='',a=one)=>({[i+','+j+':'+w]:a});
function key(t){let [p,w]=t.split(':');return [...p.split(',').map(Number),w];}
const nm=new Map();
function can(i,j){let k=i+','+j;if(nm.has(k))return nm.get(k);let s;
if(j===0||i===0&&j<0)s=e(i,j);
else if(j>0)s=plus(can(i,j-1),sc(can(i+1,j-1),-1));
else if(i>0)s=plus(can(i-1,j),sc(can(i-1,j+1),-1));
else s=plus(can(i+1,j),can(i,j+1));
nm.set(k,s);return s;}
function term(i,j,w,a=one){return Object.fromEntries(Object.entries(can(i,j)).map(([k,c])=>[k+w,times(a,c)]));}
function fm(A,B){let out={};for(let [k,a] of Object.entries(A))for(let [l,b] of Object.entries(B)){let [i,j,w]=key(k),[p,q,v]=key(l);for(let t of sh(w,v))for(let [id,s] of Object.entries(term(i+p,j+q,t,times(a,b))))out[id]=add(out[id]??z,s);}return Object.fromEntries(Object.entries(out).filter(([,a])=>a[0]));}
const pm=new Map();
function prim(i,j,w){let ky=i+','+j+':'+w;if(pm.has(ky))return pm.get(ky);let o;
if(i===-1&&j===0)o=e(0,0,'0'+w);
else if(i===0&&j===-1)o=e(0,0,'1'+w);
else{
 let a,b,c;if(j===0){a=i+1;b=0;c=rat(1,i+1);}else{a=0;b=j+1;c=rat(-1,j+1);}
 o=e(a,b,w,c);
 if(w){let d=+w[0],s=w.slice(1);o=plus(o,sc(ip(term(a-(1-d),b-d,s)),neg(c)));}
}
pm.set(ky,o);return o;}
function ip(A){return plus(...Object.entries(A).map(([k,a])=>sc(prim(...key(k)),a)));}
function at(A,side){let V={};for(let [k,a] of Object.entries(A)){let [i,j,w]=key(k),ord=side?j:i,oth=side?i:j,coef=one;
 if(-ord>12)throw Error('Taylor cutoff exceeded');let S=series(w,side);
 for(let p=0;p<=-ord;p++){let q=S[(-ord-p)+',0'];if(q)V=plus(V,sc(q,times(a,coef)));coef=times(coef,rat(p-oth,p+1));}
 }return V;}
function from0(A){let F=ip(A),c=at(F,0);for(let k of Object.keys(c))if(k!=='')throw Error('nonrational lower endpoint');return plus(F,e(0,0,'',neg(c['']??z)));}
const esc=(D,a)=>Object.fromEntries(Object.entries(D).map(([k,v])=>[k,fm(v,a)]));
function smul(A,B,m){let D={};for(let [u,a] of Object.entries(A))for(let [v,b] of Object.entries(B)){let [i,j]=u.split(',').map(Number),[p,q]=v.split(',').map(Number);if(i+j+p+q>m)continue;let k=(i+p)+','+(j+q);D[k]=plus(D[k]??{},fm(a,b));}return D;}
function sadd(...Q){let D={};for(let A of Q)for(let [k,o] of Object.entries(A))D[k]=plus(D[k]??{},o);return D;}
function slog(A,m){let B={'0,0':e()},D={};for(let j=1;j<=m;j++){B=smul(B,A,m);D=sadd(D,Object.fromEntries(Object.entries(B).map(([k,v])=>[k,sc(v,rat(j%2?1:-1,j))])));}return D;}
function shift(A,d,s){return Object.fromEntries(Object.entries(A).map(([k,v])=>{let [a,b]=k.split(',').map(Number);return [(a+d)+','+(b+s),v];}));}
function ghost(m){
 let L={};
 for(let n=1;n<=m;n++)for(let s=0;s<n;s++){let d=n-s;
 let P={};for(let [k,v] of Object.entries(L)){let [a,b]=k.split(',').map(Number);P[(a-1)+','+b]=sc(v,a);}
 let h=Object.fromEntries(Object.entries(P).filter(([k])=>k.startsWith('0,')));
 let f1=esc(shift(h,0,1),e(-1,0,'',rat(-1)));
 let f2=esc(shift(sadd({'0,0':e()},P),1,0),e(0,-1));
 let f3=sadd(esc(shift(P,1,0),e(0,-1)),esc(shift(P,0,1),e(-1,0,'',rat(-1))),esc(shift(sadd(smul(P,P,m),P),1,1),e(-1,-1,'',rat(-1))));
 let out=sadd(slog(f1,n),slog(f2,n),esc(slog(f3,n),e(0,0,'',rat(-1))))[d+','+s]??{};
 L[d+','+s]=from0(out);
 }
 return L;
}
function result(m){let L=ghost(m),h={};for(let [k,v] of Object.entries(L))if(k.startsWith('1,'))h['0,'+k.slice(2)]=v;
 let K=slog(esc(shift(h,0,1),e(-1,0,'',rat(-1))),m),P=ip(sc(K['0,'+m],-1)),ans=plus(at(P,1),sc(at(P,0),-1));
 return {answer:Object.fromEntries(Object.entries(ans).map(([k,v])=>[k,v.join('/')])),functionTerms:Object.fromEntries(Object.entries(L).map(([k,v])=>[k,Object.keys(v).length]))};}
return [2,3,4,5,6].map(result);
}

function mzvhalf(results,M=192,prec=80){
 const Q=10n**BigInt(prec), fl=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b), ce=(a,b)=>-fl(-a,b);
 const rc=s=>[...s].reverse().map(c=>c==='0'?'1':'0').join(''), parse=w=>w.split('1').slice(0,-1).map(x=>x.length+1);
 const keys=new Set(results.flatMap(y=>Object.keys(y.answer))), halves=new Map(), sht=new Map();
 for(const w of keys)for(let j=0;j<=w.length;j++)for(const v of [w.slice(j),rc(w.slice(0,j))])if(v){const a=parse(v);if(!v.endsWith('1'))throw Error(v);halves.set(v,a);for(let k=0;k<a.length;k++)sht.set(a.slice(k).join(','),a.slice(k));}
 const seq=[...sht.values()].sort((a,b)=>b.length-a.length), value=new Map([['',[Q,Q]]]), H=new Map([['',[Q,Q]]]), V=new Map;
 for(const a of seq){value.set(a.join(','),[0n,0n]);H.set(a.join(','),[0n,0n]);}
 let max=Math.max(...seq.map(v=>v[0]));
 for(let n=1;n<=M;n++){let d=BigInt(n),ds=[1n],pow=2n**BigInt(n);for(let j=1;j<=max;j++)ds.push(ds.at(-1)*d);
  for(const a of seq){const k=a.join(','),p=a.slice(1).join(','),[x,y]=value.get(p),[l,h]=value.get(k),[u,v]=H.get(k),den=ds[a[0]];
    value.set(k,[l+fl(x,den),h+ce(y,den)]);H.set(k,[u+fl(x,den*pow),v+ce(y,den*pow)]);}
 }
 for(const [w,a] of halves){const d=BigInt(a.length-1),n=BigInt(M+1);if(2n*(n+1n)**d>3n*n**d)throw Error('tail');let [l,h]=H.get(a.join(','));V.set(w,[l,h+ce(4n*Q*n**d,2n**n)]);}
 V.set('',[Q,Q]);const W=new Map;for(const w of keys){let l=0n,h=0n;for(let i=0;i<=w.length;i++){let [a,b]=V.get(rc(w.slice(0,i))),[x,y]=V.get(w.slice(i));l+=fl(a*x,Q);h+=ce(b*y,Q);}W.set(w,[l,h]);}
 return results.map(y=>{let l=0n,h=0n;for(let [w,v] of Object.entries(y.answer)){let [a,b]=v.split('/').map(BigInt),[e,f]=W.get(w);if(a<0n)[e,f]=[f,e];l+=fl(a*e,b);h+=ce(a*f,b);}return [l,h].map(x=>x.toString());});
}
const arr=[{answer:{"01":"1/1"}},...evaluate()];
const boxes=mzvhalf(arr);
const signs=[]; for(let p=2;p<=5;p++){const [l,h]=boxes[p-1].map(BigInt),[a,b]=boxes[p-2].map(BigInt),[c,d]=boxes[p].map(BigInt);const lo=a*c-h*h,hi=b*d-l*l;if(lo<=0n)throw Error('nonpositive order '+p);signs.push([p,String(lo),String(hi)]);}
console.log(JSON.stringify({boxes,signs}));
