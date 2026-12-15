// Exact low orders p=2..115 for k9 exterior m≥10,n≥max(m,64); the orders p>=116 are treated by size9_tails.js. Integer-empty x intervals are removed by exact comparison. 

const W=1n<<320n, abs=a=>a<0n?-a:a, FF=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),CC=(a,b)=>-FF(-a,b);
const min=(a,b)=>a<b?a:b;
const qi=(a,b=1n)=>[FF(W*BigInt(a),BigInt(b)),CC(W*BigInt(a),BigInt(b))];
const q=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b;}const t=W*a;return[t/b,0n,t%b?1n:0n];};
const e=x=>q(x);
const a=(x,y)=>[x[0]+y[0],x[1]+y[1],x[2]+y[2]], s=(x,y)=>[x[0]-y[0],x[1]-y[1],x[2]+y[2]];
const aff=([lo,hi],track)=>{const c=(lo+hi)>>1n, h=(hi-lo)>>1n,t=hi-c-h;return track?[c,h,t]:[c,0n,h+t];};
const lower=x=>x[0]-abs(x[1])-x[2];
const m=(x,y)=>{
 const [a,b,E]=x,[c,d,F]=y, v=a*c, w=a*d+b*c;
 const rem=abs(b*d)+(abs(a)+abs(b))*F+(abs(c)+abs(d))*E+E*F;
 return[v/W,w/W,CC(rem,W)+(v%W?1n:0n)+(w%W?1n:0n)];
};
const iv=x=>{
 const [a,b,E]=x,h=abs(b)+E,L=a-h;
 if(L<=0n)throw Error("nonpositive affine denominator");
 const u=W*W,v=-b*u, aa=a*a;
 return[u/a,v/aa,CC(u*E,aa)+CC(u*h*h,aa*L)+(u%a?1n:0n)+(v%aa?1n:0n)];
};
const d=(x,y)=>m(x,iv(y));
const {ij,R}=(()=>{

const c0=0,X=4096,Y=64,Z=1; const one=new Map([[c0,1n]]);
const term=(i,v)=>new Map([[i,BigInt(v)]]);
function add(P,Q){const R=new Map(P);for(const [i,v] of Q){const w=(R.get(i)||0n)+v;if(w)R.set(i,w);else R.delete(i);}return R;}
function mul(P,Q){let R=new Map();for(const [i,v] of P)for(const [j,w] of Q){const p=i+j, h=(R.get(p)||0n)+v*w;if(h)R.set(p,h);else R.delete(p);}return R;}
function dy(P,r){
 if(!r)return P; const G=new Map(),R=new Map(),rv=BigInt(r);
 for(const [i,v] of P){const d=(i%4096)>>6,key=i-64*d;if(!G.has(key))G.set(key,[]);G.get(key)[d]=v;}
 for(const [key,A] of G){for(let d=A.length-1;d>=1;d--){const v=A[d]||0n;if(!v)continue;if(v%rv)throw Error('inexact div');const q=-v/rv;R.set(key+64*(d-1),q);A[d-1]=(A[d-1]||0n)-q;}if(A[0])throw Error('nonzero remainder');}
 return R;
}
function symbolic(k){
 let prev=[{P:one,D:[]}], fac=[];
 const lift=(obj,D)=>{let p=obj.P;for(const z of D)if(!obj.D.includes(z))p=mul(p,fac[z]);return p;};
 for(let i=1;i<=k;i++){
  const r=k-i,b=r?add(one,term(Y,-r)):one;let cur=[];
  for(let j=0;j<=i;j++){
   const a=j?add(one,term(X,-j)):one;
   const d=i-j;
   const objects=[prev[j],cur[j-1],prev[j-1]].filter(Boolean), D=[...new Set(objects.flatMap(o=>o.D))];
   let P=new Map();
   if(d){
    if(prev[j])P=add(P,mul(b,lift(prev[j],D)));
    if(cur[j-1])P=add(P,mul(mul(a,term(Z,d+1)),lift(cur[j-1],D)));
    if(prev[j-1])P=add(P,mul(mul(a,b),lift(prev[j-1],D)));
    const id=fac.length;fac.push(add(mul(a,b),term(Z,-d)));D.push(id);
   }else{
    const rr={P:dy(cur[j-1].P,r),D:cur[j-1].D};
    P=add(mul(term(Z,1),lift(rr,D)),lift(prev[j-1],D));
   }
   cur.push({P,D});
  }
  prev=cur;
 }
 let {P,D}=prev[k]; const deg=k*(k-1)/2; for(let r=1;r<k;r++){P=dy(P,r);let Q=new Map([...P].map(([i,v])=>[((i%4096)>>6)*4096+(i>>12)*64+(i%64),v]));Q=dy(Q,r);P=new Map([...Q].map(([i,v])=>[((i%4096)>>6)*4096+(i>>12)*64+(i%64),v]));}
 return [...P].map(([i,v])=>{const z=i%64;if(z>deg)throw Error('degree');const W=v*BigInt(k)**BigInt(deg-z);return [i>>12,(i%4096)>>6,z,String(W)];});
}

const k=9,P0=symbolic(9);let factors=[],ij=[];
for(let level=0;level<k-1;level++)for(let j=level;j>=0;j--){const l=level-j;ij.push([j,l]);factors.push(add(mul(add(term(0,k),term(X,-k*j)),add(one,term(Y,-l))),term(Z,-(k-1-level))));}
const P=new Map(P0.map(([i,j,z,v])=>[i*4096+j*64+z,BigInt(v)]));
const product=A=>A.reduce((p,i)=>mul(p,factors[i]),one);
const J=product(ij.map((_,i)=>i));
const E0=add(P,mul(term(0,-1),J));
const e8=[...E0].map(([i,v])=>[i>>12,(i%4096)>>6,i%64,String(v)]);
const g=(a,b)=>b?g(b,a%b):a<0n?-a:a;
const red=(A,D)=>{const G=[...A.values()].reduce(g,D);return [new Map([...A].map(([p,v])=>[p,v/G])),D/G];};
const coeff=(P,n)=>new Map([...P].filter(([i])=>i%64===n).map(([i,v])=>[i-n,v]));
const rows=P=>[...P].map(([i,v])=>[i>>12,(i%4096)>>6,String(v)]);
const order=Array.from({length:33},(_,i)=>i), R=[];
let B=new Map([...E0].map(([i,v])=>[i-2,v])), D=1n;
for(let l=0;l<33;l++){
 const h=order[l], L=factors[h], al=coeff(L,0), bt=L.get(Z);
 const n=33-l, b=bt**BigInt(n);let S=mul(B,term(0,b)),U=new Map();
 for(let j=n;j>0;j--){
  let C=coeff(S,j);
  C=new Map([...C].map(([i,v])=>{if(v%bt)throw Error('division');return[i,v/bt];}));
  const T=mul(C,term(j-1,1));
  U=add(U,T);S=add(S,mul(T,mul(L,term(0,-1))));
 }
 if([...S].some(([i])=>i%64))throw Error('remainder degree');
 const [C,d]=red(S,D*b);R.push([order.slice(0,l),rows(C),String(d)]);
 [B,D]=red(U,D*b);
}
R.push([order,rows(B),String(D)]);
// Cross-multiply independent reconstruction of entire E identity.
const lcm=(a,b)=>a/g(a,b)*b;const C0=R.reduce((s,v)=>lcm(s,BigInt(v[2])),1n);
let E=mul(E0,term(0,C0));
for(const [keep,rows,d] of R){const C=new Map(rows.map(([i,j,v])=>[i*4096+j*64,BigInt(v)]));E=add(E,mul(mul(C,product(keep)),term(2,-C0/BigInt(d))));}
if(E.size)throw Error('basis mismatch');

return {ij,R};})();
const O=e(0),I=e(1),T=e(2);
const cache=new Map();
function safe(x0,y0,M){ const x=aff(x0,true), y=aff(y0,false);
let N=0;



 const Sx=M?64n:256n,Sy=256n,ux=m(e(Sx),x),uy=m(e(Sy),y);const X=[I,ux],Y=[I,uy];for(let i=2;i<=33;i++){X[i]=m(X[i-1],ux);Y[i]=m(Y[i-1],uy);}
 const slope=(i,j)=>m(s(I,m(e(i),x)),s(I,m(e(j),y)));
 const A=ij.map(([i,j])=>slope(i,j)), DD=A.map(v=>m(e(9),v));
 const J=ij.map(([i,j],t)=>d(e(8-i-j),DD[t]));

 let MC=M?cache.get(M):null;
 if(M&&!MC){MC=R.map(([keep,coeff,num])=>{
  const D=BigInt(num),sg=D<0n?-1n:1n,MM=BigInt(M),degree=Math.max(...coeff.map(w=>w[1])), cc=new Map();
  for(const [i,j,c] of coeff)cc.set(i,(cc.get(i)||0n)+BigInt(c)*MM**BigInt(degree-j));
  const denom=sg*D*MM**BigInt(degree);
  return [...cc].map(([i,c])=>[i,q(sg*c,denom*Sx**BigInt(i))]);
 });cache.set(M,MC);}
 const Cs=R.map(([keep,coeff,num],h)=>{
  if(M){let C=O;for(const [i,c] of MC[h])C=a(C,m(c,X[i]));return C;}
  const D=BigInt(num),sg=D<0n?-1n:1n;
  let C=O;for(const [i,j,c] of coeff)C=a(C,m(q(sg*BigInt(c),sg*D*Sx**BigInt(i)*Sy**BigInt(j)),m(X[i],Y[j])));return C;
 });
 N=116;
 let V=Array(N+1).fill(O), invDD=DD.map(v=>d(I,v));
 const apply=(i)=>{for(let j=2;j<=N;j++){V[j]=m(V[j],invDD[i]);if(j>2)V[j]=a(V[j],m(J[i],V[j-1]));}};
 for(let i=0;i<34;i++){if(i)apply(i-1); V[2]=a(V[2],Cs[i]);}
 for(let i=33;i<36;i++)apply(i);
 const w=[O];
 const poles=[];
 for(let i=0;i<9;i++)for(let j=0;j<9-i;j++)poles.push(i||j?d(e(9-i-j),m(e(9),slope(i,j))):I);
 const polU=poles.map(v=>s(v,I)), polV=poles.map((v,i)=>m(v,polU[i])), polD=polU.map(v=>m(v,v));
 const jU=J.map(v=>s(v,I)),jV=J.map((v,i)=>m(v,jU[i])),jD=jU.map(v=>m(v,v));
 let powers=poles.map(()=>I),js=J.map(()=>I);
 const dot=(x,y)=>x.map((w,i)=>m(w,y[i])).reduce(a,O);
 for(let j=1;j<=N;j++){
 if(j<N){let wj=m(e(j+1),V[j+1]);for(let ii=2;ii<=j;ii++)wj=s(wj,m(V[ii],w[j-ii]));w[j]=wj;}
 const pp=powers,jp=js;powers=pp.map((v,i)=>m(v,poles[i]));js=jp.map((v,i)=>m(v,J[i]));
  if(j===1||j===N)continue;
  const b=a(s(powers.reduce(a,O),js.reduce(a,O)),w[j-1]);
  const u=a(s(dot(pp,polU),dot(jp,jU)),s(w[j-1],w[j-2]));
  const v=a(s(dot(pp,polV),dot(jp,jV)),s(w[j],w[j-1]));
  const delta=a(s(dot(pp,polD),dot(jp,jD)),a(s(w[j],m(T,w[j-1])),w[j-2]));
  if(lower(b)<=0||lower(a(m(b,b),m(e(j*j),s(m(b,delta),m(u,v)))))<=0)return false;
 }
 return N;
}

const top=qi(1,64)[1], bulk=qi(1,320)[1];
let tasks=[...Array.from({length:310},(_,i)=>i+10).map(i=>[0n,min(top,qi(1,i)[1]),...qi(1,i),0,i]),[0n,bulk,0n,bulk,0,0]],count=0,dep=0,maxN=0,skipped=0;
while(tasks.length){const [xl,xh,yl,yh,l,M]=tasks.pop();
 if(M){if(!xh){skipped++;continue;}const lower=CC(W,xh),want=BigInt(Math.max(64,M)),first=lower>want?lower:want;if(xl&&first*xl>W){skipped++;continue;}}
 const r=safe([xl,xh],[yl,yh],M);
 if(r){count++;dep=Math.max(dep,l);maxN=Math.max(maxN,r);continue;}
 if(l===35)throw Error([xl,xh,yl,yh,l,M]);
 if(xh-xl>yh-yl){const x=(xl+xh)/2n;tasks.push([xl,x,yl,yh,l+1,M],[x,xh,yl,yh,l+1,M]);}
 else{const y=(yl+yh)/2n;tasks.push([xl,xh,yl,y,l+1,M],[xl,xh,y,yh,l+1,M]);}
}
if(count!==1550||dep!==6||maxN!==116||skipped!==0)throw Error('bulk coverage');console.log({count,dep,maxN,skipped});

