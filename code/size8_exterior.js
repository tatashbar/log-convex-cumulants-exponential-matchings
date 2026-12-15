
const W=1n<<320n, FF=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),CC=(a,b)=>-FF(-a,b);
const q=(a,b=1n)=>[FF(W*BigInt(a),BigInt(b)),CC(W*BigInt(a),BigInt(b))];
const e=x=>q(x);
const a=(x,y)=>[x[0]+y[0],x[1]+y[1]],s=(x,y)=>[x[0]-y[1],x[1]-y[0]];
const min=(a,b)=>a<b?a:b,mmax=(a,b)=>a>b?a:b;
const m=(x,y)=>{const A=x[0]*y[0],B=x[0]*y[1],C=x[1]*y[0],D=x[1]*y[1];return[FF(min(min(A,B),min(C,D)),W),CC(mmax(mmax(A,B),mmax(C,D)),W)]};
const d=(x,y)=>{if(y[0]<=0n)throw Error("interval division");return m(x,[FF(W*W,y[1]),CC(W*W,y[0])]);};
const ab=x=>mmax(-x[0],x[1]);
const {ij,R}=(()=>{
const c0=0,X=4096,Y=64,Z=1; const one=new Map([[c0,1n]]);
const term=(i,v)=>new Map([[i,BigInt(v)]]);
function add(P,Q){const R=new Map(P);for(const [i,v] of Q){const w=(R.get(i)||0n)+v;if(w)R.set(i,w);else R.delete(i);}return R;}
function mul(P,Q){let R=new Map();for(const [i,v] of P)for(const [j,w] of Q){const p=i+j, h=(R.get(p)||0n)+v*w;if(h)R.set(p,h);else R.delete(p);}return R;}
function dy(P,r){if(!r)return P;let Q=new Map(P),R=new Map();while(Q.size){const i=Math.max(...Q.keys()),v=Q.get(i);if((i%4096>>6)===0||v%BigInt(r))throw Error('inexact division');const j=i-Y,u=-v/BigInt(r);R.set(j,u);Q.delete(i);const w=(Q.get(j)||0n)-u;if(w)Q.set(j,w);else Q.delete(j);}return R;}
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
const k=8,P0=symbolic(8);let factors=[],ij=[];
const independent=new Map(require('./size8_numerator.js').map(([x,y,z,c])=>[[x,y,z].join(),c]));
if(P0.length!==7183||P0.some(([x,y,z,c])=>independent.get([x,y,z].join())!==c))throw Error('symbolic linkage');
console.log({independentNumeratorAgreement:7183});
for(let level=0;level<k-1;level++)for(let j=level;j>=0;j--){const l=level-j;ij.push([j,l]);factors.push(add(mul(add(term(0,k),term(X,-k*j)),add(one,term(Y,-l))),term(Z,-(k-1-level))));}
const P=new Map(P0.map(([i,j,z,v])=>[i*4096+j*64+z,BigInt(v)]));
const product=A=>A.reduce((p,i)=>mul(p,factors[i]),one);
const J=product(ij.map((_,i)=>i));
const E0=add(P,mul(term(0,-1),J));
if(E0.size!==5516||[...E0.keys()].some(i=>i%64<2))throw Error('symbolic coverage');
const e8=[...E0].map(([i,v])=>[i>>12,(i%4096)>>6,i%64,String(v)]);
const g=(a,b)=>b?g(b,a%b):a<0n?-a:a;
const red=(A,D)=>{const G=[...A.values()].reduce(g,D);return [new Map([...A].map(([p,v])=>[p,v/G])),D/G];};
const coeff=(P,n)=>new Map([...P].filter(([i])=>i%64===n).map(([i,v])=>[i-n,v]));
const rows=P=>[...P].map(([i,v])=>[i>>12,(i%4096)>>6,String(v)]);
const order=Array.from({length:25},(_,i)=>i), R=[];
let B=new Map([...E0].map(([i,v])=>[i-2,v])), D=1n;
for(let l=0;l<25;l++){
 const h=order[l], L=factors[h], al=coeff(L,0), bt=L.get(Z);
 const n=25-l, b=bt**BigInt(n);let S=mul(B,term(0,b)),U=new Map();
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
function safe(x,y,M){
let N=0;



 const X=[I,x],Y=[I,y];for(let i=2;i<=25;i++){X[i]=m(X[i-1],x);Y[i]=m(Y[i-1],y);}
 const slope=(i,j)=>m(s(I,m(e(i),x)),s(I,m(e(j),y)));
 const A=ij.map(([i,j])=>slope(i,j)), DD=A.map(v=>m(e(8),v));
 const J=ij.map(([i,j],t)=>d(e(7-i-j),DD[t]));

 let MC=M?cache.get(M):null;
 if(M&&!MC){MC=R.map(([keep,coeff,num])=>{
  const D=BigInt(num),sg=D<0n?-1n:1n,MM=BigInt(M),degree=Math.max(...coeff.map(w=>w[1])), cc=new Map();
  for(const [i,j,c] of coeff)cc.set(i,(cc.get(i)||0n)+BigInt(c)*MM**BigInt(degree-j));
  const denom=sg*D*MM**BigInt(degree);
  return [...cc].map(([i,c])=>[i,q(sg*c,denom)]);
 });cache.set(M,MC);}
 const Cs=R.map(([keep,coeff,num],h)=>{
  if(M){let C=O;for(const [i,c] of MC[h])C=a(C,m(c,X[i]));return C;}
  const D=BigInt(num),sg=D<0n?-1n:1n;
  let C=O;for(const [i,j,c] of coeff)C=a(C,m(q(sg*BigInt(c),sg*D),m(X[i],Y[j])));return C;
 });
 let arc=null;
 for(const [u,v] of [[5n,4n],[6n,5n],[7n,6n],[8n,7n],[9n,8n],[10n,9n],[20n,19n]]){
   const r=q(u,v), lm=ij.map(([i,j],k)=>s(DD[k],m(e(7-i-j),r)));
   if(lm.some(z=>z[0]<=0n))continue;
   let V=O;
   for(let i=0;i<26;i++){if(i){const l=lm[i-1][0];V=d(V,[l,l]);}const t=ab(Cs[i]);V=a(V,[t,t]);}
   for(let i=25;i<28;i++){const l=lm[i][0];V=d(V,[l,l]);}
   if(m(m(r,r),V)[1]<W){arc=[u,v];break;}
 }
 if(!arc)return 0;
 const [u,v]=arc, d0=M===8?8n:1n;
 let n=2n;for(;n<350n;n++)if(112n*n*n*v**(n-1n)<d0*u**(n-1n)&&v*(n+1n)**2n<=u*n*n)break;
 if(n===350n)return 0;
 N=Number(n);
 let V=Array(N+1).fill(O);
 const apply=(i)=>{for(let j=2;j<=N;j++){V[j]=d(V[j],DD[i]);if(j>2)V[j]=a(V[j],m(J[i],V[j-1]));}};
 for(let i=0;i<26;i++){if(i)apply(i-1); V[2]=a(V[2],Cs[i]);}
 for(let i=25;i<28;i++)apply(i);
 const w=[O];
 for(let j=1;j<N;j++){let t=m(e(j+1),V[j+1]);for(let i=2;i<=j;i++)t=s(t,m(V[i],w[j-i]));w[j]=t;}
 const poles=[];
 for(let i=0;i<8;i++)for(let j=0;j<8-i;j++)poles.push(i||j?d(e(8-i-j),m(e(8),slope(i,j))):I);
 const polU=poles.map(v=>s(v,I)), polV=poles.map((v,i)=>m(v,polU[i])), polD=polU.map(v=>m(v,v));
 const jU=J.map(v=>s(v,I)),jV=J.map((v,i)=>m(v,jU[i])),jD=jU.map(v=>m(v,v));
 let powers=poles.map(()=>I),js=J.map(()=>I);
 const dot=(x,y)=>x.map((w,i)=>m(w,y[i])).reduce(a,O);
 for(let j=1;j<=N;j++){
  const pp=powers,jp=js;powers=pp.map((v,i)=>m(v,poles[i]));js=jp.map((v,i)=>m(v,J[i]));
  if(j===1||j===N)continue;
  const b=a(s(powers.reduce(a,O),js.reduce(a,O)),w[j-1]);
  const u=a(s(dot(pp,polU),dot(jp,jU)),s(w[j-1],w[j-2]));
  const v=a(s(dot(pp,polV),dot(jp,jV)),s(w[j],w[j-1]));
  const delta=a(s(dot(pp,polD),dot(jp,jD)),a(s(w[j],m(T,w[j-1])),w[j-2]));
  if(b[0]<=0||a(m(b,b),m(e(j*j),s(m(b,delta),m(u,v))))[0]<=0)return false;
 }
 return N;
}

const top=q(1,64)[1], bulk=q(1,256)[1];
let tasks=[...Array.from({length:248},(_,i)=>i+8).map(i=>[0n,min(top,q(1,i)[1]),...q(1,i),0,i]),[0n,bulk,0n,bulk,0,0]],count=0,dep=0,maxN=0;
while(tasks.length){const [xl,xh,yl,yh,l,M]=tasks.pop();
 const r=safe([xl,xh],[yl,yh],M);
 if(r){count++;dep=Math.max(dep,l);maxN=Math.max(maxN,r);continue;}
 if(l===35)throw Error([xl,xh,yl,yh,l,M]);
 if(xh-xl>yh-yl){const x=(xl+xh)/2n;tasks.push([xl,x,yl,yh,l+1,M],[x,xh,yl,yh,l+1,M]);}
 else{const y=(yl+yh)/2n;tasks.push([xl,xh,yl,y,l+1,M],[xl,xh,y,yh,l+1,M]);}
}
if(count!==4933||dep!==10||maxN!==140)throw Error('interval coverage');console.log({count,dep,maxN});


