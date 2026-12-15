const {bulk,edge}=require('./size9_model.js');


const gg=(a,b)=>b?gg(b,a%b):a<0n?-a:a;
const rat=(a,b=1n)=>{let d=gg(a,b);return [a/d,b/d];};
const cmp=(a,b)=>{let d=a[0]*b[1]-a[1]*b[0];return d>0n?1:d<0n?-1:0};
const axisRoots=(k,Y)=>{let Z=[];for(let i=0n;i<k-1n;i++)for(let j=0n;j<k-1n-i;j++)Z.push(rat(k*(Y[1]-j*Y[0]),(k-1n-i-j)*Y[1]));return Z;};
function axisCount(k,y0,y1,R){
 let U=axisRoots(k,y0),L=axisRoots(k,y1),n=0;
 for(let j=0;j<U.length;j++){
  if(cmp(R,L[j])>=0&&cmp(R,U[j])<=0)return null;
  if(cmp(R,U[j])>0)n++;
 }
 return n;
}
function realSign(rows,degree,X,Y,R){let p=0n;for(let [x,y,z,c]of rows)p+=BigInt(c)*X[0]**BigInt(x)*X[1]**BigInt(degree-x)*Y[0]**BigInt(y)*Y[1]**BigInt(degree-y)*R[0]**BigInt(z)*R[1]**BigInt(degree-z);return p>0n?1:p<0n?-1:0;}
function pilot(rows,k,degree,DX,DY,edge,A,B){
 let R=rat(A,B),lo=edge?[1n,DY]:[0n,1n],hi=[1n,DY],n=axisCount(k,lo,hi,R);
 if(n===null)return null;
 let s=n%2===0?1:-1;
 for(let X of [[1n,DX],[1n,2n*DX]])for(let Y of [lo,hi])if(realSign(rows,degree,X,Y,R)!==s)return null;
 return n;
}
function tail(pairs,d,cap=10000n){
 // pairs=[interior cumulative count, [radius num,den]], must include a zero-count innermost radius.
 pairs=pairs.slice().sort((a,b)=>cmp(a[1],b[1]));
 if(!pairs.length||pairs[0][0]!==0)throw Error("need zero-count radius");
 let counts=[],old=0;
 for(let [n,r]of pairs){if(n<old)throw Error("nonmonotone certified counts");if(n>old)counts.push([n-old,r]);old=n;}
 if(d.deg>old)counts.push([d.deg-old,pairs[pairs.length-1][1]]);
 // A shell's roots have reciprocal upper bound at the PREVIOUS proven radius.
 counts=[];for(let j=0;j<pairs.length;j++){let [n,r]=pairs[j],next=j+1<pairs.length?pairs[j+1][0]:d.deg;if(next>n)counts.push([next-n,r]);}
 let L=counts.reduce((a,[n,r])=>a/gg(a,r[0])*r[0],1n),Q=counts.map(([n,r])=>[BigInt(n),(L/r[0])*r[1]]);
 for(let p=2n;p<=cap;p++){
  let W=Q.reduce((a,[n,q])=>a+n*q**(p-1n),0n),v=p*p;
  if(4n*v*W<BigInt(d.mult)*L**(p-1n)&&Q.every(([n,q])=>q*(p+1n)**2n<=L*v))return {p:String(p),shells:counts.map(([n,r])=>[n,r.map(String)])};
 }
 return null;
}


const zz=(n,k)=>{if(k<0||k>n)return 0n;let r=1n;for(let j=1;j<=k;j++)r=r*BigInt(n-j+1)/BigInt(j);return r};
function bernEngine(rows,edge){
 const deg=[0,1,2].map(i=>edge&&i===1?0:Math.max(...rows.map(r=>r[i])));
 const size=deg.map(x=>x+1),T=size[0]*size[1]*size[2],ix=(a,b,c)=>(a*size[1]+b)*size[2]+c;
 const sf=deg.map(d=>{let D=Array.from({length:d+1},(_,k)=>zz(d,k)),L=D.reduce((a,b)=>a/gg(a,b)*b,1n);return Array.from({length:d+1},(_,j)=>D.slice(0,j+1).map((c,i)=>zz(j,i)*(L/c)));});
 const linesBy=deg.map((_,d)=>{let lines=[];for(let x=0;x<size[0];x++)for(let y=0;y<size[1];y++)for(let u=0;u<size[2];u++){
  let w=[x,y,u];if(w[d])continue;let js=[];for(let i=0;i<size[d];i++){w[d]=i;js.push(ix(...w));}lines.push(js);
 }return lines;});
 const coef=Array.from({length:deg[2]+1},(_,i)=>Array.from({length:i+1},(_,j)=>zz(i,j)));
 function initialize(DX,DY,A,B,sign){
  let R=Array(T).fill(0n),I=R.slice(),lim=deg[2],my=Math.max(...rows.map(r=>r[1]));
  for(let [x,y,k,w]of rows){let Y=edge?0:y,W=BigInt(w)*DX**BigInt(deg[0]-x)*DY**BigInt(my-y)*(sign*A)**BigInt(k)*B**BigInt(lim-k);
   for(let j=0;j<=k;j++)for(let l=0;l<=lim-k;l++){let u=j+l,v=W*coef[k][j]*coef[lim-k][l]*(-1n)**BigInt(l+Math.floor(u/2));(u%2?I:R)[ix(x,Y,u)]+=v;}}
  function transform(a){for(let d=0;d<3;d++){if(!deg[d])continue;let r=Array(T).fill(0n);for(let js of linesBy[d])for(let j=0;j<js.length;j++)for(let i=0;i<=j;i++)r[js[j]]+=a[js[i]]*sf[d][j][i];a=r;}return a;}
  return [transform(R),transform(I)];
 }
 function split(P,d){let L=Array(T),R=Array(T),n=deg[d];
  for(let js of linesBy[d]){let q=js.map(i=>P[i]);for(let j=0;j<=n;j++){let a=1n<<BigInt(n-j); L[js[j]]=a*q[0];R[js[n-j]]=a*q[n-j];for(let i=0;i<n-j;i++)q[i]+=q[i+1];}}
  return [L,R];
 }
 function cert(R,I,limit,cap){
  let leaves=0,depth=0,nodes=0,path=[];
  const axes=edge?[2,0,2]:[2,2,1,2,0],nozero=P=>P.every(x=>x>0n)||P.every(x=>x<0n);
  function walk(R,I,d){nodes++;if(nozero(R)||nozero(I)){leaves++;depth=Math.max(depth,d);return true;}if(d>=limit||nodes>=cap)return false;
   let i=axes[d%axes.length],rr=split(R,i),ii=split(I,i);
   for(let j=0;j<2;j++){path.push([i,j]);if(!walk(rr[j],ii[j],d+1))return false;path.pop();}
   return true;
  }
  return {pass:walk(R,I,0),leaves,depth,nodes,path};
 }
 return {initialize,cert,deg};
}




const radd=(a,b)=>rat(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),rmul=(a,b)=>rat(a[0]*b[0],a[1]*b[1]),rpow=(a,N)=>rat(a[0]**N,a[1]**N),rscale=(a,b)=>rat(a[0]*b,a[1]);



function edgeCurve(rows,N,A,B,J,maxDepth=40){
 let degree=Math.max(...rows.map(r=>r[0]+r[2])),dx=Math.max(...rows.map(r=>r[0])),ds=Math.max(...rows.map(r=>r[2]));
 let coeff=Array(degree+1).fill(0n);
 for(let [i,y,k,c]of rows){if(y)throw Error("not edge");let v=BigInt(c)*N**BigInt(dx-i)*J**BigInt(ds-k);
 for(let j=0;j<=k;j++)coeff[i+j]+=v*zz(k,j)*A**BigInt(k-j)*(B-A)**BigInt(j);}
 const bin=Array.from({length:degree+1},(_,j)=>zz(degree,j)),L=bin.reduce((a,b)=>a/gg(a,b)*b,1n);
 let ben=Array(degree+1).fill(0n);for(let j=0;j<=degree;j++)for(let i=0;i<=j;i++)ben[j]+=coeff[i]*zz(j,i)*(L/bin[i]);
 let marginSign=ben[0]<0n?-1:ben[0]>0n?1:0,leaves=0,dep=0;
 function walk(a,d){if(a.every(t=>marginSign===1?t>0n:t<0n)){leaves++;dep=Math.max(dep,d);return true;}if(!marginSign||d>=maxDepth||[a[0],a[degree]].some(t=>marginSign===1?t<=0n:t>=0n))return false;
 let x=Array(degree+1),y=Array(degree+1),q=a.slice();for(let j=0;j<=degree;j++){let c=1n<<BigInt(degree-j);x[j]=c*q[0];y[degree-j]=c*q[degree-j];for(let i=0;i<degree-j;i++)q[i]+=q[i+1];}
 return walk(x,d+1)&&walk(y,d+1);}
 return {pass:walk(ben,0),marginSign,leaves,depth:dep};
}




function tailPositiveRoots(k,N,M,d,qbounds,outerPairs){
 const deg=Number(k*(k-1n)/2n),shells=[];
 if(outerPairs[0][0]!==qbounds.length||d<BigInt(qbounds.length))throw Error('absorption mismatch');
 for(let i=0;i<outerPairs.length;i++){let [c,r]=outerPairs[i],z=i+1<outerPairs.length?outerPairs[i+1][0]:deg;if(z>c)shells.push([BigInt(z-c),rat(r[1],r[0])]);}
 let poles=[];for(let i=0n;i<k;i++)for(let j=0n;j<k-i;j++){let t=rat((k-i-j)*N*M,k*(N-i)*(M-j));if(cmp(t,[1n,1n])>0)throw Error('pole slope');poles.push(t);}
 for(let p=2n;p<2000n;p++){
 const monot=r=>r[0]*(p+1n)**2n<=r[1]*p*p;
 if(!qbounds.every(monot)||!shells.every(([n,r])=>monot(r)))continue;
 let U=poles.reduce((a,r)=>radd(a,rpow(r,p-1n)),[0n,1n]);
 let e=shells.reduce((a,[n,r])=>radd(a,rscale(rpow(r,p-1n),n)),[0n,1n]);
 let error=radd(rscale(rmul(U,e),4n*p*p),rscale(rmul(e,e),2n*p*p));
 let lower=qbounds.reduce((a,q)=>radd(a,radd(rscale(rpow(q,p),-2n*d),rscale(rmul(rpow(q,p-1n),rpow(radd([1n,1n],rscale(q,-1n)),2n)),-d*p*p))),[d*d,1n]);
 if(cmp(lower,error)>0)return String(p);
 }
 return null;
}




function tailAbsFast(k,N,M,d,qbounds,outerPairs){
 const degree=Number(k*(k-1n)/2n),shell=[];
 if(outerPairs[0][0]!==qbounds.length||d<BigInt(qbounds.length))throw Error('absorb');
 for(let i=0;i<outerPairs.length;i++){
  let [a,r]=outerPairs[i],b=i+1===outerPairs.length?degree:outerPairs[i+1][0];
  if(b>a)shell.push([BigInt(b-a),rat(r[1],r[0])]);
 }
 let poles=[];for(let i=0n;i<k;i++)for(let j=0n;j<k-i;j++)poles.push(rat((k-i-j)*N*M,k*(N-i)*(M-j)));
 let Den=[...poles,...qbounds,...shell.map(z=>z[1])].reduce((a,[b,c])=>a/gg(a,c)*c,1n);
 const sc=([a,b])=>a*(Den/b);
 let p1=poles.map(sc), q1=qbounds.map(sc), q2=shell.map(([n,q])=>[n,sc(q)]);
 for(let p=2n;p<=4000n;p++){
  let M=p*p;
  if(q1.some(q=>q*(p+1n)**2n>Den*M)||q2.some(([n,q])=>q*(p+1n)**2n>Den*M))continue;
  let U=p1.reduce((a,q)=>a+q**(p-1n),0n),E=q2.reduce((a,[n,q])=>a+n*q**(p-1n),0n);
  let err=4n*M*U*E+2n*M*E*E;
  let lower=q1.reduce((a,q)=>a-2n*d*Den*q**p-d*M*q**(p-1n)*(Den-q)**2n,d*d*Den**(p+1n));
  if(p>=3n?lower*Den**(p-3n)>err:lower>err*Den)return String(p);
 }
 return null;
}



const e=bernEngine(edge,true),ue=bernEngine(bulk,false);
const expectEdge=[[283,0,230,14],[294,2,184,15],[302,3,168,14],[314,4,158,12]];
const expectBulk=[[283,0,1495,85],[291,1,1704,87]];
for(const [engine,isEdge,den,cases] of [[e,true,9n,expectEdge],[ue,false,10n,expectBulk]]){
for(const [a,axis,plus,minus] of cases){
 const radius=[BigInt(a),256n];const ax=axisCount(9n,isEdge?[1n,den]:[0n,1n],[1n,den],radius);if(ax!==axis)throw Error('axis count');
 for(const [sig,num] of [[1n,plus],[-1n,minus]]){
   const rr=engine.cert(...engine.initialize(64n,den,radius[0],256n,sig),38,100000);
   if(!rr.pass||rr.leaves!==num)throw Error('unexpected angle coverage: '+JSON.stringify({rr,isEdge,a,sig:Number(sig),num}));
 }
 console.log({isEdge,numeratorOfRadius:a,axis,plus,minus});
}}
for(const [a,b,sign] of [[11340n,11160n,-1],[11550n,11370n,1],[11800n,11625n,-1]]){
 const cut=edgeCurve(edge,64n,a,b,10000n);if(!cut.pass||Number(cut.marginSign)!==sign)throw Error('real cut');
}
const low=tailPositiveRoots(9n,64n,9n,9n,[[256n,283n],[10000n,11160n],[256n,294n],[256n,302n]],[[4,[314n,256n]]]);
const high=tailAbsFast(9n,64n,10n,1n,[[256n,283n]],[[1,[291n,256n]]]);if(low!=='54'||high!=='116')throw Error('tail arithmetic');console.log({tailEdge:low,tailBulk:high});
