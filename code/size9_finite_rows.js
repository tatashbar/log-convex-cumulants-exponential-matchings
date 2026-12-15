

function raw(k,m,n,N){
 const gcd=(a,b)=>b?gcd(b,a%b):a,lcm=(a,b)=>a/gcd(a,b)*b;
 let L=1n,H=1n;
 for(let i=1;i<=k;i++){const ni=BigInt(n-k+i);L=lcm(L,ni);for(let d=1;d<=i;d++){const v=BigInt(m-i+d);H=lcm(H,v);L=lcm(L,v*ni);}}
 const zero=Array(N+1).fill(0n);let prev=[[1n,...zero.slice(1)]];
 for(let i=1;i<=k;i++){
  let cur=[];const ni=BigInt(n-k+i);
  for(let d=i;d>=0;d--){
   const v=BigInt(m-i+d),t=BigInt(d+1)*L/ni,a=d?H/v:0n,b=d?BigInt(d)*L/(v*ni):0n;
   const f=prev[d-1]||zero,g=prev[d]||zero,r=cur[d+1]||zero,w=[];
   for(let p=0;p<=N;p++)w[p]=a*f[p]+H*g[p]+(p?t*r[p-1]+b*w[p-1]:0n);
   cur[d]=w;
  }prev=cur;
 }
return[L,prev[0]];}

function gcd(a,b){while(b){const r=a%b;a=b;b=r;}return a<0n?-a:a;}
function cert(k,m,n){
 const degree=k*(k-1)/2, M=BigInt(m*n), K=BigInt(k);
 const [L,g]=raw(k,m,n,degree);
 let Q=[1n], poles=[];
 for(let i=1;i<=k;i++)for(let d=1;d<=i;d++){
   let r=L*BigInt(d)/BigInt((m-i+d)*(n-k+i));poles.push(r);
   let V=[...Q,0n];for(let j=1;j<V.length;j++)V[j]-=r*Q[j-1];Q=V;
 }
 let A=g.map((_,i)=>{let s=0n;for(let j=0;j<=i;j++)s+=g[j]*Q[i-j];return s;});
 let G=A.reduce(gcd,0n);A=A.map(v=>v/G);while(A.at(-1)===0n)A.pop();
 let d=A.length-1;
 function schurFF(a,b){
 let v=A.map((x,j)=>x*(a*L*K)**BigInt(d-j)*(b*M)**BigInt(j));
 const norm=v.reduce(gcd,0n);v=v.map(x=>x/norm);
 let prev=1n,step=0;
 while(v.length>1){
   const a=v[0],z=v.at(-1),d=v.length-1;
   if(a*a<=z*z)return false;
   const w=[];for(let j=0;j<d;j++){const x=a*v[j]-z*v[d-j];if(x%prev!==0n)throw Error("non-exact Schur");w.push(x/prev);}
   if(step++>0)prev=a;v=w;
 }
 return v[0]!==0n;
}
 
function schur(a,b){
 const W=1n<<384n,down=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),up=(a,b)=>-down(-a,b), q=(a,b)=>[down(W*a,b),up(W*a,b)];
 const min=(a,b)=>a<b?a:b,max=(a,b)=>a>b?a:b;
 const mul=(x,y)=>{const a=x[0]*y[0],b=x[0]*y[1],c=x[1]*y[0],d=x[1]*y[1];return[down(min(min(a,b),min(c,d)),W),up(max(max(a,b),max(c,d)),W)];};
 const sub=(x,y)=>[x[0]-y[1],x[1]-y[0]],one=[W,W];
 const u=a*L*K,v=b*M;
 let P=A.map((x,j)=>q(x*v**BigInt(j),A[0]*u**BigInt(j)));
 while(P.length>1){
  const z=P.at(-1), ab=max(-z[0],z[1]);
  if(ab>=W){
   if(z[0]>=W||z[1]<=-W)return false;
   return schurFF(a,b);
  }
  const aa=sub(one,mul(z,z));
  if(aa[0]<=0n)return schurFF(a,b);
  const inv=[down(W*W,aa[1]),up(W*W,aa[0])],p=P.length-1;
  P=[one,...P.slice(1,-1).map((v,i)=>mul(sub(v,mul(z,P[p-i-1])),inv))];
 }
 return true;
}
let hi=[464n,480n,496n,504n,508n,510n,511n].find(a=>schur(a,512n));if(hi===undefined)return ['gap',m,n];
 const d0=BigInt(poles.filter(v=>v*M===L*K).length);
 let N=2n;for(;N<3000n;N++)if(4n*BigInt(d)*N*N*hi**(N-1n)<d0*512n**(N-1n)&&hi*(N+1n)**2n<=512n*N*N)break;
 if(N===3000n)return ['bound',m,n,Number(hi)];
 const U=A[0];A=A.map((v,j)=>j?v*U**BigInt(j-1):1n);poles=poles.map(v=>v*U);
 const S=[0n], B=[0n], pp=poles.map(()=>1n);
 for(let p=1;p<=Number(N);p++){
   let s=p<=d?BigInt(p)*A[p]:0n;for(let j=1;j<=Math.min(d,p-1);j++)s+=A[j]*S[p-j];S[p]=-s;
   for(let j=0;j<pp.length;j++)pp[j]*=poles[j];B[p]=pp.reduce((a,b)=>a+b,0n)-S[p];
   if(p>=3){let j=BigInt(p-1);if((j*j-1n)*B[p-1]**2n>=j*j*B[p-2]*B[p])return ['defect',m,n,p-1];}
 }
 return ['ok',Number(N),Number(hi),d];
}

const R=+process.argv[2],Q=+process.argv[3];let counts=0,max=[0],issues=[];const t0=Date.now();
for(let m=9;m<=64;m++){if(m%Q!==R)continue;for(let n=m;n<=64;n++){
 const r=cert(9,m,n);if(r[0]==="ok"){counts++;if(r[1]>max[0])max=[r[1],m,n,r[2],r[3]];}else issues.push(r);
}console.log(JSON.stringify({m,counts,max,issues,sec:Math.round((Date.now()-t0)/1000)}));}
console.log(JSON.stringify({done:true,R,Q,counts,max,issues}));
