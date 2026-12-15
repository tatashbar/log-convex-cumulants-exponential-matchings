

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

const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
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
 function schur(a,b){
 let P=A.map((v,j)=>v*(a*L*K)**BigInt(d-j)*(b*M)**BigInt(j));
 const norm=P.reduce(gcd,0n);P=P.map(v=>v/norm);
 const H=Array.from({length:d},(_,i)=>Array.from({length:d},(_,j)=>{
  let s=0n;for(let k=0;k<=Math.min(i,j);k++)s+=P[i-k]*P[j-k]-P[d-i+k]*P[d-j+k];return s;
 }));
 let u=1n;
 for(let k=0;k<d;k++){const v=H[k][k];if(v<=0n)return false;
   for(let i=k+1;i<d;i++)for(let j=i;j<d;j++){const num=H[i][j]*v-H[i][k]*H[k][j];if(num%u)throw Error('nonexact Bareiss division');const z=num/u;H[i][j]=z;H[j][i]=z;}
   u=v;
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
const R=+process.argv[2],Q=+process.argv[3];let passed=0,max=[0];const t0=Date.now();
for(let m=8;m<=64;m++){if(m%Q!==R)continue;for(let n=m;n<=64;n++){
 const r=cert(8,m,n);if(r[0]!=="ok")throw Error(JSON.stringify(r));
 ++passed;if(r[1]>max[0])max=[r[1],m,n,r[2],r[3]];
}console.log(JSON.stringify({m,passed,max,sec:Math.round((Date.now()-t0)/1000)}));}
console.log(JSON.stringify({done:true,R,passed,max}));
