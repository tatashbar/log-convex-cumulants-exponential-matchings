

const scale=1n<<70n;
const f=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b);const c=(a,b)=>-f(-a,b);
const q=(a,b=1n)=>[f(a*scale,b),c(a*scale,b)];
const add=(x,y)=>[x[0]+y[0],x[1]+y[1]];
const sub=(x,y)=>[x[0]-y[1],x[1]-y[0]];
const mul=(x,y)=>{const a=x.flatMap(i=>y.map(j=>i*j));return [f(a.reduce((i,j)=>i<j?i:j),scale),c(a.reduce((i,j)=>i>j?i:j),scale)];};
const div=(x,y)=>{if(y[0]<=0n)throw Error();return mul(x,[f(scale**2n,y[1]),c(scale**2n,y[0])]);};
const one=q(1n),zero=q(0n),three=q(3n), two=q(2n),N=24;
function seq(x,y) {
  const a=sub(one,x),b=sub(one,y),h=mul(a,b);
  const A=div(one,mul(three,a)), B=div(one,mul(three,b)),D=q(2n,3n);
  const poles=[one,mul(two,A),mul(two,B),div(one,mul(three,sub(one,mul(two,x)))),div(one,mul(three,sub(one,mul(two,y)))),div(one,mul(three,h))];
  const zeros=[A,B,D];
  const vscale=div(mul(x,y),mul(q(9n),h));
  let v=Array.from({length:N+1},()=>zero);v[2]=vscale;
  for(const d of zeros)for(let j=3;j<=N;j++)v[j]=add(v[j],mul(d,v[j-1]));
  // log(1-v)'= -w, w(1-v)=v'; p times its coefficient is -w[p-1].
  let w=[zero];
  for(let j=1;j<N;j++){
    let wt=mul(q(BigInt(j+1)),v[j+1]);
    for(let i=2;i<=j;i++)wt=add(wt,mul(v[i],w[j-i]));
    w.push(wt);
  }
  let pv=poles.map(()=>one),zv=zeros.map(()=>one),t=[zero];
  for(let p=1;p<=N;p++){
    pv=pv.map((a,j)=>mul(a,poles[j]));zv=zv.map((a,j)=>mul(a,zeros[j]));
    t[p]=sub(sub(pv.reduce(add,zero),zv.reduce(add,zero)),w[p-1]);
  }
  return t;
}
function safe(x,y){const t=seq(x,y);for(let p=2;p<24;p++){const j=BigInt(p),l=t[p-1],r=t[p+1];if(l[0]<=0n||r[0]<=0n)return false;const z=t[p].reduce((a,b)=>a*a>b*b?a:b);if((j*j-1n)*z*z>=j*j*l[0]*r[0])return false;}return true;}
let a=q(1n,26n),b=q(1n,4n),s=[[0n,a[1],0n,b[1],0],[0n,a[1],q(1n,3n)[0],q(1n,3n)[1],0]],count=0,max=0;
while(s.length){const [xl,xh,yl,yh,d]=s.pop();if(safe([xl,xh],[yl,yh])){count++;max=Math.max(max,d);continue;}if(d>=40)throw Error('failed '+[xl,xh,yl,yh,d]);if(xh-xl>yh-yl){let mid=(xl+xh)/2n;s.push([xl,mid,yl,yh,d+1],[mid,xh,yl,yh,d+1]);}else{let mid=(yl+yh)/2n;s.push([xl,xh,yl,mid,d+1],[xl,xh,mid,yh,d+1]);}}
if(count!==2823||max!==15)throw Error('unexpected coverage');
console.log(`Interval cover: ${count} accepted rectangles, maximum depth ${max}.`);


