function enclosure(exponent=16,P=35){
const N=(1<<exponent)-1,Q=10n**BigInt(P), data=[[[5],-2],[[4,1],46],[[4],12],[[3],-24],[[2],8],[[3,2],-2],[[2,2],6],[[2,3],-2],[[4,2],-4],[[4,1,1],-24],[[5,1],-32],[[3,1,2],-4],[[3,2,1],-8],[[5,1,1],-24],[[3,1],2]];
const ks=new Map;for(const [a] of data)for(let i=0;i<a.length;i++){let v=a.slice(i);ks.set(v.join(','),v);}
let list=[...ks.values()].sort((a,b)=>b.length-a.length), F=new Map([['',[Q,Q]]]);for(let k of ks.keys())F.set(k,[0n,0n]);
function dn(n,d){if(n<0n)return -((-n+d-1n)/d);return n/d;}
function div(n,d){return [dn(n,d),-dn(-n,d)];}
for(let n=1;n<=N;n++){let bn=BigInt(n),pow=[1n,bn];for(let i=2;i<=7;i++)pow.push(pow[i-1]*bn);for(let v of list){let k=v.join(','),s=v.slice(1).join(','),[a,b]=F.get(k),[x,y]=F.get(s);F.set(k,[a+div(x,pow[v[0]])[0],b+div(y,pow[v[0]])[1]]);}}
function asym(a){return [div(Q,BigInt(a-1)*BigInt(N+1)**BigInt(a-1))[0],div(Q,BigInt(a-1)*BigInt(N)**BigInt(a-1))[1]];}
function bound(a){let [l,h]=F.get(a.join(',')),[b,...r]=a;
 if(!r.length){let [p,q]=asym(b);return [l+p,h+q];}
 if(r[0]>=2){let [p,q]=asym(b),[p0,q0]=F.get(r.join(',')),[,z]=bound(r);return [l+div(p*p0,Q)[0],h+div(q*z,Q)[1]];}
 // A dyadic tail starting at 2^exponent. Use H_{n-1} ≤ 1+log n ≤ exponent+j+2 on block j.
 // Consecutive terms after factoring 2^{(1-b)*exponent} have ratio at most ((exponent+3)/(exponent+2))^depth * 2^{1-b} ≤ 3/4.
 let mm=BigInt(exponent+2),d=r.length,p=BigInt(d),fac=1n;for(let i=2;i<=d;i++)fac*=BigInt(i);
 if(4n*(mm+1n)**p>3n*mm**p*2n**BigInt(b-1))throw Error('unsafe dyadic ratio');
 let upper=div(4n*Q*mm**p,fac*BigInt(N+1)**BigInt(b-1))[1];
 return [l,h+upper];}
let low=0n,up=0n;
for(let [a,c] of data){let [l,h]=bound(a);if(c<0)[l,h]=[h,l];low+=24n*BigInt(c)*l;up+=24n*BigInt(c)*h;}
const out=y=>{let s=y.toString();return s.slice(0,-P)+'.'+s.slice(-P);};return {N,interval:[out(low),out(up)],terms:data};}

console.log(JSON.stringify(enclosure()));
