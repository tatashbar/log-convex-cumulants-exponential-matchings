// Node.js 18+: node fourth_cumulant_zeta.js
// Optional weight-six convergent shuffle/stuffle reduction and classical-zeta numerical enclosure.
function reduce6(){
let W=n=>Array.from({length:1<<(n-2)},(_,i)=>'0'+i.toString(2).padStart(n-2,'0')+'1').map(w=>n===2?'01':w);
function dual(w){return w.split('').reverse().map(x=>1-+x).join('');}
function sh(a,b){if(!a)return [b];if(!b)return [a];return sh(a.slice(1),b).map(c=>a[0]+c).concat(sh(a,b.slice(1)).map(c=>b[0]+c));}
function st(a,b){if(!a.length)return [b];if(!b.length)return [a];return st(a.slice(1),b).map(c=>[a[0],...c]).concat(st(a,b.slice(1)).map(c=>[b[0],...c]),st(a.slice(1),b.slice(1)).map(c=>[a[0]+b[0],...c]));}
const idx=w=>w.match(/0*1/g).map(x=>x.length), word=a=>a.map(x=>'0'.repeat(x-1)+'1').join('');
let vars=W(6),rows=[],desc=[];
function row(a,rhs,d){let q=vars.map(()=>0);for(let [w,c] of a)q[vars.indexOf(w)]+=c;rows.push(q.concat(rhs));desc.push(d);}
for(let w of vars)row([[w,1],[dual(w),-1]],[0,0],['dual',w]);
row([['000001',1]],[1,0],['singleton']);
for(let a=2;a<=3;a++)for(let w of W(a))for(let v of W(6-a)){
let r=a===3?[0,1]:[({'0001':1,'0011':.25,'0101':.75,'0111':1})[v]*7/4,0];
row(sh(w,v).map(x=>[x,1]),r,['shuffle',w,v]);row(st(idx(w),idx(v)).map(x=>[word(x),1]),r,['stuffle',w,v]);}
const z=[0n,1n], one=[1n,1n];
function rat(a,b=1n){a=BigInt(a);b=BigInt(b);if(!a)return z;if(b<0){a=-a;b=-b;}let p=a<0n?-a:a,q=b;while(q)[p,q]=[q,p%q];return [a/p,b/p];}
const add=(a,b)=>rat(a[0]*b[1]+b[0]*a[1],a[1]*b[1]), times=(a,b)=>rat(a[0]*b[0],a[1]*b[1]),neg=a=>[-a[0],a[1]];

let m=rows.length, M=rows.map((R,i)=>R.map(a=>rat(BigInt(a*16),16)).concat(Array.from({length:m},(_,j)=>rat(i===j?1:0))));
function sub(a,b){return add(a,neg(b));}
function over(a,b){return rat(a[0]*b[1],a[1]*b[0]);}
let k=0;for(let i=0;i<vars.length;i++){let j=M.findIndex((r,j)=>j>=k&&r[i][0]);if(j<0)continue;[M[k],M[j]]=[M[j],M[k]];
let p=M[k][i];M[k]=M[k].map(a=>over(a,p));for(let j=0;j<M.length;j++)if(j!==k&&M[j][i][0]){let q=M[j][i];M[j]=M[j].map((x,l)=>sub(x,times(q,M[k][l])));}k++;}
const want={'000101':-4,'000111':-24,'000011':-32,'001101':-4,'001011':-8};
let combo=Array.from({length:18+m},()=>z);for(let i=0;i<16;i++){let c=rat(want[vars[i]]??0);combo=combo.map((q,j)=>add(q,times(c,M[i][j])));}
const fmt=q=>q.join('/');
return {rank:k,coeff:combo.slice(16,18).map(fmt),proof:combo.slice(18).map((q,i)=>[desc[i],fmt(q)]).filter(([,q])=>q!=='0/1')};
}
function ordinaryBound(N=10000n,P=40n){
 const Q=10n**P, dn=(x,y)=>x>=0n?x/y:-((-x+y-1n)/y), r=(x,y)=>[dn(x*Q,y),-dn(-x*Q,y)];
 const add=([a,b],[c,d])=>[a+c,b+d],sub=([a,b],[c,d])=>[a-d,b-c],sc=([a,b],s)=>s>=0n?[a*s,b*s]:[b*s,a*s], mul=([a,b],[c,d])=>[dn(a*c,Q),-dn(-b*d,Q)];
 function Z(p){let o=[0n,0n];for(let i=1n;i<=N;i++)o=add(o,r(1n,i**p));
 let b=sub(r(1n,(p-1n)*N**(p-1n)),r(1n,2n*N**p));let e=r(p,8n*N**(p+1n));return add(o,[b[0],b[1]+e[1]]);}
 const a=Z(2n),b=Z(3n),c=Z(4n),d=Z(5n),e=Z(6n),f=Z(7n);
 let ans=[sc(a,192n),sc(b,-576n),sc(c,408n),sc(d,2208n),sc(mul(a,b),-1152n),sc(mul(b,b),432n),sc(e,-676n),sc(f,-2880n),sc(mul(a,d),1152n),sc(mul(b,c),720n)].reduce(add,[0n,0n]);
 function dec(q){let s=q.toString();let p=Number(P);return s.slice(0,-p)+'.'+s.slice(-p);}
 return ans.map(dec);
}
console.log(JSON.stringify({weightSix:reduce6(),classicalEnclosure:ordinaryBound()}));

