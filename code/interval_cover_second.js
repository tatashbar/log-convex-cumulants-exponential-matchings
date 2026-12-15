

const S=1n<<70n, I=v=>[v*S,v*S], frac=(a,b)=>[a*S/b,(a*S+b-1n)/b], range=(a,b)=>[a[0],b[1]], plus=(a,b)=>[a[0]+b[0],a[1]+b[1]], sub=(a,b)=>[a[0]-b[1],a[1]-b[0]], mul=(a,b)=>[a[0]*b[0]/S,(a[1]*b[1]+S-1n)/S], div=(a,b)=>[a[0]*S/b[1],(a[1]*S+b[0]-1n)/b[0]], sc=(a,b)=>a.map(x=>x*BigInt(b)), one=I(1n), zero=I(0n), sum=arr=>arr.reduce(plus,zero);
function cert(X,Y,P){
let x1=sub(one,X), y1=sub(one,Y);
let poles=[one,div(I(2n),sc(x1,3)),div(I(2n),sc(y1,3)),div(one,sc(sub(one,sc(X,2)),3)),div(one,sc(sub(one,sc(Y,2)),3)),div(one,sc(mul(x1,y1),3))];
let roots=[frac(2n,3n),div(one,sc(x1,3)),div(one,sc(y1,3))];
let pref=div(mul(X,Y),sc(mul(x1,y1),9));
let h=Array(P).fill(zero); h[0]=one;
for(let root of roots)for(let j=1;j<P;j++)h[j]=plus(h[j],mul(root,h[j-1]));
let v=[zero,zero,...h.map(a=>mul(a,pref))];
let powers=Array(9).fill(one),w=[zero],b=[zero];
for(let j=1;j<=P+1;j++){
powers=powers.map((r,i)=>mul(r,[...poles,...roots][i])); 
w[j]=plus(sc(v[j],j),sum(Array.from({length:j-2},(_,i)=>mul(v[i+2],w[j-i-2]))));
b[j]=sub(sub(sum(powers.slice(0,6)),sum(powers.slice(6))),w[j]);
}
let fail=[];
for(let j=2;j<=P;j++){
let p=BigInt(j),l=p*p*b[j-1][0]*b[j+1][0],r=(p*p-1n)*b[j][1]**2n;
if(b[j-1][0]<=0n||b[j][0]<=0n||b[j+1][0]<=0n||l<=r)fail.push(j);
} return fail;
}

let leaves=0,max=0;
const bis=a=>{const h=(a[0]+a[1])/2n;return [[a[0],h],[h,a[1]]]};
function tree(X,Y,d,edge){
 let f=cert(X,Y,23);
 if(!f.length){leaves++;if(d>max)max=d;return;}
 if(d>=30)throw Error(f);
 if(edge||d%2===0)for(let x of bis(X))tree(x,Y,d+1,edge);
 else for(let y of bis(Y))tree(X,y,d+1,edge);
}
tree(range(zero,frac(1n,26n)),range(zero,frac(1n,4n)),0,false);
console.log(leaves,max); // 22115,18
leaves=0;max=0;
tree(range(zero,frac(1n,26n)),frac(1n,3n),0,true);
console.log(leaves,max); // 2,1

