// Route A: capped box Laplacian. Every inequality in the tests uses BigInt intervals.
import assert from "node:assert/strict";
const bits=Number(process.argv[2]??144);
assert(Number.isInteger(bits)&&bits>=80&&bits<=512);
const U=1n<<BigInt(bits),pt=x=>[x,x];
const floor=(x,y)=>{ assert(y>0n);return x/y-(x%y<0n?1n:0n); };
const ceil=(x,y)=>-floor(-x,y);
const rat=(p,q=1)=>pt(BigInt(p)*U).map((v,i)=>(i?ceil:floor)(v,BigInt(q)));
const zero=pt(0n),one=pt(U);
const add=([a,b],[c,d])=>[a+c,b+d],neg=([a,b])=>[-b,-a],sub=(x,y)=>add(x,neg(y));
function mul([a,b],[c,d]){
 const p=a*c,q=a*d,r=b*c,s=b*d;
 let l=p,h=p;
 for(const x of [q,r,s]){if(x<l)l=x;if(x>h)h=x;}
 return [l>>BigInt(bits),-((-h)>>BigInt(bits))];
}
function inv([a,b]){
 if(b<0n)return neg(inv([-b,-a]));
 assert(a>0n,'zero in pivot or denominator');
 return [floor(U*U,b),ceil(U*U,a)];
}
const div=(x,y)=>mul(x,inv(y));
function root(x){
 let l=0n,h=4n*U;
 assert(x>=0n&&x<h*h);
 while(h-l>1n){let m=(l+h)/2n;if(m*m<=x)l=m;else h=m;}
 return [l,h];
}
function atanInv(n){
 let s=zero;
 for(let j=0;j<=bits;j++){
  const t=rat(j%2?-1:1,BigInt(2*j+1)*BigInt(n)**BigInt(2*j+1));
  const next=add(s,t);
  if(t[0]>=-1n&&t[1]<=1n)return j%2?[next[0],s[1]]:[s[0],next[1]];
  s=next;
 }
 throw Error("atan did not converge");
}
const pi=sub(mul(rat(16),atanInv(5)),mul(rat(4),atanInv(239)));
const sineUnit=div(root(3n*U*U),mul(rat(2),pi));
const unit=mul(rat(4,9),mul(pi,pi)); // Lambda_mn = unit*(m^2+n^2)
const targets=[rat(18169,1000),rat(46125,1000)];
// Alternating upper bound for n! (2/sqrt(z))^n J_n(sqrt(z)).
for(const [n,z] of [[0,rat(57833,10000)],[1,rat(14681971,1000000)]]){
 let t=one,S=one;
 for(let j=1;j<=20;j++){t=mul(t,mul(z,rat(-1,4*j*(n+j))));S=add(S,t);}
 assert(S[1]<0n&&mul(pi,z)[1]<targets[n][0]);
}
function* select(start=0,cells=[]){
 if(cells.length===4){yield cells;return;}
 for(let i=start;i<=9-(4-cells.length);i++)
  yield* select(i+1,[...cells,[i%3,Math.floor(i/3)]]);
}
function key(cells){
 const keys=[];
 for(const d of [0,1])for(const a of [-1,1])for(const b of [-1,1]){
  const s=cells.map(v=>[v[d]*a,v[1-d]*b]);
  const l=Math.min(...s.map(x=>x[0])),h=Math.min(...s.map(x=>x[1]));
  keys.push(s.map(([x,y])=>3*(x-l)+y-h).sort().join(""));
 }
 return keys.sort()[0];
}
const counts=new Map();
for(const c of select())counts.set(key(c),(counts.get(key(c))??0)+1);
assert.equal(counts.size,20);assert.equal([...counts.values()].reduce((a,b)=>a+b),126);
// Integrate cos(n*pi*t) for t in [0,j/3].
function primitive(n,j){
 n=Math.abs(n);
 if(!n)return rat(j,3);
 return mul(sineUnit,rat([0,1,1,0,-1,-1][(n*j)%6],n));
}
function seg(a,b,j){
 const part=n=>sub(primitive(n,j+1),primitive(n,j));
 return sub(part(a-b),part(a+b));
}
function modes(K){
 const basis=[];
 for(let x=1;x*x<K;x++)for(let y=1;x*x+y*y<K;y++)basis.push([x,y,x*x+y*y]);
 return basis.sort((a,b)=>a[2]-b[2]||a[0]-b[0]);
}
function inertia(A){
 let negCount=0;
 for(let j=0;j<A.length;j++){
  const pivot=A[j][j],recip=inv(pivot);
  if(pivot[1]<0n)negCount++;
  for(let r=j+1;r<A.length;r++){
   const factor=mul(A[r][j],recip);
   for(let c=j+1;c<=r;c++)A[r][c]=sub(A[r][c],mul(factor,A[c][j]));
  }
 }
 return negCount;
}
function run(K,index,deltaMillionths,expected){
 const basis=modes(K);
 const t=div(targets[(index-1)/2],unit);
 // Bound B_Omega-B_S by delta*(16/9)*sum((K-n)/n)*diag(n/(K-n)).
 const error=mul(rat(16*deltaMillionths,9000000),basis.reduce((s,[,,n])=>add(s,rat(K-n,n)),zero));
 const diag=basis.map(([,,n])=>div(sub(sub(rat(K),t),mul(rat(n),error)),rat(K-n)));
 const bands=[0,1,2].map(j=>basis.map(([a,b],r)=>basis.slice(0,r+1).map(([c,d])=>[seg(a,c,j),seg(b,d,j)])));
 const miss=[];let passed=0;
 for(const [name,count] of counts){
  const cells=[...name].map(x=>[Math.floor(Number(x)/3),Number(x)%3]);
  const A=basis.map((_,r)=>basis.slice(0,r+1).map((_,c)=>{
   let v=r===c?diag[r]:zero;
   for(const [x,y] of cells)v=sub(v,mul(bands[x][r][c][0],bands[y][r][c][1]));
   return v;
  }));
  const bad=inertia(A);
  if(bad>=index)miss.push(name);else passed+=count;
 }
 console.log({index,K,N:basis.length,deltaMillionths,passed,miss});
 assert.deepEqual(miss,expected);
}
console.log('Fixed-point bits',bits,'| square key 0134');
for(const [index,below,above,d] of [[1,49,64,30],[3,81,100,10]]){
 run(below,index,0,['0134']);
 run(above,index,0,[]);
 run(above,index,d,[]);
}
console.log("Capped spectrum: PASS");

// An unrestricted common-support test in (0,3/2)^2, area budget 1.
const sq=x=>mul(x,x),lt=(x,y)=>assert(x[1]<y[0],`${x[1]} !< ${y[0]}`);
const tau=sub(one,div(targets[1],mul(unit,rat(49))));
const pair=rat(44,49);
const individual=mul(pair,sq(add(rat(2,3),sineUnit)));
const mixedExtra=mul(rat(5,9),sub(rat(13,18),rat(4,9)));
lt(rat(7854,10000),tau);lt(tau,rat(7855,10000));lt(rat(797,1000),individual);
lt(mixedExtra,sq(sub(div(rat(752,1000),pair),rat(4,9))));
console.log("Shared support: coordinate tests > .797, mixed upper < .752, threshold in (.7854,.7855)");
// F_n(z)=n! (2/sqrt(z))^n J_n(sqrt(z)), odd and even sums.
function Bessel(n,z){
 let t=one,S=one,lower;
 for(let j=1;j<=24;j++){
  t=mul(t,mul(z,rat(-1,4*j*(n+j))));S=add(S,t);
  if(j===23)lower=S[0];
 }
 return [lower,S[1]];
}
for(let i=0;i<2600;i++)lt(zero,Bessel(2,[rat(i,100)[0],rat(i+1,100)[1]]));
const J=[rat(14681970,1000000)[0],rat(14681971,1000000)[1]];
lt(zero,Bessel(1,pt(J[0])));lt(Bessel(1,pt(J[1])),zero);
lt(rat(-41,100),Bessel(0,J));lt(Bessel(0,J),rat(-39,100));
lt(zero,Bessel(0,rat(5)));lt(Bessel(0,rat(6)),zero);
lt(Bessel(0,rat(26)),zero);
lt(rat(39,100),mul(rat(11,10),Bessel(1,rat(6))));
lt(sq(rat(22,10)),rat(5));
lt(div(one,sq(rat(39,100))),rat(7));
lt(div(rat(15),mul(rat(8),sq(rat(39,100)))),rat(13));
// Obstruction for the unaugmented capped operator.
const h=rat(81,10000000),L=rat(15000),d=rat(175,100000);
const hole=mul(rat(13),sq(h));
lt(add(rat(12),mul(mul(rat(14),L),h)),mul(J,sub(one,mul(rat(7),h))));
lt(mul(rat(3),L),sq(rat(213)));
lt(mul(rat(214),mul(rat(2,3),d)),rat(1,4));
const den=add(div(rat(2),d),div(mul(rat(2,3),d),sq(sub(one,d))));
const saving=div(mul(rat(1,3),J),den);
lt(rat(427,100000),saving);
lt(L,sq(rat(123)));
const r2=mul(rat(30),add(one,mul(rat(4,3),rat(123))));
const slack=sub(rat(419,100000),mul(L,hole));
lt(zero,slack);lt(mul(rat(4),mul(r2,hole)),sq(slack));
let count=0;
for(let i=1;i<=800;i++)for(let j=1;j<=800;j++){
 const w=mul(sq(pi),rat(i*i+j*j,400));
 assert(w[1]<L[0]||w[0]>L[1]);
 if(w[1]<L[0])count++;
}
lt(L,mul(sq(pi),rat(800*800,400)));
console.log('Unaugmented cap, L=15000: saving > .00427, deletion cost < .00419, modes',count);
// Complementary spectral projection for a central hole.
lt(rat(98,100),sub(one,rat(3*15,8*400)));
const gamma=div(sq(rat(98,100)),mul(rat(2),sq(rat(41,100))));
lt(rat(119,100),mul(sub(one,rat(15,26)),gamma));
lt(rat(118,100),div(rat(119,100),add(one,mul(rat(119,40000),rat(15,11)))));
lt(mul(rat(11,10),add(one,mul(rat(11,10),h))),rat(118,100));
console.log("Central hole projection: PASS");
export {bits,U,pt,rat,zero,one,add,neg,sub,mul,div,sq,lt,pi,J,Bessel,modes,inertia};
