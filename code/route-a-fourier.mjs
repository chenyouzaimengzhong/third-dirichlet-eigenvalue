// node route-a-fourier.mjs 224 [or 288]. No floating transcendental evaluations.
import assert from 'node:assert/strict';
import {bits,U,pt,rat,zero,one,add,neg,sub,mul,div,sq,lt,pi,J as bracket,Bessel,modes,inertia}
 from './route-a-capped-spectrum.mjs';
assert(bits>=200 && bits<=320);
const times=(...xs)=>xs.reduce(mul,one);
const over=(x,n)=>mul(x,rat(1,n));

let [jl,ju]=bracket;
for(let j=0;j<80;j++){
 const m=(jl+ju)>>1n,v=Bessel(1,pt(m));
 if(v[0]>0n)jl=m;else{assert(v[1]<0n);ju=m;}
}
const J=[jl,ju];

const V=rat(10049,10000);
function root([a,b]){
 assert(a>=0n&&b<4n*U);
 function lower(x){
  let l=0n,h=2n*U;
  while(h-l>1n){const m=(l+h)>>1n;if(m*m<=x*U)l=m;else h=m;}
  return l;
 }
 return [lower(a),lower(b)+1n];
}
const hypot=(c,d)=>root(add(sq(c),sq(d)));
const fat=(x,e)=>[x[0]-e[1],x[1]+e[1]];
const abs=x=>pt(x[1]>-x[0]?x[1]:-x[0]);
const fact=[1n];
for(let i=1;i<=160;i++)fact.push(fact[i-1]*BigInt(i));
const coef=fact.map((v,i)=>rat((i&2)?-1:1,v));
// Taylor through degrees 80 and 81, |argument|<=2.
const err=rat(2n**81n,fact[81]);
function cs(x){
 lt(abs(x),rat(2));
 const z=sq(x);
 let c=coef[80],s=coef[81];
 for(let i=78;i>=0;i-=2){
  c=add(coef[i],mul(z,c));s=add(coef[i+1],mul(z,s));
 }
 return [fat(c,err),fat(mul(x,s),err)];
}
const rot=([c,s])=>[neg(s),c];
function harmonics([a,b],n){
 const C=[one,a],S=[zero,b];
 for(let i=1;i<n;i++){
  C.push(sub(mul(C[i],a),mul(S[i],b)));
  S.push(add(mul(C[i],b),mul(S[i],a)));
 }
 return [C,S];
}
const table=new Map();
function grid(M){
 if(!table.has(M)){
  let q=M/4;
  assert(Number.isInteger(q));
  const base=Array.from({length:q},(_,i)=>cs(mul(pi,rat(2*i,M))));
  const data=[];
  for(let j=0;j<4;j++)for(let i=0;i<q;i++){
   data.push(harmonics(base[i],6));base[i]=rot(base[i]);
  }
  table.set(M,data);
 }
 return table.get(M);
}
// Radius = a + b cos 2t + terms (cos,sin) for 3,...,d.
// h bounds the sum of amplitudes above order 2.
function shape(a,b,pairs,limit){
 const h=pairs.reduce((v,[c,s])=>add(v,hypot(c,s)),zero);
 lt(add(b,h),a);
 const d=2+pairs.length,order=limit>48?224:144,M=(order+4)*(d+1);
 const lx=mul(rat(2),add(add(a,b),h)),ly=mul(rat(2),add(sub(a,b),h));
 lt(mul(rat(5),b),a);lt(zero,b);lt(zero,ly);
 const aspect=sq(div(lx,ly)),scale=sq(div(pi,lx));
 const freq=(m,n)=>add(rat(m*m),mul(aspect,rat(n*n)));
 let D=add(a,mul(rat(3),b)),area=add(sq(a),over(sq(b),2));
 for(const [j,[c,s]] of pairs.entries()){
  area=add(area,over(add(sq(c),sq(s)),2));
  D=add(D,mul(rat(4+j),hypot(c,s)));
 }
 if(limit===30)lt(mul(rat(7),scale),J);
 const cut=K=>modes(K).map(([m,n])=>[m,n,freq(m,n)]).filter(([,,z])=>{
   if(z[1]<BigInt(K)*U)return true;
   assert(z[0]>=BigInt(K)*U);return false;
 });
 const rows=cut(limit);
 const P=2*Math.max(...rows.map(x=>x[0])),Q=2*Math.max(...rows.map(x=>x[1]));
 const I=Array.from({length:P+1},()=>Array(Q+1).fill(zero));
 const fx=div(pi,lx),fy=div(pi,ly);
 for(const [C,S] of grid(M)){
  let r=add(a,mul(b,C[2])),dr=times(rat(-2),b,S[2]);
  for(let i=3;i<=d;i++){
   const [c,s]=pairs[i-3];
   r=add(r,add(mul(c,C[i]),mul(s,S[i])));
   dr=add(dr,mul(rat(i),sub(mul(s,C[i]),mul(c,S[i]))));
  }
  const x=mul(r,C[1]),y=mul(r,S[1]),dx=sub(mul(dr,C[1]),y),dy=add(mul(dr,S[1]),x);
  const [,sx]=harmonics(rot(cs(mul(fx,x))),P);
  const [cy,sy]=harmonics(rot(cs(mul(fy,y))),Q);
  for(let v=1;v<=Q;v++)I[0][v]=sub(I[0][v],mul(dx,sy[v]));
  for(let u=1;u<=P;u++){
   const t=mul(dy,sx[u]);
   for(let v=0;v<=Q;v++)I[u][v]=add(I[u][v],mul(t,cy[v]));
  }
 }
 // Taylor polynomial of degree order in the combined phase after removing the constant.
 assert(M>(order+1)*(d+1));
 const T=mul(pi,rat(P+Q,2));
 let tail=one;
 // Do not round 1/(order+1)! to a fixed-point unit before multiplying.
 for(let j=1;j<=order+1;j++)tail=div(mul(tail,T),rat(j));
 const E=times(rat(2),D,tail);
 for(let u=0;u<=P;u++)for(let v=0;v<=Q;v++){
  if(!u&&!v){I[0][0]=div(mul(pi,area),mul(lx,ly));continue;}
  const mean=fat(over(I[u][v],M),E);
  I[u][v]=div(mul(rat(2),mean),mul(rat(u||v),u?ly:lx));
 }
 const nodes=new Map(),moment=(u,v)=>I[u][v];
 function BH([m,n,z],[u,v,w]){
  const key=((m*100+n)*100+u)*100+v;
  if(nodes.has(key))return nodes.get(key);
  const A=moment(Math.abs(m-u),Math.abs(n-v)),B=moment(m+u,Math.abs(n-v));
  const C=moment(Math.abs(m-u),n+v),D=moment(m+u,n+v);
  const mass=sub(add(A,D),add(B,C));
  const energy=add(mul(rat(m*u),sub(add(A,B),add(C,D))),times(aspect,rat(n*v),sub(add(A,C),add(B,D))));
  const val=[mass,div(mul(J,energy),times(scale,z,w))];
  nodes.set(key,val);return val;
 }

 return function(K,shift=zero){
  assert(K<=limit);
  lt(J,mul(rat(K),scale));
  const basis=cut(K),n=basis.length;
  const A=basis.map(([,,z])=>sub(div(sub(rat(K),div(J,scale)),sub(rat(K),z)),shift));
  const p=19,q=20;
  const M=Array.from({length:2*n},(_,i)=>Array.from({length:i+1},(_,j)=>{
    const [B,H]=BH(basis[i%n],basis[j%n]);
    if(i<n)return neg(add(mul(rat(p),B),mul(rat(q-p),H)));
    if(j<n)return mul(rat(p),B);
    return mul(rat(p),sub(i===j?mul(rat(q-p,q),A[i-n]):zero,B));
  }));
  return {K,n,count:inertia(M)-n};
 };
}

function hard(mask){
 const b=rat(60,1000),c=rat(25,1000);
 const t=[12,16,6,8,16,12].map((v,i)=>rat(mask&(1<<i)?-v:v,10000));
 const pairs=[[c,c],[t[0],t[1]],[t[2],t[3]],[t[4],t[5]]];
 const a=root(sub(V,over(pairs.flat().reduce((z,w)=>add(z,sq(w)),sq(b)),2)));
 return shape(a,b,pairs,30);
}
const hardest=hard(60);
for(let K=8;K<=30;K++){
 const h=hardest(K);assert.equal(h.count,K<29?3:2);
 if(K>=28)console.log('mask 60',h);
}
for(const [K,l] of [[28,-603],[29,904],[30,2239]]){
 assert.equal(hardest(K,rat(l,1000000)).count,2);
 assert.equal(hardest(K,rat(l+1,1000000)).count,3);
}
assert.equal(hard(62)(30,rat(2249,1000000)).count,2);
console.log('Shifted inertia checks passed');
function cover(phase){
 const K=phase?48:40;
 const stats={K,tried:0,leaves:0,depth:0,byN:{}};
 const unit=2**22, R=x=>{assert(Number.isSafeInteger(x));return rat(x,1000*unit);};
 function visit(box,depth){
  assert(depth<=20);
  const [l,r,i,j,k,m]=box;
  const low=R(l),b=R((l+r)/2),c=R((i+j)/2),s=R((k+m)/2);
  const a=root(sub(V,over(add(sq(low),add(sq(R(i)),sq(R(k)))),2)));
  const delta=phase?rat(5,1000):add(rat(10,1000),over(sub(R(r),rat(60,1000)),2));
  const A=add(add(a,delta),add(R((r-l)/2),hypot(R((j-i)/2),R((m-k)/2))));
  const {count,n}=shape(A,b,phase?[[c,s]]:[],K)(K);
  stats.tried++;
  if(count<3){
   assert.equal(count,2);
   stats.leaves++;
   stats.depth=Math.max(stats.depth,depth);
   stats.byN[n]=(stats.byN[n]||0)+1;
   if(process.argv.includes('--leaves'))console.log(K,box.map(x=>x/unit),n,count);
   return;
  }
  const widths=[r-l,j-i,m-k],ix=2*widths.indexOf(Math.max(...widths));
  const left=box.slice(),right=box.slice();
  left[ix+1]=right[ix]=(box[ix]+box[ix+1])/2;
  visit(left,depth+1);visit(right,depth+1);
 }
 visit([60,160,0,phase?25:0,0,phase?25:0].map(x=>x*unit),0);
 assert.equal(stats.tried,2*stats.leaves-1);
 assert.equal(stats.leaves,phase?62:21);
 console.log(stats);
}
// Keep all harmonics of mask 60. Independent perturbations have total amplitude <=.001.
function tube(){
 const unit=2**22,R=x=>{assert(Number.isSafeInteger(x));return rat(x,1000*unit);};
 const amp=add(hypot(rat(25,1000),rat(25,1000)),rat(5,1000));
 const norm=root(rat(1259,1000000)),eps=rat(1,1000);
 const K=80,stats={K,tried:0,leaves:0,depth:0,byN:{}};
 function visit(l,r,i,j,depth){
  assert(depth<=20);
  const b=R((l+r)/2),g=R((i+j)/2);
  const low=sub(mul(R(i),norm),eps);lt(zero,low);
  const a=root(sub(V,over(add(sq(R(l)),sq(low)),2)));
  const A=add(add(a,eps),add(R((r-l)/2),mul(amp,R((j-i)/2))));
  const pairs=[[250,250],[12,16],[-6,-8],[-16,-12]].map(pair=>pair.map(v=>mul(g,rat(v,10000))));
  const {count,n}=shape(A,b,pairs,K)(K);
  stats.tried++;
  if(count<3){
   assert.equal(count,2);
   stats.leaves++;stats.depth=Math.max(stats.depth,depth);
   stats.byN[n]=(stats.byN[n]||0)+1;
   if(process.argv.includes('--leaves'))console.log(K,[l,r,i,j].map(x=>x/unit),n,count);
   return;
  }
  if(25*(r-l)>=j-i){
   visit(l,(l+r)/2,i,j,depth+1);visit((l+r)/2,r,i,j,depth+1);
  }else{
   visit(l,r,i,(i+j)/2,depth+1);visit(l,r,(i+j)/2,j,depth+1);
  }
 }
 visit(60*unit,160*unit,1000*unit,2000*unit,0);
 assert.equal(stats.tried,2*stats.leaves-1);
 assert.equal(stats.leaves,25);
 console.log(stats);
}
tube();
cover(false);
cover(true);
console.log('Fourier enclosures PASS',bits);
