// Specialization of route-a-fourier.mjs (RA20) to pure harmonics, fixed K=80.
import {readFileSync} from 'node:fs';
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
function shape(d,e){
 const limit=80,a=one,b=zero;
 const pairs=Array.from({length:d-2},(_,i)=>[i===d-3?e:zero,zero]);
 const order=224,M=(order+4)*(d+1);
 const lx=mul(rat(2),add(a,e)),ly=lx;
 const aspect=one,scale=sq(div(pi,lx));
 const freq=(m,n)=>add(rat(m*m),mul(aspect,rat(n*n)));
 let D=add(a,mul(rat(3),b)),area=add(sq(a),over(sq(b),2));
 for(const [j,[c,s]] of pairs.entries()){
  area=add(area,over(add(sq(c),sq(s)),2));
  D=add(D,mul(rat(4+j),c));
 }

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

 return function(V){
  const K=limit, f=div(V,area),mu=mul(J,f);
  assert(K<=limit);
  lt(mu,mul(rat(K),scale));
  const basis=cut(K),n=basis.length;
  const A=basis.map(([,,z])=>div(sub(rat(K),div(mu,scale)),sub(rat(K),z)));
  const p=19,q=20;
  const M=Array.from({length:2*n},(_,i)=>Array.from({length:i+1},(_,j)=>{
    const [B,H]=BH(basis[i%n],basis[j%n]);
    if(i<n)return neg(add(mul(rat(p),B),times(rat(q-p),f,H)));
    if(j<n)return mul(rat(p),B);
    return mul(rat(p),sub(i===j?mul(rat(q-p,q),A[i-n]):zero,B));
  }));
  return {K,n,count:inertia(M)-n};
 };
}


const inputs=JSON.parse(readFileSync(new URL('./route-a-pure-input.json',import.meta.url)));
assert.equal(inputs.length,56);
for(let n=3;n<=6;n++){
 let prev=zero,idx=0;
 for(const row of inputs.filter(x=>x.n===n)){
  const e=rat(row.a,100000000),lo=rat(row.cap-1,10000000),hi=rat(row.cap+1,10000000);
  const check=shape(n,e);
  const L=check(lo),H=check(hi);
  assert(L.count<3&&H.count>=3);lt(hi,one);
  // Compare normalized domains and thresholds on [prev,e] in the same square.
  const rho=x=>div(sq(add(one,x)),add(one,over(sq(x),2)));
  lt(prev,e);lt(mul(rho(e),hi),rho(prev));
  prev=e;idx++;
  if(idx===1||idx===14)console.log(n,row.a,row.cap,L,H);
 }
 assert.equal(idx,14);assert.deepEqual(prev,rat(6,100));
}
console.log('RA20 K=80: all 56 brackets and continuous non-exclusion [0,.06] PASS',bits);
