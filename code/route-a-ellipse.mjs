// Angular support and gradient projection tests for smooth perforated ellipses.
// node route-a-ellipse.mjs 224    (or 288); all sign decisions use directed intervals.
import assert from 'node:assert/strict';
import {bits,U,pt,rat,zero,one,add,neg,sub,mul,div,sq,lt,pi,J as bracket,Bessel,modes,inertia}
 from './route-a-capped-spectrum.mjs';
assert(bits>=200 && bits<=320);
const k=x=>rat(x,1000), times=(...xs)=>xs.reduce(mul,one);
const over=(x,n)=>mul(x,rat(1,n));

let [jl,ju]=bracket;
for(let j=0;j<80;j++){
 const m=(jl+ju)>>1n,v=Bessel(1,pt(m));
 if(v[0]>0n)jl=m;else{assert(v[1]<0n);ju=m;}
}
const J=[jl,ju];
const J0=sq(Bessel(0,J)),gamma=rat(11,26);
const addInt=(x,n)=>add(x,rat(n));
const qR=r=>mul(J,sub(sq(r),one));
const bound=r=>div(qR(r),sub(one,over(qR(r),11)));
// Whole range of offsets, radii and axes. Upper bounds for M, K, local Green.
function screen(){
 lt(mul(rat(2),J0),one);
 lt(div(times(gamma,J),mul(rat(2),J0)),mul(bound(k(1060)),div(sq(k(1060)),sub(sq(k(1060)),one))));
 // |J_1|^2 via F_1 on each squared-argument interval
 for(let i=0;i<1500;i++){
  const z=[rat(i,100)[0],rat(i+1,100)[1]];
  lt(mul(over(z,4),sq(Bessel(1,z))),sq(k(590)));
 }
 const peak=div(mul(rat(2),sq(k(590))),J0);
 // A(v)/v decreases. exp(3)<4/.15 and exp(2)<4/.43 via e<11/4.
 lt(sub(one,div(one,sq(k(1080)))),k(150));
 lt(sub(one,div(one,add(one,div(rat(11),J)))),k(430));
 lt(times(k(150),rat(11**3,4**3)),rat(4));
 lt(times(k(430),rat(11**2,4**2)),rat(4));
 lt(mul(gamma,peak),bound(k(1060)));
 lt(mul(gamma,peak),mul(rat(3,4),bound(k(1080))));
 // Full annulus bound for M. For R>=1.18 the 11M test is automatic.
 lt(rat(11),bound(k(1180)));
 const n=2000;
 const tails=Array(n+1);tails[n]=zero;
 for(let i=n-1;i>=0;i--){
  const s=rat(i,n),r=rat(i+1,n);
  const f=Bessel(1,mul(J,sq(s)));lt(zero,f);
  tails[i]=add(tails[i+1],div(times(J,r,r,r,sq(f)),mul(rat(2*n),J0)));
 }
 for(let u=1060;u<1180;u++){
  const low=sub(div(rat(2),sq(k(u+1))),one);
  const i=Number(low[0]*BigInt(n)/U);assert(i>=0);
  lt(mul(rat(11),add(tails[i],mul(peak,rat(49,10000)))),bound(k(u)));
 }
 console.log('Uniform K, M and Green tests do not exclude: PASS');
 // Width, moments and the cubic cap bound.
 lt(k(862),div(one,k(1160)));lt(mul(rat(49,10000),k(700)),k(4));
 lt(sq(k(690)),times(div(rat(4),sq(pi)),div(one,sq(k(1160))),sub(div(rat(2),k(1160)),div(k(150),sq(k(1160))))));
 lt(div(rat(4),rat(60)),mul(sq(k(690)),k(150)));
 lt(div(mul(rat(4),k(150)),sq(k(690))),sq(k(1130)));
 lt(div(rat(4),rat(60)),sq(k(259)));
 // sinh(1.13)/1.13 upper bound (terms from index 2 have successive ratio < .04)
 lt(add(add(one,over(sq(k(1130)),6)),times(sq(sq(k(1130))),rat(25,24*120))),k(1230));
 lt(times(k(259),k(150),k(2230)),k(87));
 lt(k(490),div(k(858),add(k(858),k(866))));
 lt(k(110),div(mul(k(490),add(rat(1,4),div(k(89),sq(k(1160))))),add(add(rat(1,4),div(k(89),sq(k(1160)))),k(1010))));
 lt(times(rat(49,10000),sq(k(700))),k(3));
 lt(add(times(rat(49,10000),k(700),sq(k(700))),mul(times(rat(3),k(4)),k(350))),k(6));
 lt(k(10),times(rat(2),k(460),k(54),k(230)));
 lt(sq(k(230)),k(54));
 console.log('Width and centroid bounds: PASS');
}

screen();
function alternating(z,cosine=false){
 // F_1(z) or cos(sqrt(z)), z>=0.
 let S=one,t=one;
 for(let j=1;j<=256;j++){
  const d=BigInt(cosine?(2*j)*(2*j-1):4*j*(j+1));
  const [a,b]=mul(t,z);
  t=[-((b+(b>0n?d-1n:0n))/d),(-a+(a<0n?d-1n:0n))/d];
  let prev=S;S=add(S,t);
  if(d*U>z[1]&&t[0]>=-1n&&t[1]<=1n)return j%2?[S[0],prev[1]]:[prev[0],S[1]];
 }
 throw Error('unresolved alternating series');
}
const phase=i=>[one,zero,neg(one),zero][i%4];
function ellipse(a,b,r,d,lx=rat(5,2),ly=rat(5,2)){
 assert(lx[1]>=2n*a[0]&&ly[1]>=2n*b[0]&&lx[0]>=ly[1]);
 const scale=div(sq(pi),sq(lx)),aspect=sq(div(lx,ly)),areaScale=div(pi,mul(lx,ly));
 const freq=(m,n)=>add(rat(m*m),mul(aspect,rat(n*n)));
 const cos=[],pre=new Map(),nodes=new Map();
 function moment(p,q){
  if(q%2)return zero;
  const key=p*1000+q;assert(q<1000);
  if(pre.has(key))return pre.get(key);
  let x=zero;
  if(p%2===0){
   const z=mul(scale,add(mul(sq(a),rat(p*p)),times(sq(b),aspect,rat(q*q))));
   x=times(a,b,phase(p),alternating(z));
  }
  if(r){
   const h=rat(r*r,1000000);
   if(!cos[p]){
    const len=Number(lx[1]*1000n/U);
    assert(len%2===0&&lx[0]===k(len)[0]&&lx[1]===k(len)[1]);
    const w=(p*(len/2+d))%(len*2);
    cos[p]=alternating(sq(mul(pi,rat(Math.min(w,2*len-w),len))),true);
   }
   x=sub(x,times(h,cos[p],alternating(times(scale,h,freq(p,q)))));
  }
  x=times(areaScale,phase(q),x);pre.set(key,x);return x;
 }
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
 // The leading three rows cannot reject with <=8 modes at ANY mixture.
 if(r===70&&d===700&&a[0]===k(1060)[0]&&lx[0]===k(2120)[0]&&ly[0]===k(1900)[0]){
  const rows=modes(20).map(([m,n])=>[m,n,freq(m,n)])
     .sort((x,y)=>x[2][0]<y[2][0]?-1:1);
  for(let i=1;i<rows.length;i++)lt(rows[i-1][2],rows[i][2]);
  assert.deepEqual(rows.slice(0,3).map(x=>x[1]),[1,1,2]);
  lt(mul(scale,rows[2][2]),J);lt(J,mul(scale,rows[3][2]));
  const end=rows[8][2];
  lt(end,rat(20));
  for(const [e,indices] of [[0,[0,1]],[1,[2]]]){
   const r=indices.length;
   const C=indices.map((i,s)=>indices.slice(0,s+1).map(j=>{
    const val=BH(rows[i],rows[j])[e];
    return i===j?sub(val,div(sub(end,div(J,scale)),sub(end,rows[i][2]))):val;
   }));
   assert.equal(inertia(C),0);
   // Positive block with top 8x8 opposite Gram, Schur complement
   // Z_II - (Z other^(-1) Z)_II.
   const Z=Array.from({length:8+r},(_,i)=>Array.from({length:i+1},(_,j)=>{
    if(i<8)return BH(rows[i],rows[j])[1-e];
    return BH(rows[indices[i-8]],rows[j<8?j:indices[j-8]])[e];
   }));
   assert.equal(inertia(Z),0);
  }
  console.log('All mixtures with <= 8 retained rectangular modes: cannot exclude');
 }
 return function(K,p=1,q=4){
  const modesK=modes(K).map(([m,n])=>[m,n,freq(m,n)]).filter(([,,z])=>{
   if(z[1]<BigInt(K)*U)return true;
   assert(z[0]>=BigInt(K)*U);return false;
  }),n=modesK.length;
  lt(J,mul(rat(K),scale));
  let count=0;
  for(let g=0;g<(r?2:4);g++){
   const rows=modesK.filter(([m,n])=>((n%2)+(r?0:2*(m%2)))===g),s=rows.length;
   const A=rows.map(([,,z])=>div(sub(rat(K),div(J,scale)),sub(rat(K),z)));
   const M=Array.from({length:p?2*s:s},(_,i)=>Array.from({length:i+1},(_,j)=>{
    const [B,H]=BH(rows[i%s],rows[j%s]);
    if(!p)return i===j?sub(A[i],B):neg(B);
    if(i<s)return neg(add(mul(rat(p),B),mul(rat(q-p),H)));
    if(j<s)return mul(rat(p),B);
    return mul(rat(p),sub(i===j?mul(rat(q-p,q),A[i-s]):zero,B));
   }));
   try{ count+=inertia(M)-(p?s:0); }catch(e){console.error({K,p,q,g,s});throw e;}
  }
  return {K,n,count};
 }
}
const shape=(a,r,d,x=2500,y=2500)=>ellipse(k(a),div(add(one,sq(k(r))),k(a)),r,d,k(x),k(y));
const hard=shape(1060,70,700);

function check(label,A,K,p,q,excluded){
 const row=A(K,p,q);
 console.log(label,{...row,p,q});
 assert.equal(row.count<3,excluded);
 return row.n;
}
// Uniqueness of the hardest sample on the declared 8*4*5 grid.
// Each competitor already passes at K=88. No monotonicity assumption.
let competitors=0;
for(const a of [1060,1061,1065,1070,1080,1100,1120,1140])
 for(const r of [10,30,50,70])
  for(const d of [200,350,500,650,700]){
    if(a===1060&&r===70&&d===700)continue;
    assert(shape(a,r,d)(88).count<3);competitors++;
  }
assert.equal(competitors,159);console.log('K=88 other samples excluded',competitors);
for(let K=10;K<=88;K++)assert(hard(K).count>=3);
check('square joint',hard,88,1,4,false);
check('square joint',hard,89,1,4,true);
check('square mass',hard,178,0,1,false);
check('square mass',hard,179,0,1,true);
const rect=shape(1060,70,700,2120,1900);
for(let K=7;K<=19;K++)assert(rect(K,19,20).count>=3);
for(let K=7;K<=36;K++)assert(rect(K).count>=3);
for(const [K,p,q,excluded] of [[19,19,20,false],[20,19,20,true],[36,1,4,false],[37,1,4,true],[108,0,1,false],[109,0,1,true]])
 check("rect",rect,K,p,q,excluded);
// Continuous family: enclosure axes (hi, 1.0049/lo), no hole used.
const endpoints=[1060,1061,1064,1072,1090,1140,1160];
for(let i=1;i<endpoints.length;i++){
 const a=k(endpoints[i]),b=div(rat(10049,10000),k(endpoints[i-1]));
 const full=ellipse(a,b,0,0,mul(rat(2),a),mul(rat(2),b));
 assert(check("envelope "+endpoints[i-1]+".."+endpoints[i],full,20,19,20,true)<=9);
}
// Larger axes via enclosing rectangle.
const z=sq(k(1160)),V=rat(10049,10000);
lt(V,mul(rat(2),z));
lt(J,div(mul(rat(6),sq(pi)),mul(rat(4),V)));
lt(J,times(rat(1,4),sq(pi),add(div(one,z),div(mul(rat(4),z),sq(V)))));
console.log('Continuous family PASS',bits);
