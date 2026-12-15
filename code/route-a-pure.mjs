// Regular Helmholtz waves in character 1. Integer intervals, no floating sign decisions.
import {readFileSync,writeFileSync} from 'node:fs';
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


const abs=x=>pt(x[1]>-x[0]?x[1]:-x[0]);
const sum=xs=>xs.reduce(add,zero);
function dec(x){
 const [m,e='0']=x.split('e'), [i,f='']=m.split('.'),power=f.length-Number(e);
 const a=BigInt(i+f);
 return power>=0?rat(a,10n**BigInt(power)):rat(a*10n**BigInt(-power));
}
function fmt(x,p=18,upper=false){
 const t=x*10n**BigInt(p), r=t/U+((upper?t>0n:t<0n)&&t%U!==0n?(upper?1n:-1n):0n);
 const s=(r<0n?-r:r).toString().padStart(p+1,'0');
 return (r<0n?'-':'')+s.slice(0,-p)+'.'+s.slice(-p);
}
const ends=(x,p=18)=>[fmt(x[0],p),fmt(x[1],p,true)];
const vol=e=>add(one,over(sq(e),2));
const h=rat(1,10000);
function C(n){
 const f=m=>Bessel(m,J);
 const fp=m=>sub(mul(rat(m),f(m)),div(mul(J,f(m+1)),rat(2*(m+1))));
 const B=fp(1),modes=[n-1,n+1];
 const D=m=>div(fp(m),f(m));
 const d=over(add(one,sum(modes.map(D))),2);
 lt(zero,d);
 const terms=[[1,0,one]];
 for(const m of modes){
  const u=div(neg(B),mul(rat(2),f(m)));
  const v=div(sub(over(B,8),over(mul(u,fp(m)),2)),f(m+n));
  terms.push([m,1,u],[m+n,2,v]);
 }
 // At e=h, positive majorant for degrees >=3. Terms beyond j=26 kept in full.
 let rem=zero;
 for(const [m,k,b] of terms){
  let t=mul(abs(b),[one,h,sq(h)][k]),z=one;
  const y=add(one,mul(d,sq(h)));
  for(let i=0;i<m;i++)z=mul(z,add(one,h));
  const q=mul(y,sq(add(one,h)));
  for(let j=0;j<=26;j++){
   const p=m+2*j;
   let low=one;
   if(k<=1)low=add(low,mul(rat(p),h));
   if(k===0)low=add(low,mul(add(rat(p*(p-1)/2),mul(rat(j),d)),sq(h)));
   rem=add(rem,mul(t,sub(z,low)));
   z=mul(z,q);t=div(mul(t,J),rat(4*(j+1)*(m+j+1)));
  }
  lt(mul(J,q),rat(2*28*(m+28)));
  rem=add(rem,times(rat(2),t,z));
 }
 const L=div(rem,times(h,h,h));
 const c=add(d,rat(1,2));
 console.log('Taylor',n,ends(c,10),ends(L,4));
 return {c,L,d};
}

// Validate all computed trial functions at the exact decimal inputs.
const source=JSON.parse(readFileSync(new URL('./route-a-pure-input.json',import.meta.url)));
const lines=['n,epsilon,V_lower,V_upper,C_lower,C_upper,RA20_lower,RA20_upper,trace_bound,trial_V'];
const thresholds=[1000,1178,1179,2000,10000,100000,200000,500000,1000000,2000000,3000000,4000000,5000000,6000000];
assert.equal(source.length,56);
function verify(row){
 const {n,a,cap}=row,e=rat(a,100000000),mu=dec(row.mu),b=row.b.map(dec),p=(b.length-1)/2;
 assert(Number.isInteger(p));assert.deepEqual(b[p],one);
 lt(zero,mu);lt(mu,rat(18));lt(e,rat(61,1000));
 // Fourier coefficients of (1+e cos t)^d for all powers needed, stored for nonnegative frequencies.
 const powers=[[one]],N=26,rad=add(one,e),rmax=[one];
 for(let i=1;i<=n*p+1+2*(N+1);i++){
  const v=powers[i-1];
  powers.push(Array.from({length:i+1},(_,j)=>add(v[j]??zero,mul(over(e,2),add(v[Math.abs(j-1)]??zero,v[j+1]??zero)))));
  rmax.push(mul(rmax[i-1],rad));
 }
 const size=p+n*p+1+2*N,F=Array(2*size+1).fill(zero);
 let rem=zero;
 for(let l=-p;l<=p;l++){
  const m=Math.abs(1+n*l);
  let t=b[l+p];
  for(let j=0;j<=N;j++){
   const v=powers[m+2*j];
   for(let k=0;k<v.length;k++){
    const delta=mul(t,v[k]);
    F[size+l+k]=add(F[size+l+k],delta);
    if(k)F[size+l-k]=add(F[size+l-k],delta);
   }
   t=div(mul(t,neg(mu)),rat(4*(j+1)*(j+1+m)));
  }
  lt(mul(mu,sq(rad)),rat(2*(N+2)*(N+2+m)));
  rem=add(rem,times(rat(2),abs(t),rmax[m+2*(N+1)]));
 }
 const delta=add(rem,sum(F.map(abs)));
 lt(delta,rat(1,1000000));
 const rel=mul(rat(16),delta);
 const center=div(mul(mu,vol(e)),J);
 const range=mul(center,add(one,[-rel[1],rel[1]]));
 lt(one,range);
 const coeff=div(sub(range,one),sq(e));
 lines.push([n,'0.'+String(a).padStart(8,'0'),...ends(range),...ends(coeff,10),
    '0.'+String(cap-1).padStart(7,'0'),'0.'+String(cap+1).padStart(7,'0'),
    fmt(delta[1],21,true),fmt(center[0],18)].join(','));
}
// F_2 > 0 to 26 is checked in the imported module.
lt(times(rat(19),sq(rat(106,100))),rat(26));
lt(mul(pi,vol(rat(6,100))),rat(4));
lt(sq(rat(13,100)),times(pi,sq(rat(7,16)),rat(1,32)));
lt(div(rat(2),sub(rat(13,100),rat(2,1000000))),rat(16));
for(let n=3;n<=6;n++){
 const {c,L,d}=C(n);
 lt(c,rat(6));lt(rat(115,100),c);lt(L,rat(281));
 if(n===3)lt(L,rat(134));
 lt(times(L,h,h,h),rat(1,1000000));
 lt(times(J,add(one,mul(d,sq(h)))),rat(18));
 const margin=sub(c,times(rat(16),L,h,vol(h),add(one,mul(d,sq(h)))));
 lt(rat(n===3?93:100,100),margin);
 const rows=source.filter(x=>x.n===n);
 assert.deepEqual(rows.map(x=>x.a),thresholds);
 for(const row of rows)verify(row);
 console.log(lines.at(-1));
}
const left=rat(11780972450n,10n**15n),right=rat(11780972452n,10n**15n),goal=rat(15,1000000);
lt(div(mul(rat(4),left),pi),goal);
lt(goal,div(mul(rat(4),right),mul(pi,vol(right))));
writeFileSync(new URL('./route-a-pure.csv',import.meta.url),lines.join('\n')+'\n');
console.log('Pure modes PASS',bits,lines.length-1);
