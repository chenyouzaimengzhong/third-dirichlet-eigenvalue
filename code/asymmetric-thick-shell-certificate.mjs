// Directed fixed-point intervals. All analytic bounds and printed decimals use integer arithmetic.
import assert from 'node:assert/strict';
const N = Number(process.argv[2] ?? 1024);
const digits = Number(process.argv[3] ?? 18);
assert(Number.isSafeInteger(N) && N>=64 && N<=65536);
assert(Number.isSafeInteger(digits) && digits>=15 && digits<=40);
const U=10n**BigInt(digits);
const min=(a,b)=>a<b?a:b, max=(a,b)=>a>b?a:b;
function floor(x,y){ assert(y>0n); return x/y-(x<0n && x%y!==0n ? 1n : 0n); }
const ceil=(x,y)=>-floor(-x,y);
const pt=x=>[x,x], rat=(n,d=1)=>[floor(BigInt(n)*U,BigInt(d)),ceil(BigInt(n)*U,BigInt(d))];
const add=([a,b],[c,d])=>[a+c,b+d], sub=([a,b],[c,d])=>[a-d,b-c];
function mul([a,b],[c,d]){
 const p=a*c,q=a*d,r=b*c,s=b*d;
 return [floor(min(min(p,q),min(r,s)),U),ceil(max(max(p,q),max(r,s)),U)];
}
const inv=([a,b])=>{assert(a>0n); return [floor(U*U,b),ceil(U*U,a)];};
const div=(a,b)=>mul(a,inv(b)), sq=a=>mul(a,a);
const one=pt(U),zero=pt(0n),half=rat(1,2);
function rootUp(x){
 assert(x>=0n);
 if(!x)return 0n;
 const t=x*U;
 let b=1n<<BigInt(Math.ceil(t.toString(2).length/2));
 for(;;){const c=(b+t/b)/2n; if(c>=b)return b*b===t?b:b+1n; b=c;}
}
const sqrt=x=>pt(rootUp(x[1])); // upper bound, used only in increasing expressions
function bessel(n,z){
 assert(z[0]>0n && z[1]<15n*U);
 let t=one,s=one,h=rat(n),lo;
 for(let i=1;i<=16;i++){
   t=mul(t,mul(z,rat(-1,4*i*(i+n))));
   s=add(s,t);h=add(h,mul(rat(n+2*i),t));
   if(i===15)lo=[s[0],h[0]];
 }
 return [[lo[0],s[1]],[lo[1],h[1]]];
}
const J=[rat(14681970,1000000)[0],rat(14681971,1000000)[1]];
assert(bessel(1,pt(J[0]))[0][0]>0n && bessel(1,pt(J[1]))[0][1]<0n);
assert(bessel(0,rat(6))[0][1]<0n);
function mu(n,z){
 const [s,h]=bessel(n,z);
 if(!n){assert(s[1]<0n);return div(sub(zero,h),sub(zero,s));}
 return div(h,s);
}
// Each bin bounds f and -df/dy throughout, not just at its endpoints.
function propagate(a2,R2,lambda,beta){
 let W=one,V=beta,L=zero,I=zero,FD,F1,wm=U,wM=U,fm=U,fM=0n,m=100n*U;
 const sides=[[],[]],inner=[];
 const density=(y,w)=>div(half,mul(y,sq(w)));
 for(const side of [0,1]){
   const [start,end]=side?[one,R2]:[a2,one];
   const step=div(sub(end,start),rat(N));
   let l=start;
   for(let i=1;i<=N;i++){
     const r=i===N?end:add(start,mul(step,rat(i)));
     const y=[l[0],r[1]],Q=sub(mul(lambda,y),one);
     const z=div(sub(r,l),add(r,l));
     const h=[z[0],add(z,div(mul(z,sq(z)),mul(rat(3),sub(one,sq(z)))))[1]];
     assert(h[0]>0n && Q[0]>0n);
     const dt=[0n,h[1]];
     const wu=add(W,mul(dt,V))[1];
     const vl=sub(V,mul(dt,mul(Q,pt(wu))))[0];
     const w=[add(W,mul(dt,pt(vl)))[0],wu];
     assert(w[0]>0n,'W positivity');
     const f=density(y,w);
     const slope=mul(div(f,y),add(one,div([vl,V[1]],w)));
     assert(slope[0]>0n,'monotonicity');
     wm=min(wm,w[0]);wM=max(wM,w[1]);fm=min(fm,f[0]);fM=max(fM,f[1]);m=min(m,slope[0]);
     if(!side)inner.push({h,w,f});
     sides[side].push([f[1],slope[0],slope[1]]);
     const acc=mul(Q,w);
     W=sub(add(W,mul(h,V)),mul(half,mul(sq(h),acc)));
     V=sub(V,mul(h,acc));
     I=add(I,mul(step,f)); L=add(L,h); l=r;
   }
   if(!side){FD=I; F1=density(one,W);}
 }
 // Average over t in [0,1]. For s in cell k, s*t hits cell j or j-1
 // when k*t is in [j-1,j]. Weight 2(1-t) integrates exactly.
 let C=0n,Dmax=0n,secant=100n*U;
 for(const side of [0,1]){
   const bins=side?sides[1]:sides[0].reverse();
   let sf=0n,sm=0n,weighted=0n,upper=0n,su=0n;
   for(let i=0;i<N;i++){
     const [f,l,h]=bins[i],[prev,pl]=bins[Math.max(i-1,0)];
     const low=min(l,pl);
     sf+=max(f,prev);weighted+=2n*sm+low;sm+=low;
     // sm bounds the sum of the rescaled slopes over [0,1], also for
     // a partial last bin. This gives |f(y)-f(1)| >= secant * |y-1|.
     secant=min(secant,floor(sm,BigInt(i+1)));
     C=max(C,ceil(2n*sf*sf,weighted));
     upper+=2n*su+h;su+=h;
   }
   const width=side?sub(R2,one):sub(one,a2);
   Dmax+=mul(sq(width),pt(ceil(upper,2n*BigInt(N)**2n)))[1];
 }
 return {inner,L,I,FD,F1,wm:pt(wm),wM:pt(wM),fm:pt(fm),fM:pt(fM),m:pt(m),C:pt(C),Dmax,secant:pt(secant)};
}
function test(ai,ri,ci,ki=0){
 const a=rat(ai,1000),R=rat(ri,1000),c=rat(ci,1000),k=rat(ki,1000);
 const a2=sq(a),R2=sq(R),A=sub(one,a2),B=sub(R2,one);
 const Mmax=ki?mul(half,add(sq(A),sq(B))):mul(A,B);
 const lambda=[J[0],add(J,mul(c,Mmax))[1]],z=mul(a2,lambda);
 assert(z[0]>6n*U && z[1]<J[0]);
 const beta=pt(mu(4,pt(z[1]))[0]);
 const d=n=>pt(max(0n,sub(beta,mu(n,pt(z[1])))[1]));
 const {inner,L,I,FD,F1,wm,wM,fm,fM,m,C,Dmax}=propagate(a2,R2,lambda,beta);
 const D=pt(min(Dmax,mul(ki?B:pt(min(A[1],B[1])),sub(fM,fm))[1]));
 const loss=div(mul(F1,k),m);
 const K=add(add(one,div(F1,mul(rat(2),mul(a,m)))),mul(a,loss));
 const P=mul(half,C),tau=mul(mul(L,sq(wM)),P);
 let saving=0n;
 for(const {h,w,f} of inner){
   if(f[0]<=F1[1])continue;
   const mass=mul(fM,B);
   const ratio=div(pt(f[0]),sub(pt(f[0]),F1));
   const tail=sq(add(mul(K,sqrt(D)),sqrt(mul(mass,ratio))));
   const gain=sub(P,tail);
   if(gain[0]>0n)saving+=mul(h,mul(sq(w),gain))[0];
 }
 const tau1=sub(tau,pt(saving));
 const op=mul(half,sq(div(mul(L,wM),wm)));
 const r=n=>div(d(n),sub(one,mul(d(n),I)));
 const r2=r(2),r3=r(3);
 assert(r2[0]>=r3[1] && r3[0]>=0n);
 const den=sub(sub(one,mul(d(0),I)),op);
 assert(den[0]>0n && tau1[0]>=0n);
 const extra=add(loss,div(mul(c,fM),mul(pt(J[0]),m)));
 const K2D=mul(sq(K),D);
 const base=add(mul(r2,P),div(add(tau1,mul(d(0),K2D)),den));
 // Peel off the supported n=-2 row. The other rows use full angular space.
 const H=sub(inv(d(2)),FD);
 assert(loss[1]<U && H[0]>0n);
 const bins=256; // normalized |Fhat_3|^2/D, after both variance bounds
 const r0=div(d(0),den),t=div(tau,den),t1=div(tau1,den);
 let worst=0n;
 for(let j=0;j<32;j++){
  const range=mul(D,[rat(j,32)[0],rat(j+1,32)[1]]);
  const v=sub(P,mul(half,mul(sq(sub(one,loss)),range)));
  const mean=sub(FD,mul(sub(one,[0n,loss[1]]),range));
  const vmax=range[0]>0n?div(mul(half,mul(mean,sub(I,mean))),range):v;
  const cap=pt(max(0n,min(v[1],vmax[1])));
  for(let i=0;i<bins;i++){
   const x=mul(cap,rat(i+1,bins)),y=mul(cap,rat(bins-i,bins));
   const b1=pt(min(mul(sq(K),range)[1],y[1]));
   const rest1=add(t1,add(mul(r3,y),mul(sub(add(r2,r0),r3),b1)));
   const rest2=add(t,mul(pt(max(r2[1],r0[1])),y));
   const slack=sub(sub(one,loss),rest2);
   const h=add(H,mul(range,slack));
   assert(h[0]>0n);
   const cross=add(sqrt(x),sqrt(mul(range,mul(rest1,rest2))));
   worst=max(worst,add(rest1,div(sq(cross),h))[1]);
  }
 }
 const total=add(extra,pt(worst));
 return {a,R,c,k,beta,m,C,D,I,FD,base:pt(base[1]),split:pt(worst),extra,simple:add(base,extra),total:pt(total[1])};
}

// Shared enclosures for the area-only estimate. Import also rechecks the shell table.
export {N,digits,U,pt,rat,one,half,sub,add,mul,sq,div,inv,bessel,mu,J,propagate};

// a, R, c, kappa and strict upper bound on the split test, all in thousandths.
const cases=[
 [950,1050,2000,0,974],
 [940,1060,1000,0,985],
 [930,1070,100,0,994],
 [900,1040,50,0,998],
 [880,1001,500,0,995],
 [870,1001,200,0,999],
 [865,1001,10,0,999],
 [960,1040,1000,200,973]
];
function up([,x]){
 const v=ceil(x*1000000n,U);
 return (v/1000000n)+'.'+(v%1000000n).toString().padStart(6,'0');
}
console.log('N per side =',N,'decimal places =',digits);
console.log('a R c kappa (in thousandths) | C simple split+extra (rounded up)');
for(const [a,R,c,k,limit] of cases){
 const t=test(a,R,c,k);
 console.log(a,R,c,k,'|',up(t.C),up(t.simple),up(t.total));
 assert(t.total[1]<rat(limit,1000)[0],'stated bound not certified');
}
console.log('Certified rows: PASS');
for(const [a,R] of [[925,1075],[860,1001]]){
 const t=test(a,R,0);
 console.log('Diagnostic only, c=kappa=0:',a,R,up(t.simple),up(t.total));
}
