// Exact rational checks for the asymmetric third Dirichlet eigenvalue criterion.
import assert from "node:assert/strict";
function gcd(a,b){a=a<0n?-a:a;while(b){[a,b]=[b,a%b];}return a;}
function Q(a,b=1){
 a=BigInt(a);b=BigInt(b);assert(b>0n);
 const h=gcd(a,b);return [a/h,b/h];
}
const mul=([a,b],[c,d])=>Q(a*c,b*d);
const add=([a,b],[c,d])=>Q(a*d+b*c,b*d);
const sub=(a,b)=>add(a,mul(Q(-1),b));
const gt=([a,b],[c,d])=>a*d>c*b;
const zero=Q(0);
function bessel(n,z){
 let t=Q(1),S=t,T=Q(n);
 let sl,tl;
 for(let i=1;i<=16;i++){
   t=mul(mul(t,z),Q(-1,4*i*(n+i)));
   S=add(S,t);T=add(T,mul(Q(n+2*i),t));
   if(i===15){sl=S;tl=T;}
 }
 return {sl,tl,sh:S,th:T};
}
const Z=Q(243,20); // 15*(9/10)^2
const b0=bessel(0,Z),b1=bessel(1,Z),b2=bessel(2,Z);
assert(gt(zero,b0.sh)&&gt(zero,b0.th)); // mu_0 positive
assert(gt(b1.sl,zero)&&gt(b2.sl,zero));
assert(gt(add(b1.tl,mul(Q(41,4),b1.sl)),zero));
assert(gt(add(b2.tl,b2.sl),zero));
assert(gt(zero,bessel(1,Q(15)).sh));
console.log("Bessel signs and inner trace bounds: PASS");
// X <= log(119/81)/2 < 39/200 by the lower Taylor sum for exp(39/100).
let exp=Q(1),term=Q(1);
for(let i=1;i<=5;i++){term=mul(term,Q(39,100*i));exp=add(exp,term);}
assert(gt(exp,Q(119,81)));
const x=Q(39,200), u=mul(Q(18),mul(x,x)); // (sqrt(18)*x)^2
assert(gt(Q(1),u));
let cs=Q(1),sn=Q(1),c=Q(1),s=Q(1);
for(let i=1;i<=4;i++){
 c=mul(c,mul(u,Q(-1,2*i*(2*i-1))));s=mul(s,mul(u,Q(-1,2*i*(2*i+1))));
 if(i<=3)cs=add(cs,c);
 sn=add(sn,s);
}
assert(gt(cs,mul(Q(77,20),mul(x,sn))));
assert(gt(Q(57,20),mul(Q(37,4),Q(3,10))));
console.log("Exterior energy and angular projection: PASS; slack at least 3/40");
// Two arcs of fractions 3/10,1/5 centered at 0 and 7*pi/8.
// |eta| = sin(2*pi/5)*cos(pi/8)/pi > 3/(4*pi) > 21/88.
assert(gt(Q(3,10),sub(Q(1,2),Q(21,88))));
assert(gt(mul(Q(37,4),Q(1,2)),Q(57,20)));
console.log("Two unequal arcs: PASS");

// Near-disk proof. All rationals, no rounding.
assert(gt(bessel(1,Q(73,5)).sl,zero)); // 14.6 < J < 15
const a=Q(999,1000),R=Q(1001,1000),L=Q(21,10000),one=Q(1);
const sq=x=>mul(x,x), inv=x=>{assert(gt(x,zero));return Q(x[1],x[0]);};
const maxM=Q(5,1000000), upY=Q(1003,1000),loY=Q(998,1000);
const W=Q(1002,1000),F=Q(502,1000),beta=Q(3,5);
assert(gt(sq(a),loY)&&gt(upY,sq(R)));
assert(gt(mul(a,add(one,L)),R));
assert(gt(maxM,mul(Q(1,2),add(sq(sub(one,sq(a))),sq(sub(sq(R),one))))));
assert(gt(mul(Q(73,5),sub(one,sq(a))),mul(mul(Q(2),maxM),sq(a))));
assert(gt(Q(16),mul(add(Q(15),mul(Q(2),maxM)),upY)));
assert(gt(W,add(one,mul(beta,L))));
assert(gt(sub(beta,mul(Q(15),mul(W,L))),Q(56,100)));
assert(gt(mul(Q(1,2),mul(add(one,mul(Q(56,100),inv(W))),inv(mul(sq(upY),sq(W))))),Q(77,100)));
assert(gt(Q(81,100),mul(Q(4,5),inv(sq(loY)))));
assert(gt(F,mul(Q(1,2),inv(loY))));
assert(gt(Q(11,10),add(Q(81,100),mul(F,inv(mul(Q(2),a))))));
const sigma=Q(13,1000);
assert(gt(sigma,add(sq(mul(W,L)),mul(Q(29,5),L))));
const Tf=mul(Q(4),mul(L,sq(mul(W,F))));
assert(gt(Q(23,10000),Tf));
const Sf=add(Tf,add(mul(Q(13,5),sq(F)),mul(Q(16,5),mul(sq(Q(11,10)),maxM))));
assert(gt(Q(68,100),mul(Sf,inv(sub(one,sigma)))));
assert(gt(sub(Q(77,100),Q(68,100)),mul(F,Q(2,14))));
console.log("Near-disk moment bound: PASS; lambda_3 >= J+2M");
