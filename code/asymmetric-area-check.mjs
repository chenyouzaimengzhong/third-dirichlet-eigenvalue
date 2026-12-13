// Arithmetic checks for the direct small symmetric-difference argument.
// This does not verify the functional analysis. Import the thin-shell bounds.
import './asymmetric-trace-certificate.mjs';
import assert from 'node:assert/strict';
function q(n,d=1){assert(BigInt(d)>0n);return [BigInt(n),BigInt(d)];}
const add=([a,b],[c,d])=>q(a*d+b*c,b*d);
const mul=([a,b],[c,d])=>q(a*c,b*d);
const div=([a,b],[c,d])=>q(a*d,b*c);
const sub=(x,[c,d])=>add(x,[-c,d]);
const sq=x=>mul(x,x);
const lt=([a,b],[c,d])=>assert(a*d<b*c);
const one=q(1),half=q(1,2),a=q(999,1000);
const pow=n=>10n**BigInt(n);
const tiny=n=>q(1,pow(n));
function series(n,z,last){
 let s=one,t=one;
 for(let i=1;i<=last;i++){
   t=mul(t,q(-z,4*i*(i+n)));s=add(s,t);
 }
 return s;
}
// At z=14, J0 negative and J0^2+J1^2 < .45^2.
// At z=15 the normalized order-two series is bounded below.
lt(series(0,14,16),q(-3,10));
lt(q(0),series(1,14,15));
lt(add(sq(series(0,14,15)),mul(q(14,4),sq(series(1,14,16)))),sq(q(45,100)));
lt(q(1,10),series(2,15,3));
lt(q(14),mul(q(73,5),sq(a)));
lt(sub(one,sq(a)),q(2,1000));
lt(tiny(3),sub(one,sq(a)));
const W=q(1002,1000),f=q(502,1000),mmax=q(5,1000000);
const jlow=q(73,5),jhigh=q(7341,500);
lt(series(1,15,16),q(0));
// Use squared argument 7341/500 (not an integer) for the sharper upper bound.
let besselSum=one,besselTerm=one;
for(let i=1;i<=16;i++){
 besselTerm=mul(besselTerm,mul(jhigh,q(-1,4*i*(i+1))));
 besselSum=add(besselSum,besselTerm);
}
lt(besselSum,q(0));
lt(q(2),sub(div(mul(q(4),jlow),sub(q(24),jlow)),q(4)));
lt(mul(div(q(17),sub(q(16),jhigh)),q(10,7)),q(20));
lt(one,mul(jlow,sq(q(3,10))));
lt(q(900),div(one,mul(f,sub(one,sq(a)))));
lt(div(mul(q(2),sq(W)),sub(one,sq(a))),q(2000));
const lower=q(10008,10000);
lt(lower,div(sub(one,q(15,800)),q(9,10)));
lt(lower,div(sub(one,div(mul(q(15),sq(q(2,1000))),q(998,1000))),a));
lt(q(49,100),div(half,sq(W)));
lt(q(6,10000),mul(q(49,100),sub(mul(sq(lower),sub(one,tiny(5))),one)));
console.log('Bessel and gradient margins: PASS');
const S1=add(add(q(23,10000),mul(q(13,5),sq(f))),
             mul(mul(q(32,5),sq(q(11,10))),mmax));
lt(S1,q(66,100));lt(mul(q(32,5),sq(f)),q(2));
lt(q(3,10),sub(one,mul(q(51),q(13,1000))));
lt(q(9,100),sub(q(77,100),mul(q(102,100),q(66,100))));
lt(mul(q(2),mul(q(21,10000),one)),q(5,1000));
lt(mul(q(4),sq(f)),q(2));
// H1 norms and compact terms. H <= 10^-320.
lt(add(q(2000),mul(q(2),add(mul(q(10000),q(51)),q(20)))),q(pow(10)));
lt(add(mul(q(2),q(pow(10))),q(pow(7))),q(pow(14)));
lt(mul(q(2n*pow(48)),tiny(320)),tiny(5)); // middle missing fraction
lt(mul(q(pow(11)),mul(q(1100*100000),mul(tiny(40),q(300000)))),tiny(6));
lt(add(mul(q(3),tiny(320)),add(tiny(6),mul(q(2),tiny(5)))),q(6,10000));
lt(tiny(22),div(tiny(5),q(4n*pow(14))));
console.log('Quadratic form and hole absorption: PASS');
// Exterior cutoff and area normalization.
lt(q(48),q(pow(50),2));
lt(mul(q(2),mul(q(3*64),q(32+4))),q(pow(6)));
lt(q(pow(22)*1024n),q(pow(50)));
lt(q(16*1024),q(32768));
lt(mul(q(25),tiny(400)),tiny(320));
lt(div(q(10002,10000),sub(one,tiny(400))),q(10003,10000));
lt(add(q(10003,10000),mul(q(10),tiny(400))),q(1001,1000));
lt(mul(q(2),tiny(23)),tiny(22));
lt(mul(q(8),tiny(23)),q(13));
console.log('Cutoff and rescaling: PASS');
