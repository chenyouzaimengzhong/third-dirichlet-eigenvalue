// Cap thickness certificate. The imported modules also rerun (B2)-(B6).
import assert from 'node:assert/strict';
import './asymmetric-area-green.mjs';
import {digits,N,U,rat,one,half,sub,add,mul,sq,div,J,propagate}
  from './asymmetric-thick-shell-certificate.mjs';
const lt=(a,b)=>assert(a[1]<b[0],`${a[1]} !< ${b[0]}`);
const times=(...xs)=>xs.reduce(mul,one);
const plus=(...xs)=>xs.reduce(add,rat(0));
const k=x=>rat(x,1000), micro=x=>rat(x,1000000);
const cube=x=>mul(x,sq(x));
const lo=x=>String(x[0]*1000000n/U);
function expLower(x){
  lt(rat(0),x);
  let t=one,s=one;
  for(let j=1;j<=100;j++){ t=div(mul(t,x),rat(j)); s=add(s,t); }
  return [s[0],s[0]];
}
lt(J,rat(15));
lt(cube(k(4760)),rat(108));
lt(sq(k(700)),cube(div(sub(k(4760),mul(rat(60),sq(k(12)))),rat(6))));
lt(mul(rat(324),sq(k(120))),rat(6));
// Coarser comparison: exterior Faber-Krahn and a sinh cutoff.
lt(mul(rat(75,10000000),rat(800*800+15)),rat(5));
lt(rat(4),times(expLower(mul(rat(1600),k(18))),k(175),rat(5),sq(sq(k(3)))));
console.log('Cutoff comparison L=.021: PASS');
// [L, sigma, M] in millionths. Last column is 10^6 times
// the lower bound on the squared contradiction ratio, rounded down.
const rows=[
 [8350,560,rat(75,10000000)],
 [28000,2200,micro(98)],
 [48000,4000,micro(300)],
 [78000,7000,micro(820)],
 [98000,9000,micro(1300)],
 [108000,10000,micro(1500)],
 [118000,11000,micro(1800)]
];
for(const [len,start,M] of rows){
 const L=micro(len),s=micro(start);
 lt(rat(0),s);lt(s,L);lt(s,k(12));lt(L,k(120));
 const D=sub(sub(L,s),mul(rat(6),sub(cube(L),cube(s))));
 const B=add(M,mul(half,sq(s))),X=mul(rat(2),sq(D)),K=sub(half,mul(rat(60),B));
 lt(rat(0),D);lt(rat(0),K);
 const gain=expLower(add(one,div(mul(rat(2),X),B)));
 const ratio=times(gain,half,K,X,sq(div(mul(k(700),cube(s)),B)));
 lt(one,ratio);
 console.log('L,sigma (millionths), floor(1e6 * ratio):',len,start,lo(ratio));
}
// Combine the last cap with a new exterior estimate at R=1.120.
const R=k(1120),a=k(940),D=k(3740),H=micro(8);
const {L,FD,F1,wm,wM,fm,fM,C,secant,I}=propagate(sq(a),sq(R),J,k(2400));
lt(k(396),F1);lt(F1,k(397));lt(FD,k(55));lt(L,k(176));lt(I,k(138));
lt(k(999),wm);lt(wM,k(1195));lt(k(282),fm);lt(fM,k(566));
lt(C,k(362));lt(k(400),secant);
const mass=k(6),delta=mul(k(284),mass),P=k(181);
lt(add(sub(sq(k(1002)),one),micro(1800)),mass);
lt(add(one,div(k(397),mul(mul(rat(2),a),k(400)))),k(1530));
lt(one,mul(a,expLower(k(62)))); // log(1/.94) < .062
const V=mul(half,sq(div(mul(k(176),k(1195)),k(999))));
const sigma=add(V,mul(D,add(k(55),times(rat(5),k(397),mass))));
const tau=mul(sq(k(1195)),add(mul(k(62),P),div(mul(sq(k(397)),mass),k(800))));
const scale=div(k(990),sub(k(990),sigma));
const cost=mul(scale,plus(tau,mul(D,P),times(D,k(1100),sq(k(1530)),delta)));
lt(cost,k(995));
lt(times(scale,D,rat(11),sq(k(400))),rat(11));
lt(add(k(2),mul(rat(11),H)),times(k(396),sub(div(k(1137),k(1130)),one)));
lt(k(1),mul(k(5),k(400)));
lt(mul(sq(R),V),k(40));
lt(plus(rat(400),rat(1),times(k(80),k(138))),rat(500));
lt(k(80),mul(rat(500),k(10)));
console.log('Extended shell: PASS',N,digits,'upper cost (millionths):',String((cost[1]*1000000n+U-1n)/U));
