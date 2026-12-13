// Scalar inequalities for the enlarged area neighborhood. No floating-point thresholds.
import assert from 'node:assert/strict';
import {N,digits,U,pt,rat,one,half,sub,add,mul,sq,div,inv,bessel,mu,J,propagate}
  from './asymmetric-thick-shell-certificate.mjs';
const lt=(x,y)=>assert(x[1]<y[0], `${x[1]} !< ${y[0]}`);
const prod=(...xs)=>xs.reduce(mul,one);
const sum=(...xs)=>xs.reduce(add,rat(0));
const k=n=>rat(n,1000);
const a=k(940),a2=sq(a),R=k(1030),beta=rat(12,5),d=k(3740);
const z=mul(J,a2),H=rat(8,1000000);
lt(rat(12),z);lt(z,rat(13));
const {L,I,FD,F1,wm,wM,fM,m,C}=propagate(a2,sq(R),J,beta);
lt(k(630),m);lt(C,k(352));lt(fM,k(570));
lt(k(396),F1);lt(F1,k(397));lt(k(54),FD);lt(FD,k(55));
lt(I,k(78));lt(L,k(92));lt(wM,k(1163));lt(k(999),wm);
const sigma=add(mul(d,I),mul(half,sq(div(mul(L,wM),wm))));
const tau=prod(half,L,sq(wM),C);
lt(sigma,k(297));lt(tau,k(22));
lt(add(one,div(F1,prod(rat(2),a,m))),k(1340));
const scale=div(k(990),sub(k(990),k(297)));
lt(prod(scale,sum(k(22),prod(d,k(176)),prod(d,rat(2),sq(k(1340)),rat(1,10000)))),k(980));
lt(prod(scale,d,rat(2),sq(k(400))),rat(2));
const radial=div(add(div(add(sq(sub(one,mul(beta,FD))),sq(FD)),a2),mul(J,sq(FD))),mul(rat(2),F1));
lt(k(1137),radial);
console.log('Shell and radial margin: PASS',N,digits);
lt(bessel(0,z)[0],rat(-39,100));lt(k(270),bessel(2,z)[0]);
lt(rat(14),J);lt(J,rat(15));
for(const [n,c] of [[0,2000],[2,100],[3,2000],[4,120],[5,3800],[6,5000]]){
 const cost=n<4?add(mu(n,z),sub(d,beta)):n===4?sub(mu(n,z),beta):mu(n,z);
 lt(k(c),cost);
}
// n=2 profile, s F_2(12s^2) <= s(1-s^2+3s^4/8)
for(let j=0;j<100;j++){
 const s=rat(j,100);
 lt(mul(rat(j+1,100),add(sub(one,sq(s)),mul(rat(3,8),sq(sq(s))))),k(540));
}
let B=sum(rat(50),div(rat(640),a2),div(rat(18),a2),div(rat(64),mul(a2,k(120))));
let V=sum(rat(7,2),rat(80),one,div(rat(2),k(120)));
for(let n=5;n<50;n++){
 const cost=sub(rat(n),k(3600));
 B=add(B,div(rat(4*n*n),mul(a2,cost)));
 V=add(V,div(rat(2),cost));
}
lt(B,rat(8000));lt(V,rat(110));
lt(inv(sub(sub(one,div(beta,rat(50))),rat(13,2500))),k(1057));
lt(div(J,sub(one,a2)),rat(130));
function expLo(x,count){
 let t=one,S=one;
 for(let i=1;i<=count;i++){t=div(mul(t,x),rat(i));S=add(S,t);}
 return S;
}
lt(rat(4000),expLo(sq(k(2900)),30));
lt(div(one,H),expLo(rat(12),35));
lt(div(rat(4),H),expLo(rat(15),35));
const grad=sum(k(1057),prod(rat(130),sq(add(k(1),prod(rat(2),k(2),k(2900))))),prod(rat(8000),half,H));
const mass=prod(rat(15),half,H,sum(div(rat(8),k(116)),rat(110),prod(k(2300),rat(13))));
lt(add(grad,mass),k(1130));
lt(add(k(2),mul(rat(2),H)),prod(k(396),sub(div(k(1137),k(1130)),one)));
lt(sum(mul(rat(2),div(a2,mul(J,sub(one,a2)))),rat(110),rat(30)),rat(200));
console.log('Gradient, mass and hole: PASS');
// Stage j: M=0.0000075 * 100^-j, D=(22+6j)*.001*10^-j, delta=.002*10^-j
const M=rat(75,10000000);
lt(mul(add(rat(800**2),rat(16)),M),rat(5));
assert(800*22 === 17600 && 800*6 === 4800);
const e=expLo(rat(176,10),65),g=expLo(rat(48,10),30);
const tail=div(rat(12),sq(e));
lt(tail,half);lt(rat(10000),sq(g));
lt(prod(rat(2),rat(250032),tail),div(M,rat(100)));
lt(sum(rat(24,900),rat(6,8100)),k(28));
lt(div(k(1028),sub(one,M)),k(1029));
lt(div(M,sub(one,M)),H);
const area=div(mul(rat(2),M),sub(one,M));
lt(prod(area,k(1029)),k(1));
lt(prod(area,add(one,mul(rat(4),k(1029)))),rat(1,10000));
lt(prod(k(570),rat(1,10000)),rat(1,10000));
lt(k(1),sub(prod(k(999),k(2)),prod(k(1),k(397))));
lt(mul(half,prod(sq(k(1030)),sq(k(1163)),sq(k(92)),inv(sq(k(999))))),rat(1,100));
lt(prod(rat(2),rat(500),rat(4),rat(1,10000000)),k(1));
console.log('Cutoff and normalization: PASS');

// Necessary centroid condition for global minimizers of normalized diameter < 10.
lt(k(348),propagate(a2,sq(R),J,beta).fm);
lt(fM,k(566));
const shift=div(mul(rat(10),M),sub(one,M));
lt(shift,rat(1,10000));
const totalWidth=sum(rat(24,900),rat(6,8100));
lt(div(sum(k(1002),totalWidth,shift),sub(one,M)),R);
lt(add(a,shift),k(941));
const inflated=div(add(k(1002),shift),sub(one,M));
const plusMass=add(sub(sq(inflated),one),div(M,sub(one,M)));
lt(plusMass,k(5));
lt(prod(plusMass,k(218)),rat(11,10000));
lt(prod(scale,sum(k(22),prod(d,k(176)),prod(d,rat(2),sq(k(1340)),rat(11,10000)))),k(995));
// Area-one grid units. 3.14159 < pi < 3.14160 via Machin's alternating series.
function atanInv(n){
 let s=rat(0);
 for(let j=0;j<12;j++)s=add(s,rat(j%2?-1:1,BigInt(2*j+1)*BigInt(n)**BigInt(2*j+1)));
 return [s[0],add(s,rat(1,25n*BigInt(n)**25n))[1]];
}
const pi=sub(mul(rat(16),atanInv(5)),mul(rat(4),atanInv(239)));
lt(prod(sq(rat(53,10)),pi),rat(100));
const inner=k(531),outer=rat(5653,10000),h=rat(1,3000);
lt(sq(k(941)),mul(pi,sq(inner)));
lt(mul(pi,sq(outer)),sq(k(1002)));
lt(mul(pi,sq(add(inner,mul(rat(3),h)))),one);
lt(one,mul(pi,sq(sub(outer,mul(rat(3),h)))));
console.log('Centroid cut and disk separation, N=18000: PASS');
