// Sanity check only: expand the residual from the square, then compare with the quartic.
import assert from 'node:assert/strict';
const J=14.681970642123895;
function m(z,nu){
 let s=1,d=nu+.5,c=1;
 for(let i=1;i<=30;i++){c*=-z/(4*i*(nu+i));s+=c;d+=(nu+2*i+.5)*c}
 return d/s;
}
let worst=0,count=0;
for(let t of [.05,.25,.45,.55,.72,.8,.93,.96,.98,.99,.999]){
for(let d of [.001,.1,.35,.65,.76,.8,.85,.94,.995,1]){
for(let q of [.01,.2,.4,.5,.8,.92,.99,.999]){
let k=d/q, z=J*t*t, h=k-d, gamma=z<14.1?0:.14;
let C=2.15+1.9*d,L=3*Math.sqrt(3*C),u=z/L,W=L/(2-u),P0=(1-u)*Math.sqrt(W),D=-2*W**1.5/L,Pd=-19*D/40/C,PD=z/d**2<=24?d*m(z/d**2,Math.sqrt(6)):-Infinity;
let P=Math.max(P0,PD),F=1+gamma*(1-d*d),A=m(z,1),B=F*A;
let U0=P===PD?0:d*(5.75*d*d-z-P*P)-D-Pd*d*(1-d*d),U1=P===PD?12*d*d:17.75*d*d-z-P*P+Pd*d*d;
let H0=U0-3.75*d**3,H1=U1-11.25*d*d,B1=6.5*d*d-z+P*P-2*P*B-2*gamma*d**3*A;
let R=d*(.75*d*d-z-B*B)-F*(.75-z-A*A)+2*gamma*d*d*A*(1-d*d);
let pp=P===PD?k*(5.75*d*d-z-P*P):D+Pd*d*(1-k*d),bb=F*(.75-z-A*A)-2*gamma*d*d*A*(1-k*d);
for(let n of [.75,1]){
let poly=d*((1-n)*U0+n*R+(5*n-3.75)*d**3)+h*(H0+d*((1-n)*H1+n*B1))+h*h*(H1+6.75*d*d)+9*d*h**3+2.25*h**4;
let direct=k*(k*(2.25*k*k-d*d/4-z)-(1-q*n)*pp-q*n*bb-k*(P*P+(q*(P-B)**2-2*P*(P-B))*q*n));
worst=Math.max(worst,Math.abs(direct-poly)/(1+Math.abs(direct))); count++;
}
}}}console.log({count,worst});
assert(count===1760 && worst < 1e-8);
