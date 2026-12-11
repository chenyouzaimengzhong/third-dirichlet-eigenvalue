// Directed interval proof for the scalar-ray upper bound on B_join.
// All elementary operations used in the proof are enclosed below.
import { readFileSync, writeFileSync } from "node:fs";
const u = 2 ** -50;
const lower = x => x - (Math.abs(x)*u+Number.MIN_VALUE)*2;
const upper = x => x + (Math.abs(x)*u+Number.MIN_VALUE)*2;
const I = x => [x,x];
const add = ([a,b],[c,d]) => [lower(a+c),upper(b+d)];
const neg = ([a,b]) => [-b,-a];
const sub = (a,b) => add(a,neg(b));
const mul = ([a,b],[c,d]) => {
  const ac=a*c, ad=a*d, bc=b*c, bd=b*d;
  return [lower(Math.min(ac,ad,bc,bd)),upper(Math.max(ac,ad,bc,bd))];
};
const div = (a,[b,c]) => {
  if (c < 0) return div(neg(a),[-c,-b]);
  if (!(b>0)) throw new Error("Invalid denominator");
  return mul(a,[lower(1/c),upper(1/b)]);
};
const sq = x => mul(x,x);
const rational = (n,d=1) => div(I(n),I(d));
const one = I(1);
const half = I(0.5);

function expand([a,b], error) {
  return [lower(a-error),upper(b+error)];
}

function nearLog(x) {
  const v=x[0], z=(v-1)/(v+1), z2=z*z;
  let s=1/35;
  for (let n=16;n>=0;n--) s=1/(2*n+1)+z2*s;
  return expand(I(2*z*s),1e-13);
}

const ln2=nearLog(I(2));
function logEndpoint(x) {
  if (!(x>=1 && Number.isFinite(x))) throw new Error("Log input");
  let k=0;
  while (x>=2) { k++; x/=2; }
  return add(nearLog(I(x)),mul(I(k),ln2));
}
function log([a,b]) {
  return [logEndpoint(Math.max(1,a))[0],logEndpoint(Math.max(1,b))[1]];
}

const j=[rational(383170597,100000000)[0],rational(383170598,100000000)[1]];
const J=sq(j);
const order=[rational(244948974,100000000)[0],rational(244948975,100000000)[1]];
function bessel(nu,a,jj=j) {
  const z=mul(I(0.25),sq(mul(jj,I(a))));
  let t=one, g=one, dg=nu;
  for (let n=1;n<=18;n++) {
    t=div(mul(neg(z),t),mul(I(n),add(nu,I(n))));
    g=add(g,t);
    dg=add(dg,mul(t,add(nu,I(2*n))));
  }
  return [expand(g,1e-14),expand(dg,1e-14)];
}
if (!(bessel(one,1,I(j[0]))[0][0]>0 && bessel(one,1,I(j[1]))[0][1]<0 &&
      sq(I(order[0]))[1]<6 && sq(I(order[1]))[0]>6)) throw new Error("Bessel constants");

const slopes=new Map();
function pointSlopes(a) {
  if (!slopes.has(a)) {
    const [g0,d0]=bessel(one,a);
    const [g1,d1]=bessel(order,a);
    slopes.set(a,[div(d0,g0),div(d1,g1)]);
  }
  return slopes.get(a);
}

const gapRange=[rational(1,28)[0],rational(187,200)[1]];
function verifyGapIncrease() {
  let checked=0;
  const stack=[gapRange];
  while (stack.length) {
    const [a,A]=stack.pop();
    const [low0,low1]=pointSlopes(a), [high0,high1]=pointSlopes(A);
    const core=sq([a,A]), Y=sub(one,core);
    const delta=[sub(I(high1[0]),I(low0[1]))[0], sub(I(low1[1]),I(high0[0]))[1]];
    const sum=add([high0[0],low0[1]],[high1[0],low1[1]]);
    const derivative=sub(mul(I(5),Y),mul(delta,add(mul(Y,sum),mul(I(2),core))));
    if (derivative[0]>0) { checked++; continue; }
    if (A-a<1e-7) throw new Error("Normalized gap monotonicity");
    const m=(a+A)/2;
    stack.push([a,m],[m,A]);
  }
  return checked;
}
const gapChecks=verifyGapIncrease();
function gapUpper(a,A) {
  const [mu0,mu1]=pointSlopes(A);
  if (a>=gapRange[0] && A<=gapRange[1]) {
    return mul(sub(one,sq(I(A))),sub(mu1,mu0))[1];
  }
  return mul(sub(one,sq([a,A])),sub(pointSlopes(a)[1],mu0))[1];
}

function coreRobinBound([a,A],[,p]) {
  const [mu0,mu1]=pointSlopes(A);
  const B=add(add(mul(I(p),mu0),mul(sub(one,I(p)),mu1)),half)[0];
  const beta=div(I(B),B>=0 ? I(A) : I(a))[0];
  const core=sq([a,A]);
  const factor=mul(I(3),sub(I(9),sq(I(p))))[0];
  const left=div(mul(J,sub(one,core)),mul(I(3),I(sqrtDown(factor))))[1];
  const ratio=beta>=0 ? div(I(beta),I(sqrtUp(add(J,sq(I(beta)))[1])))[0] :
    div(I(beta),I(j[0]))[0];
  const right=mul(half,add(one,I(ratio)))[0];
  return left<right;
}

function sqrtUp(x) {
  // Math.sqrt supplies a candidate only. The squared comparison verifies the bound.
  const s=upper(Math.sqrt(x));
  if (!(lower(s*s)>=x)) throw new Error("Square root enclosure");
  return s;
}

function sqrtDown(x) {
  const s=lower(Math.sqrt(x));
  if (!(s>0 && upper(s*s)<=x)) throw new Error("Square root enclosure");
  return s;
}

function affineRadius(a2,s) {
  const calc = a => add(I(a),mul(sub(one,I(a)),s));
  const x=calc(a2[0]), y=calc(a2[1]);
  return [Math.min(x[0],y[0]),Math.max(x[1],y[1])];
}

function radiusBounds(start,end,panels) {
  const values=Array(panels+1);
  values[0]=start[1]; values[panels]=end[1];
  function midpoint(lo,hi) {
    if (hi-lo<=1) return;
    const m=(lo+hi)/2;
    values[m]=sqrtUp(upper(values[lo]*values[hi]));
    midpoint(lo,m); midpoint(m,hi);
  }
  midpoint(0,panels);
  return values;
}

function outerRadius(a2,p,q,f) {
  const span = x => add(div(I(x),p),div(sub(one,I(x)),q));
  const low=span(f[0]), high=span(f[1]);
  return affineRadius(a2,[Math.min(low[0],high[0]),Math.max(low[1],high[1])]);
}

const cosCoefficients=[1,1/2,1/24,1/720,1/40320,1/3628800,1/479001600];
const sincCoefficients=[1,1/6,1/120,1/5040,1/362880,1/39916800,1/6227020800];
function horner(z,a) {
  let s=a.at(-1);
  for (let i=a.length-2;i>=0;i--) s=a[i]+z*s;
  return s;
}
function transfer(K,t) {
  const total=mul(I(K),sq(I(t)));
  if (total[0]<=-9) return null;
  let splits=0;
  while (Math.max(-total[0],total[1])/4**splits>0.24) splits++;
  const short=t/2**splits;
  const z=K*short*short;
  let c=expand(I(horner(z,cosCoefficients)),1e-13);
  let s=mul(I(short),expand(I(horner(z,sincCoefficients)),1e-13));
  for (let i=0;i<splits;i++) {
    [c,s]=[add(sq(c),mul(I(K),sq(s))),mul(I(2),mul(c,s))];
  }
  return [c,s];
}

// A normalized layer of actual length h is stretched to its upper length.
// Use its lower impact on the potential and its exact minimum kinetic factor (one).
function layer(state,start,end,ratio,p,panels,weight) {
  const h=mul(half,log(ratio));
  h[0]=Math.max(0,h[0]);
  const step=upper(Math.max(0,h[1])/panels);
  const stretch=div(h,mul(I(step),I(panels)));
  let rightFactor=ratio[1];
  for (let n=1;n<panels;n*=2) rightFactor=sqrtUp(rightFactor);
  let radius=start[1];
  const radii=radiusBounds(start,end,panels);
  const angle=div(I(2.25),sq(I(p)));
  let [u0,inv,integral]=state;
  for (let i=0;i<panels;i++) {
    radius=upper(radius*rightFactor);
    const K=mul(stretch,sub(angle,mul(J,I(Math.min(radius,radii[i+1])))))[0];
    const record=transfer(K,step);
    if (!record) return null;
    const [C,S]=record;
    const height=add(C,mul(I(u0),S));
    if (!(height[0]>0)) return null;
    // For K<0 the segment is shorter than pi/sqrt(-K), so a positive endpoint
    // and positive initial height give positivity throughout the segment.
    integral=add(I(integral),div(mul(I(weight),mul(I(inv),S)),height))[1];
    u0=div(add(mul(I(K),S),mul(I(u0),C)),height)[0];
    inv=div(I(inv),sq(height))[1];
  }
  return [u0,inv,integral];
}

// Use area fractions only after bounding the mean compliance of each layer.
// This keeps f and 1-f correlated, including at a vanishing layer.
function meanLayer(state,start,end,ratio,p,panels) {
  const h=mul(half,log(ratio));
  const t=[Math.max(0,lower(h[0]/panels)),upper(h[1]/panels)];
  let rightFactor=ratio[1];
  for (let n=1;n<panels;n*=2) rightFactor=sqrtUp(rightFactor);
  let radius=start[1];
  const radii=radiusBounds(start,end,panels);
  const angle=div(I(2.25),sq(I(p)));
  let [u0,inv]=state;
  let mean=0;
  for (let i=0;i<panels;i++) {
    radius=upper(radius*rightFactor);
    const K=sub(angle,mul(J,I(Math.min(radius,radii[i+1]))))[0];
    const shots=t.map(x => transfer(K,x));
    if (shots.some(v=>v===null)) return null;
    const heights=shots.map(([C,S])=>add(C,mul(I(u0),S)));
    if (heights.some(v=>!(v[0]>0))) return null;
    const slopes=shots.map(([C,S])=>add(mul(I(K),S),mul(I(u0),C)));
    let height=Math.min(heights[0][0],heights[1][0]);
    if (K>0 && slopes[0][0]<0 && slopes[1][1]>0) {
      const minimum=sub(one,div(sq(I(u0)),I(K)))[0];
      if (!(minimum>0)) return null;
      height=Math.min(height,sqrtDown(minimum));
    }
    const normalS=K<=0 ? 1 : div(shots[1][1],I(t[1]))[1];
    mean=add(I(mean),div(mul(I(inv),I(normalS)),mul(I(height),I(panels))))[1];
    u0=Math.min(div(slopes[0],heights[0])[0],div(slopes[1],heights[1])[0]);
    inv=div(I(inv),sq(I(height)))[1];
  }
  const v=sub(ratio,one)[0];
  const scale=v<=0 ? div(half,I(start[0]))[1] :
    div(mul(half,logEndpoint(upper(1+v))),mul(I(start[0]),I(v)))[1];
  return [u0,inv,upper(mean*scale)];
}

function bound([[a,A],p,q,f],panels) {
  const y=sq([a,A]), Y=sub(one,y);
  const d1=div(mul(Y,f),p);
  const middle=affineRadius(y,div(f,p));
  const d2=div(mul(Y,sub(one,f)),q);
  const r1=add(one,div(d1,y)), r2=add(one,div(d2,middle));
  const [mu0,mu1]=pointSlopes(A);
  const gap=sub(pointSlopes(a)[1],mu0)[1];
  let state=[mu1[0],1,0];
  state=layer(state,y,middle,r1,p[1],panels,p[1]);
  if (!state) return null;
  state=layer(state,middle,outerRadius(y,p,q,f),r2,q[1],panels,q[1]);
  if (!state) return null;
  return upper(state[2]*gap);
}

function meanBound([[a,A],p,q,f],panels) {
  const y=sq([a,A]), Y=sub(one,y);
  const middle=affineRadius(y,div(f,p));
  const v1=div(mul(Y,f),mul(y,p));
  const v2=div(mul(Y,sub(one,f)),mul(middle,q));
  const [,mu1]=pointSlopes(A);
  const first=meanLayer([mu1[0],1],y,middle,add(one,v1),p[1],panels);
  if (!first) return null;
  const end=outerRadius(y,p,q,f);
  const K=sub(div(I(2.25),sq(I(q[1]))),mul(J,I(end[1])))[0];
  const gap=gapUpper(a,A);
  if (withRobin) {
    const factor=mul(I(3),sub(I(9),sq(I(q[1]))))[0];
    const L=div(mul(J,mul(Y,sub(one,f))),mul(I(3),I(sqrtDown(factor))))[1];
    if (L<1) {
      const z=Math.max(0,sub(mul(I(2),I(L)),one)[1]);
      const v=sub(one,sq(I(z)))[0];
      if (v>0) {
        const beta=div(mul(j,I(z)),I(sqrtDown(v)))[1];
        const gamma=sub(mul(I(sqrtUp(middle[1])),I(beta)),half)[1];
        const denominator=sub(I(first[0]),I(gamma))[0];
        if (denominator>0) {
          const tail=div(mul(I(q[1]),I(first[1])),mul(Y,I(denominator)))[1];
          const check=upper(gap*add(mul(I(f[1]),I(first[2])),I(tail))[1]);
          if (check<1) return check;
        }
      }
    }
  }
  if (K>0) {
    const rate=sqrtDown(K);
    const denominator=add(I(first[0]),I(rate))[0];
    if (denominator>0) {
      const absolute=div(mul(I(q[1]),I(first[1])),mul(Y,I(denominator)))[1];
      const check=upper(gap*add(mul(I(f[1]),I(first[2])),I(absolute))[1]);
      if (check<1) return check;
    }
  }
  const second=meanLayer(first,middle,end,add(one,v2),q[1],panels);
  if (!second) return null;
  const mix=x=>add(mul(I(x),I(first[2])),mul(sub(one,I(x)),I(second[2])))[1];
  return upper(gap*Math.max(mix(f[0]),mix(f[1])));
}

function atanInverse(n) {
  const x=rational(1,n), minusSquare=neg(sq(x));
  let s=x, t=x;
  for (let k=1;k<16;k++) {
    t=mul(t,minusSquare);
    s=add(s,div(t,I(2*k+1)));
  }
  return expand(s,1e-20);
}
const pi=sub(mul(I(16),atanInverse(5)),mul(I(4),atanInverse(239)));
const projectionWeight=div(I(8),sq(pi));
function sinc(z) {
  // sinc is even and decreasing on [0,16/5].
  const at = x => {
    let term=1,s=1;
    for (let n=1;n<=15;n++) {
      term*=-(x*x)/((2*n)*(2*n+1));
      s+=term;
    }
    return expand(I(s),1e-13);
  };
  const hi=Math.max(Math.abs(z[0]),Math.abs(z[1]));
  const lo=z[0]<=0 && z[1]>=0 ? 0 : Math.min(Math.abs(z[0]),Math.abs(z[1]));
  if (!(hi<=3.2)) throw new Error("Sinc range");
  return [at(hi)[0],at(lo)[1]];
}

function frozenRadial(start,end,ratio,q,mode,panels,initialSlope) {
  const h=mul(half,log(ratio));
  const dt=upper(h[1]/panels);
  const scale=div([Math.max(0,h[0]),h[1]],mul(I(dt),I(panels)));
  const angle=div(I((4+5*mode*mode)/4),sq(I(q)));
  const radii=radiusBounds(start,end,panels);
  let solution=initialSlope===undefined ? [I(0),one] : [one,I(initialSlope)], compliance=I(0);
  for (let k=0;k<panels;k++) {
    const backwards=initialSlope===undefined;
    const K=mul(scale,sub(angle,mul(J,I(radii[backwards ? panels-k : k+1]))))[0];
    const pair=transfer(K,dt);
    if (!pair) return null;
    const [C,S]=pair, [w,v]=solution;
    const next=add(mul(C,w),mul(S,v));
    if (!(next[0]>0)) return null;
    if (!backwards) compliance=add(compliance,div(S,mul(w,next)));
    solution=[next,add(mul(mul(I(K),S),w),mul(C,v))];
  }
  const [w,v]=solution;
  return {F:compliance,c:div(one,w),T:div(v,w)};
}

function modalBound([[a,A],p,q,f],panels) {
  const y=sq([a,A]), Y=sub(one,y);
  const middle=affineRadius(y,div(f,p)), end=outerRadius(y,p,q,f);
  const v1=div(mul(Y,f),mul(y,p)), v2=div(mul(Y,sub(one,f)),mul(middle,q));
  const r1=add(one,v1), r2=add(one,v2);
  const [mu0,mu1]=pointSlopes(A);
  const first=frozenRadial(y,middle,r1,p[1],1,panels,mu1[0]);
  const high=frozenRadial(y,middle,r1,p[1],3,panels,mu1[0]);
  if (!first || !high) return null;
  const tail=frozenRadial(middle,end,r2,q[1],1,panels);
  const tailHigh=frozenRadial(middle,end,r2,q[1],3,panels);
  if (!tail || !tailHigh) return null;
  const minT=I(Math.min(first.T[0],high.T[0]));
  const H=add(minT,tail.T), H3=add(minT,tailHigh.T);
  if (!(H[0]>0 && H3[0]>0)) return null;

  // On the narrow arc, k(t)/sqrt(q) in normalized angular measure is
  // c3 + d cos(pi*rho*t/2) with d=4(c1-c3)/pi.
  const ratio=div(q,p);
  const rho=[ratio[0],Math.min(1,ratio[1])];
  if (rho[0]>rho[1]) return null;
  const r=mul(mul(pi,half),rho);
  const c=high.c, d=mul(div(I(4),pi),sub(first.c,c));
  const mean=sinc(r);
  const cosineSquare=mul(half,add(one,sinc(mul(I(2),r))));
  const norm=mul(q,add(add(sq(c),mul(I(2),mul(mul(c,d),mean))),mul(sq(d),cosineSquare)));
  const mixed=mul(half,add(sinc(sub(mul(pi,half),r)),sinc(add(mul(pi,half),r))));
  const eProjection=mul(I(2),mul(q,sq(add(mul(c,div(I(2),pi)),mul(d,mixed)))));
  const correction=add(div(norm,H3),mul(eProjection,sub(div(one,H),div(one,H3))));
  const compliance=add(mul(p,add(mul(projectionWeight,first.F),mul(sub(one,projectionWeight),high.F))),correction);
  const gap=sub(pointSlopes(a)[1],mu0)[1];
  return upper(gap*compliance[1]);
}

const mainBands=[
  [1/28,0.10,0.10],[0.10,0.20,0.16],[0.20,0.40,0.18],
  [0.40,0.60,0.20],[0.60,0.80,0.24],[0.80,0.90,0.14],[0.90,0.935,0.10],
];
const nearBands=[
  [1/28,0.30,0.07],[0.30,0.50,0.04],[0.50,0.70,0.025],
  [0.70,0.80,0.0125],[0.80,0.90,0.0035],[0.90,0.935,0.0012],
];
const positionals=process.argv.slice(2).filter(arg=>!arg.startsWith("--"));
const bandIndex=positionals[0]===undefined ? 4 : Number(positionals[0]);
const maxChecks=positionals[1]===undefined ? Infinity : Number(positionals[1]);
if (!Number.isInteger(bandIndex) || !mainBands[bandIndex] ||
    !(maxChecks===Infinity || Number.isSafeInteger(maxChecks) && maxChecks>0)) {
  throw new Error("Expected a band index from 0 to 6 and an optional positive box limit");
}
const [start,end,qmin]=mainBands[bandIndex];
const stretchOnly=process.argv.includes("--stretch-only");
const withModal=process.argv.includes("--modal");
const withRobin=process.argv.includes("--robin");
const box=[[lower(start),upper(end)],[0.5,1],[lower(qmin),1],[0,1]];
if (withRobin && bandIndex===0) {
  const [lo,hi]=box[0], cut=lower(0.9);
  let previous=lo;
  for (let i=1;i<=128;i++) {
    const next=i===128 ? hi : lo+(hi-lo)*i/128;
    if (!coreRobinBound([previous,next],[0.5,cut])) throw new Error("Core Robin strip");
    previous=next;
  }
  box[1][0]=cut;
}
const checkpoint=process.argv.find(arg=>arg.startsWith("--checkpoint="))?.slice("--checkpoint=".length);
const resume=process.argv.includes("--resume");
const state=resume ? JSON.parse(readFileSync(checkpoint,"utf8")) : null;
if (state && (state.bandIndex!==bandIndex || state.stretchOnly!==stretchOnly || Boolean(state.withModal)!==withModal ||
    Boolean(state.withRobin)!==withRobin)) throw new Error("Checkpoint parameters");
const results=state?.results ?? {checks:0,accepted:0,prior:0,infeasible:0,depth:0,upper:0};
const stack=state?.stack ?? [{box,depth:0}];
const stopAt=results.checks+maxChecks;
const save=()=> {
  if (checkpoint) writeFileSync(checkpoint,JSON.stringify({bandIndex,stretchOnly,withModal,withRobin,results,stack},null,2));
};
while (stack.length && results.checks<stopAt) {
  const {box, depth}=stack.pop();
  const [a,p,q,f]=box;
  if (p[1]<q[0]) { results.infeasible++; continue; }
  if (nearBands.some(([lo,hi,spread]) => a[0]>=upper(lo) && a[1]<=lower(hi) &&
      upper(p[1]-q[0])<=lower(spread))) { results.prior++; continue; }
  if (withRobin && coreRobinBound(a,p)) { results.prior++; continue; }
  if (a[0]>=upper(0.4) && a[1]<=lower(0.6) && p[0]>=upper(0.9) &&
      f[0]>=upper(0.35) && f[1]<=lower(0.92)) { results.prior++; continue; }
  if (results.checks>0 && results.checks%100000===0) {
    console.error(`Band ${bandIndex}: ${results.checks} checks, ${results.accepted} passed, a=${a[0]}, p=${p[0]}, q=${q[0]}, f=${f[0]}`);
    stack.push({box,depth});
    save();
    stack.pop();
  }
  results.checks++;
  const panels=depth<9 ? 2 : depth<15 ? 4 : depth<21 ? 8 : 16;
  let estimate=stretchOnly ? null : meanBound(box,panels);
  if (!(estimate!==null && estimate<1)) estimate=bound(box,panels);
  if (withModal && !(estimate!==null && estimate<1)) estimate=modalBound(box,panels);
  if (!(estimate!==null && estimate<1) && depth>=22) estimate=stretchOnly ? bound(box,32) : meanBound(box,32);
  if (Number.isFinite(estimate) && estimate>=0 && estimate<1) {
    results.accepted++;
    results.depth=Math.max(results.depth,depth);
    results.upper=Math.max(results.upper,estimate);
    continue;
  }
  if (depth>=48) {
    results.checks--;
    stack.push({box,depth});
    break;
  }
  const sizes=[(a[1]-a[0])*(2+1/a[0]+1/(1-a[1])),
    (p[1]-p[0])/p[0],(q[1]-q[0])/q[0],(f[1]-f[0])*1.7];
  const axis=sizes.reduce((best,v,i) => v>sizes[best] ? i : best,0);
  const [lo,hi]=box[axis], mid=(lo+hi)/2;
  const child=(range) => box.map((part,i) => i===axis ? range : part);
  stack.push({box:child([mid,hi]),depth:depth+1},{box:child([lo,mid]),depth:depth+1});
}
const leaves=results.accepted+results.prior+results.infeasible;
if (!stack.length && 2*leaves-1!==results.checks+results.prior+results.infeasible) {
  throw new Error("Subdivision tree count mismatch");
}
save();
console.log(JSON.stringify({bandIndex,gapChecks,...results,pending:stack.length,next:stack.at(-1)},null,2));
if (stack.length) process.exitCode=1;
