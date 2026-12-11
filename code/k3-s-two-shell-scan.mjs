import { shellBound } from "./k3-s-shell-junction.mjs";

const j = 3.8317059702075125;
const bounds = [[1/28, 0.935], [0.5, 1], [0, 1], [0, 1]];

function slope(nu, x) {
  let term = 1, sum = 1, deriv = nu;
  for (let n = 1; n <= 24; n++) {
    term *= -(x*x/4)/(n*(n+nu));
    sum += term;
    deriv += (nu+2*n)*term;
  }
  return deriv/sum;
}

function evaluate([a,p,s,f], mode = "junction") {
  const q = p*s, area = 1-a*a;
  const middle = a*a+f*area/p;
  const mu = slope(Math.sqrt(6),a*j);
  const layers = [
    {q:p, width:Math.log1p(f*area/(p*a*a))/2},
    {q, width:Math.log1p((1-f)*area/(q*middle))/2},
  ];
  const delta = mu-slope(1,a*j);
  if (mode === "refined") return delta*shellBound(layers,a*j,mu,18,0.0005);
  const [h,l] = layers.map(layer => layer.width);
  const B = Math.sqrt(8)/Math.PI;
  const sinc = x => x === 0 ? 1 : Math.sin(x)/x;
  function radial(width, start, end, angular, robin) {
    const n = Math.ceil(width/Math.min(0.006,0.04/Math.sqrt(angular))), dt=width/n;
    let w=robin ? 1 : 0, v=robin ? mu : 1, I=0;
    for (let i=0;i<n;i++) {
      const t = i/n;
      const V = offset => angular-(j*a)**2*Math.exp(2*(start+(end-start)*(t+offset/n)));
      const k1=V(0)*w, w2=w+dt*v/2, k2=V(0.5)*w2;
      const v2=v+dt*k1/2, w3=w+dt*v2/2, k3=V(0.5)*w3;
      const v3=v+dt*k2/2, w4=w+dt*v3, k4=V(1)*w4;
      const v4=v+dt*k3;
      if (robin) I+=dt*(1/w**2+2/w2**2+2/w3**2+1/w4**2)/6;
      w+=dt*(v+2*v2+2*v3+v4)/6;
      if (!(w>0)) throw new Error("Nonpositive radial solution");
      v+=dt*(k1+2*k2+2*k3+k4)/6;
    }
    return robin ? {I,c:1/w,T:v/w} : v/w;
  }
  const first=radial(h,0,h,2.25/p**2,true), tail=radial(h,0,h,12.25/p**2,true);
  const outer1=radial(l,h+l,h,2.25/q**2,false), outer3=radial(l,h+l,h,12.25/q**2,false);
  if (mode === "scalar") return delta*(p*first.I+q*first.c**2/(first.T+outer1));
  const meanR=q*Math.sqrt(2/p)*sinc(Math.PI*s/2), normR=s*(1+sinc(Math.PI*s));
  const cross=Math.sqrt(s)*(sinc(Math.PI*(s-1)/2)+sinc(Math.PI*(s+1)/2));
  const c=tail.c, d=(first.c-c)*B*Math.sqrt(p);
  const k2=c*c*q+2*c*d*meanR+d*d*normR;
  const kE=c*B*Math.sqrt(q)+d*cross, kR=c*meanR+d*normR;
  const g=tail.T+outer3, g1=tail.T+outer1, adjust=1/g1-1/g;
  const rGr=normR/g+adjust*cross**2, kGr=kR/g+adjust*kE*cross;
  const drop=tail.T-first.T, denominator=1-drop*rGr;
  if (Math.min(g,g1,denominator)<=0) throw new Error("Nonpositive Schur pivot");
  const inner=p*(B*B*first.I+(1-B*B)*tail.I);
  const outer=k2/g+adjust*kE**2+drop*kGr**2/denominator;
  return delta*(inner+outer);
}

let state = 0x77037577;
function rand() {
  state ^= state << 13; state ^= state >>> 17; state ^= state << 5;
  return (state >>> 0)/4294967296;
}
const count = Number(process.argv[2] ?? 12000);
let best = [], failures = 0, attempted = 0;
function tryBoxPoint(point) {
  try {
    const value = evaluate(point);
    if (!Number.isFinite(value)) throw new Error("Nonfinite result");
    if (best.length < 8 || value > best.at(-1).value) {
      best.push({point,value});
      best.sort((x,y) => y.value-x.value);
      best = best.slice(0,8);
    }
  } catch {
    failures++;
  }
}
for (let i=0;i<count;i++) {
  const parameters = bounds.map(([lo,hi]) => lo+(hi-lo)*rand());
  if (i%3 === 1) parameters[0] = 0.935-(0.935-1/28)*rand()**4;
  if (i%3 === 2) parameters[1] = 1-0.5*rand()**4;
  if (parameters[2]*parameters[1] >= 0.09) { attempted++; tryBoxPoint(parameters); }
}
const scanned = best[0];
for (const { point: start } of [...best]) {
  let point = start, value = evaluate(point);
  for (let step = 1/8; step > 1e-7; step /= 2) {
    for (let sweep=0;sweep<6;sweep++) {
      for (let axis=0;axis<4;axis++) {
        for (const sign of [-1,1]) {
          const candidate = [...point];
          const [lo,hi] = bounds[axis];
          candidate[axis] = Math.max(lo+1e-7,Math.min(hi-1e-7,point[axis]+sign*step));
          try {
            const trial = evaluate(candidate);
            if (trial > value) { point = candidate; value = trial; }
          } catch { /* The floating-point solver can reject very thin bands. */ }
        }
      }
    }
  }
  tryBoxPoint(point);
}
const winner = best[0];
if (!winner) throw new Error("No valid scan results");
const [a,p,s,f] = winner.point;
console.log(JSON.stringify({count,attempted,failures,scanned,winner:{
  a,p,q:p*s,f, value:winner.value,
  refined:evaluate(winner.point,"refined"), scalar:evaluate(winner.point,"scalar"),
}},null,2));
