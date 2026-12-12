// Two piecewise linear barriers for arbitrary decreasing shell profiles.
// Floating point proposes the nodes. Only integer inequalities accept them.
import assert from "node:assert/strict";

const refine = process.argv.includes("--refine");
const scale = 1n << (refine ? 72n : 64n);
const floor = (n,d) => n/d - (n<0n && n%d!==0n ? 1n : 0n);
const ceil = (n,d) => -floor(-n,d);
const max = (a,b) => a>b ? a : b;
const min = (a,b) => a<b ? a : b;
const toFloat = x => Number(x)/Number(scale);
const node = x => BigInt(Math.round(x*2**44)) * (scale >> 44n);
const J = ceil(14681971n*scale,1000000n);

// Normalized Bessel series at squared argument J*t^2. The term magnitudes
// for both series decrease beyond index 18. Include the first omitted term.
function bessel(i,nu,N) {
  let lo=scale, hi=scale, sumLo=scale, sumHi=scale, derivativeLo=nu;
  for (let n=1n;n<=19n;n++) {
    const numerator=J*BigInt(i)**2n;
    const denominator=4n*BigInt(N)**2n*n*(n*scale+nu);
    lo=floor(lo*numerator,denominator);
    hi=ceil(hi*numerator,denominator);
    const lower=n%2n===0n ? lo : -hi;
    const upper=n%2n===0n ? hi : -lo;
    sumLo+=lower;
    if (n<19n) sumHi+=upper;
    derivativeLo+=floor((nu+2n*n*scale)*lower,scale);
  }
  return {sumLo,sumHi,derivativeLo};
}
assert(bessel(1,scale,1).sumHi<0n);
const nuLower=floor(2449489n*scale,1000000n);
assert(nuLower**2n<6n*scale**2n);
// Endpoint estimates used in the two analytic ranges of the note.
assert(J<15n*scale && 20000n*J<19981n*6n*nuLower);
assert(20n*betaLower(1,nuLower,1)>-scale);

function betaLower(i,nu,N) {
  const {sumLo,sumHi,derivativeLo}=bessel(i,nu,N);
  assert(sumLo>0n);
  const mu=floor(derivativeLo*scale,derivativeLo<0n ? sumLo : sumHi);
  return floor((mu+scale/2n)*BigInt(N),BigInt(i));
}

// Proposal for the forward slope and a directed integer check of its cubic minimum.
function forward(t,p) {
  const D=toFloat(J)+p*p+0.25/(t*t);
  const C=2.25/(t*t);
  const k=Math.max(1,Math.sqrt(D/(3*C)));
  return Math.min(0,k*(C*k*k-D));
}

function checkForward(r,p,q,N) {
  const rate=(p-q)*BigInt(N);
  const C=9n*scale**3n/(4n*r*r);
  const D=J+ceil(max(p*p,q*q),scale)+ceil(scale**3n,4n*r*r);
  assert(rate>=0n);
  if (D<=3n*C) assert(rate>=D-C);
  else assert(27n*C*rate**2n>=4n*D**3n);
}

function proposeBackward(l,r,p,q,g,h,N) {
  const lo=Math.min(g,h), hi=Math.max(g,h);
  const D=toFloat(J)+Math.max(p*p,q*q)+0.25/(l*l);
  const C=2.25/(r*r);
  const Z=D*hi-2*q;
  const X=Z*Math.max(Z>=0 ? hi : lo,0);
  const A=C*lo*lo, M=Math.min(0.75*lo/r,0.125);
  const k=A===0 ? 2 : Math.min(2,Math.max(1,Math.sqrt(Math.max(0,X-M)/(3*A))));
  const first=k*(X-A*k*k)-(k-1)*M;
  const last=X<=12*A ? 2*X-8*A-M : 2*Z/3*Math.sqrt(hi*Z/(3*C))-M;
  return 1+(q-p)*N*lo*lo+Math.max(first,last);
}

function checkBackward(l,r,p,q,g,h,N) {
  assert(g>0n && h>=0n && p>=q);
  const lo=min(g,h), hi=max(g,h);
  const C=9n*scale**3n/(4n*r*r);
  const D=J+ceil(max(p*p,q*q),scale)+ceil(scale**3n,4n*l*l);
  const Z=ceil(D*hi,scale)-2n*q;
  const X=ceil(Z*(Z>=0n ? hi : lo),scale);
  const A=C*lo*lo/(scale*scale);
  const M=min(3n*lo*scale/(4n*r),scale/8n);
  const R=(g-h)*BigInt(N)-scale+(p-q)*BigInt(N)*lo*lo/(scale*scale);
  // 1 <= k <= 2: maximize k(X-M) - A k^3 + M.
  const Y=X-M;
  if (Y<=3n*A) assert(R>=X-A);
  else if (Y>=12n*A) assert(R>=2n*X-8n*A-M);
  else assert(R>=M && 27n*A*(R-M)**2n>=4n*Y**3n);
  // k >= 2: use the endpoint if decreasing, else a global cubic maximum
  // retaining the common factor g. This also works at the terminal node g=0.
  if (X<=12n*A) assert(R>=2n*X-8n*A-M);
  else assert(R+M>=0n && 27n*C*(R+M)**2n*scale>=4n*hi*Z**3n);
}

function verifyBand(start,stop,N,p) {
  const step=scale/BigInt(N);
  p[start]=betaLower(start,nuLower,N);
  for (let i=start;i<N;i++) {
    const current=toFloat(p[i]), t=(i+1)/N;
    let next=current;
    for (let iter=0;iter<10;iter++) {
      const speed=forward(t,Math.max(Math.abs(current),Math.abs(next)));
      next=current+(speed-(refine ? 4e-7 : 2e-7))/N;
    }
    p[i+1]=node(next);
    checkForward(step*BigInt(i+1),p[i],p[i+1],N);
  }
  let h=0n, worst=0n;
  for (let i=N-1;i>=start;i--) {
    const v=toFloat(h);
    const rhs=x=>proposeBackward(i/N,(i+1)/N,toFloat(p[i]),toFloat(p[i+1]),x,v,N);
    let candidate=v;
    for (let iter=0;iter<10;iter++) candidate=v+(rhs(candidate)+(refine ? 4e-7 : 2e-7))/N;
    const g=node(candidate);
    checkBackward(step*BigInt(i),step*BigInt(i+1),p[i],p[i+1],g,h,N);
    if (i<stop) {
      const beta=betaLower(i+1,scale,N);
      worst=max(worst,ceil(max(g,h)*(p[i]-beta),scale));
    }
    h=g;
  }
  return worst;
}

function cover(N,initial,end,width) {
  assert(scale%BigInt(N)===0n && initial>0 && initial<end && end<N);
  const p=Array(N+1);
  let start=initial, bands=0, cells=0, maximum=0n;
  while (start<end) {
    const size=width ?? (start<N*0.65 ? 640 : start<N*0.83 ? 320 : 160);
    let stop=Math.min(end,start+size);
    let worst=verifyBand(start,stop,N,p);
    while (worst>=scale) {
      assert(stop-start>1,"Uncovered radius cell "+start);
      stop=start+Math.floor((stop-start)/2);
      worst=verifyBand(start,stop,N,p);
    }
    maximum=max(maximum,worst);
    cells+=N-start;
    bands++;
    start=stop;
  }
  assert(start===end && maximum<scale);
  console.log({N,initial,end,bands,cells,upperMillionths:Number(ceil(maximum*1000000n,scale))});
}

const factor=refine ? 2 : 1;
const base=32768*factor;
cover(base,Math.floor(base/28),Math.ceil(187*base/200),refine ? 960 : undefined);
for (const [size,left,right,width] of [[4,187,191,512],[16,191,195,1024],[64,195,197,2048]]) {
  const N=base*size;
  cover(N,Math.floor(left*N/200),Math.ceil(right*N/200),width*factor);
}
