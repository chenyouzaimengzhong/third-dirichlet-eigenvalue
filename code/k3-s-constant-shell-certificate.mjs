// Directed fixed-point bounds for threefold stars with nearly constant outer occupation.
// See the research note for the normalized compliance and comparison argument.

const unit = 10n ** 20n;
const floor = (n, d) => n / d - (n < 0n && n % d !== 0n ? 1n : 0n);
const ceil = (n, d) => -floor(-n, d);
const point = n => [n, n];
const fraction = (n, d = 1) => [floor(BigInt(n) * unit, BigInt(d)), ceil(BigInt(n) * unit, BigInt(d))];
const min = (a, b) => a < b ? a : b;
const max = (a, b) => a > b ? a : b;
const add = ([a, b], [c, d]) => [a + c, b + d];
const neg = ([a, b]) => [-b, -a];
const sub = (a, b) => add(a, neg(b));

function mul([a, b], [c, d]) {
  const values = [a * c, a * d, b * c, b * d];
  return [floor(values.reduce(min), unit), ceil(values.reduce(max), unit)];
}

function div(a, [b, c]) {
  if (c < 0n) return div(neg(a), [-c, -b]);
  if (b <= 0n) throw new Error("Interval denominator is not positive");
  return mul(a, [floor(unit * unit, c), ceil(unit * unit, b)]);
}

const sq = a => mul(a, a);
const divInt = ([a, b], n) => [floor(a, BigInt(n)), ceil(b, BigInt(n))];
const zero = point(0n);
const one = point(unit);
const two = point(2n * unit);
const four = point(4n * unit);
const quarter = fraction(1, 4);
const angle = fraction(9, 4);
const remainder = fraction(1, 10n ** 14n)[1];
const j = [fraction(383170597, 100000000)[0], fraction(383170598, 100000000)[1]];
const J = sq(j);
const nu = [fraction(244948974, 100000000)[0], fraction(244948975, 100000000)[1]];

function assert(ok, message) {
  if (!ok) throw new Error(message);
}

function allowError([a, b]) {
  return [a - remainder, b + remainder];
}

// Here 1 <= x <= 2. Powers of (x-1)/(x+1) stay below (1/3)^(2n+1).
function nearLog(x) {
  const z = div(sub(x, one), add(x, one));
  const z2 = sq(z);
  let term = z;
  let sum = zero;
  for (let n = 0; n <= 18; n++) {
    sum = add(sum, divInt(term, 2 * n + 1));
    term = mul(term, z2);
  }
  return allowError(mul(two, sum));
}

const logTwo = nearLog(two);
const logCache = new Map();
function logPoint(x) {
  if (x === unit) return zero;
  if (!logCache.has(x)) {
    let r = point(x);
    let shifts = 0;
    while (r[0] >= 2n * unit) {
      r = divInt(r, 2);
      shifts++;
    }
    assert(r[0] >= unit, "Expected log argument above one");
    logCache.set(x, add(nearLog(r), mul(fraction(shifts), logTwo)));
  }
  return logCache.get(x);
}

function exponential(x) {
  assert(x[0] >= 0n && x[1] <= quarter[1], "Exponential series range");
  let term = one;
  let sum = one;
  for (let n = 1; n <= 12; n++) {
    term = divInt(mul(term, x), n);
    sum = add(sum, term);
  }
  return allowError(sum);
}

// J_nu(x) and x J'_nu(x) after removing their common positive leading factor.
function besselSeries(order, z) {
  let term = one;
  let value = one;
  let derivative = order;
  for (let n = 1; n <= 18; n++) {
    term = div(mul(term, neg(z)), mul(fraction(n), add(order, fraction(n))));
    value = add(value, term);
    derivative = add(derivative, mul(add(order, fraction(2 * n)), term));
  }
  return { value: allowError(value), derivative: allowError(derivative) };
}

assert(besselSeries(one, divInt(sq(point(j[0])), 4)).value[0] > 0n, "Lower zero bracket");
assert(besselSeries(one, divInt(sq(point(j[1])), 4)).value[1] < 0n, "Upper zero bracket");
assert(sq(point(nu[0]))[1] < 6n * unit && sq(point(nu[1]))[0] > 6n * unit, "Order bracket");

const slopes = new Map();
function slope(a, upper) {
  const key = `${a}:${upper}`;
  if (!slopes.has(key)) {
    const n = point(nu[upper ? 1 : 0]);
    const x = mul(point(j[upper ? 0 : 1]), point(a));
    const { value, derivative } = besselSeries(n, divInt(sq(x), 4));
    slopes.set(key, div(derivative, value)[upper ? 1 : 0]);
  }
  return slopes.get(key);
}

// S'(z) and the divided difference of S between z and z0, with
// S(z) = sum (-z)^n / (n! (n+1)!). Both quantities increase with each argument.
function derivativeAndDifference(z, z0) {
  let derivative = zero;
  let difference = zero;
  let homogeneous = one;
  let zn = one;
  let z0n = one;
  let factorials = 1n;
  for (let n = 1; n <= 18; n++) {
    factorials *= BigInt(n * (n + 1));
    const factor = n % 2 === 0 ? 1 : -1;
    derivative = add(derivative, div(mul(fraction(factor * n), zn), fraction(factorials)));
    difference = add(difference, div(mul(fraction(factor), homogeneous), fraction(factorials)));
    zn = mul(zn, z);
    z0n = mul(z0n, z0);
    homogeneous = add(mul(z, homogeneous), z0n);
  }
  return { derivative: allowError(derivative), difference: allowError(difference) };
}

const normalizedGaps = new Map();
function normalizedGap(a, A) {
  const key = `${a}:${A}`;
  if (!normalizedGaps.has(key)) {
    const core = sq([a, A]);
    const z0 = divInt(J, 4);
    const z = mul(core, z0);
    const low = derivativeAndDifference(point(z[0]), point(z0[0]));
    const high = derivativeAndDifference(point(z[1]), point(z0[1]));
    const sPrime = [low.derivative[0], high.derivative[1]];
    const average = [low.difference[0], high.difference[1]];
    const mu = [slope(A, false), slope(a, true)];
    const gap = add(mul(sub(mu, one), sub(one, core)), mul(mul(two, core), div(sPrime, average)));
    normalizedGaps.set(key, gap[1]);
  }
  return normalizedGaps.get(key);
}

const panels = 64;
const step = fraction(1, panels);

function constantTransfer(K, duration = step) {
  const z = mul(K, sq(duration));
  assert(z[0] >= -quarter[1] && z[1] <= quarter[1], "Transfer series range");
  let c = one;
  let s = one;
  let ct = one;
  let st = one;
  for (let n = 1; n <= 6; n++) {
    ct = divInt(mul(ct, z), (2 * n - 1) * (2 * n));
    st = divInt(mul(st, z), (2 * n) * (2 * n + 1));
    c = add(c, ct);
    s = add(s, st);
  }
  const sinc = allowError(s);
  return { C: allowError(c), S: mul(duration, sinc), sinc };
}

let transfers = 0;
function certify(a, A, p, P, spread) {
  const a2 = sq(point(a));
  const A2 = sq(point(A));
  const vMin = div(sub(one, A2), mul(point(P), A2))[0];
  const vMax = div(sub(one, a2), mul(point(p), a2))[1];
  const h = [divInt(logPoint(unit + vMin), 2)[0], divInt(logPoint(unit + vMax), 2)[1]];
  const scale = div(divInt(logPoint(unit + vMin), 2), mul(a2, point(vMin)))[1];
  const occupationRatio = div(point(min(unit, p + spread)), point(p))[1];
  const weightedScale = ceil(scale * occupationRatio, unit);
  const D = normalizedGap(a, A);
  const exponentStep = exponential(divInt(point(2n * h[1]), panels))[1];
  const angleLower = div(angle, sq(point(min(unit, P + spread))))[0];
  let u = mul(h, point(slope(A, false)))[0];
  let radiusSquared = A2[1];
  let inverseSquare = unit;
  let integral = 0n;
  for (let i = 0; i < panels; i++) {
    transfers++;
    radiusSquared = ceil(radiusSquared * exponentStep, unit);
    const raw = angleLower - ceil(J[1] * radiusSquared, unit);
    const K = point(mul(sq(h), point(raw))[0]);
    const { C, S } = constantTransfer(K);
    const w = add(C, mul(point(u), S));
    if (w[0] <= 0n) return false;
    integral += div(mul(point(inverseSquare), S), w)[1];
    if (mul(point(D), mul(point(weightedScale), point(integral)))[1] >= unit) return false;
    u = div(add(mul(K, S), mul(point(u), C)), w)[0];
    inverseSquare = div(point(inverseSquare), sq(w))[1];
  }
  return true;
}

let accepted = 0;
let depthUsed = 0;
function verify(a, A, p, P, spread, depth = 0) {
  if (certify(a, A, p, P, spread)) {
    accepted++;
    depthUsed = Math.max(depthUsed, depth);
    return;
  }
  assert(depth < 24, `Unverified box ${a}:${A}, ${p}:${P}`);
  if (5n * (A - a) > P - p) {
    const middle = (a + A) / 2n;
    verify(a, middle, p, P, spread, depth + 1);
    verify(middle, A, p, P, spread, depth + 1);
  } else {
    const middle = (p + P) / 2n;
    verify(a, A, p, middle, spread, depth + 1);
    verify(a, A, middle, P, spread, depth + 1);
  }
}

const aStep = fraction(1, 20)[0];
const bands = [
  [fraction(3, 10), fraction(7, 100)],
  [fraction(1, 2), fraction(4, 100)],
  [fraction(7, 10), fraction(25, 1000)],
  [fraction(4, 5), fraction(125, 10000)],
  [fraction(9, 10), fraction(35, 10000)],
  [fraction(187, 200), fraction(12, 10000)],
];
function nearlyConstantShells() {
  let aStart = fraction(1, 28)[0];
  for (const [end, spreadInterval] of bands) {
    const aEnd = end[1];
    const spread = spreadInterval[1];
    const startP = fraction(1, 2)[0] - spread;
    const previous = accepted;
    for (let a = aStart; a < aEnd; a += aStep) {
      verify(a, min(a + aStep, aEnd), startP, unit, spread);
    }
    console.log(`Core radius through ${Number(aEnd) / Number(unit)}, spread ${Number(spread) / Number(unit)}: ${accepted - previous} boxes`);
    aStart = aEnd;
  }
  console.log(`Shells verified: ${accepted} boxes, ${transfers} transfers, maximum subdivision depth ${depthUsed}`);
}

function sqrtFloor(n) {
  if (n <= 1n) return n;
  let x = 1n << BigInt(Math.ceil(n.toString(2).length / 2));
  for (;;) {
    const next = (x + n / x) / 2n;
    if (next >= x) return x;
    x = next;
  }
}

function sqrt([a, b]) {
  assert(a >= 0n, "Square-root interval is not nonnegative");
  const lo = sqrtFloor(a * unit);
  const hi = sqrtFloor(b * unit);
  return [lo, hi * hi === b * unit ? hi : hi + 1n];
}

function layerEndpoint(core, scaledArea) {
  const affine = r => add(point(r), mul(sub(one, point(r)), scaledArea));
  const atLow = affine(core[0]);
  const atHigh = affine(core[1]);
  return [min(atLow[0], atHigh[0]), max(atLow[1], atHigh[1])];
}

function layerBounds(core, yEnd, delta, occupation, u, inverseSquare, cells) {
  const h = [divInt(logPoint(unit + delta[0]), 2)[0], divInt(logPoint(unit + delta[1]), 2)[1]];
  const time = [max(0n, divInt(h, cells)[0]), divInt(h, cells)[1]];
  const v = delta[0];
  const scale = v === 0n ? div(one, mul(two, point(core[0])))[1]
    : min(div(one, mul(two, point(core[0])))[1], div(logPoint(unit + v), mul(mul(two, point(core[0])), point(v)))[1]);
  const ratio = div(point(yEnd[1]), point(core[1]))[1];
  const radiusExponent = divInt(logPoint(max(unit, ratio)), cells);
  if (radiusExponent[1] > quarter[1]) return null;
  const radiusStep = exponential([max(0n, radiusExponent[0]), radiusExponent[1]])[1];
  const angleLower = div(angle, sq(point(occupation[1])))[0];
  let integral = 0n;
  let radius = core[1];
  const timeSquareUpper = sq(point(time[1]))[1];

  for (let i = 0; i < cells; i++) {
    transfers++;
    radius = ceil(radius * radiusStep, unit);
    const K = point(angleLower - ceil(J[1] * radius, unit));
    if (max(K[0], -K[0]) * timeSquareUpper > quarter[1] * unit) return null;
    const low = constantTransfer(K, point(time[0]));
    const high = constantTransfer(K, point(time[1]));
    const wLow = add(low.C, mul(point(u), low.S));
    const wHigh = add(high.C, mul(point(u), high.S));
    if (wLow[0] <= 0n || wHigh[0] <= 0n) return null;
    const dLow = add(mul(K, low.S), mul(point(u), low.C));
    const dHigh = add(mul(K, high.S), mul(point(u), high.C));
    let wMin = min(wLow[0], wHigh[0]);
    if (K[0] > 0n && dLow[0] < 0n && dHigh[1] > 0n) {
      const turningHeight = sub(one, div(sq(point(u)), K));
      if (turningHeight[0] <= 0n) return null;
      wMin = min(wMin, sqrt(turningHeight)[0]);
    }
    const sincMax = max(low.sinc[1], high.sinc[1]);
    integral += divInt(div(mul(point(inverseSquare), point(sincMax)), point(wMin)), cells)[1];
    u = min(div(dLow, wLow)[0], div(dHigh, wHigh)[0]);
    inverseSquare = div(point(inverseSquare), sq(point(wMin)))[1];
  }
  return { yEnd, u, inverseSquare, integral: ceil(scale * integral, unit) };
}

function firstLayer(a, A, occupation, share, cells = panels) {
  const core = sq([a, A]);
  const Y = sub(one, core);
  const scaledArea = div(share, occupation);
  const yEnd = layerEndpoint(core, scaledArea);
  const result = layerBounds(core, yEnd, div(mul(Y, scaledArea), core), occupation, slope(A, false), unit, cells);
  return result && { ...result, Y };
}

function tailCompliance(first, share, cap) {
  const { yEnd, u, inverseSquare, Y } = first;
  const remaining = mul(Y, sub(one, share))[1];
  const L = div(mul(J, point(remaining)), mul(fraction(3), sqrt(mul(fraction(3), sub(fraction(9), sq(point(cap)))))))[1];
  if (L >= unit) return null;
  const z = point(2n * L - unit);
  const beta = z[0] < 0n ? mul(j, z)[1] : div(mul(j, z), sqrt(sub(one, sq(z))))[1];
  const gamma = mul(sqrt(yEnd), point(beta))[1] - fraction(1, 2)[0];
  let absolute = u > gamma ? div(mul(point(inverseSquare), point(cap)), mul(point(Y[0]), point(u - gamma)))[1] : null;
  const tailRadius = add(point(yEnd[1]), div(point(remaining), point(cap)))[1];
  const K = div(angle, sq(point(cap)))[0] - ceil(J[1] * tailRadius, unit);
  let perShare = null;
  if (K > 0n) {
    const root = sqrt(point(K))[0];
    const gap = u + root;
    const minHeightSquare = sub(one, div(sq(point(min(u, 0n))), point(K)))[0];
    if (gap > 0n) {
      const bound = div(mul(point(inverseSquare), point(cap)), mul(point(Y[0]), point(gap)))[1];
      absolute = absolute === null ? bound : min(absolute, bound);
    }
    if (minHeightSquare > 0n) {
      perShare = div(point(inverseSquare), mul(mul(two, point(yEnd[0])), point(minHeightSquare)))[1];
    }
  }
  return { absolute, perShare };
}

function strongDropBound(core, occupation, share, cap, increasingGap) {
  const [a, A] = core;
  const first = firstLayer(a, A, occupation, share);
  if (!first) return false;
  const tail = tailCompliance(first, share, cap);
  if (!tail) return false;
  const { absolute, perShare } = tail;
  if (absolute === null && perShare === null) return false;
  const firstMax = ceil(share[1] * first.integral, unit);
  let sum;
  if (absolute === null) sum = max(first.integral * share[0] + perShare * (unit - share[0]), first.integral * share[1] + perShare * (unit - share[1]));
  else if (perShare === null) sum = unit * (firstMax + absolute);
  else {
    const at = f => first.integral * f + min(absolute * unit, perShare * (unit - f));
    sum = max(at(share[0]), at(share[1]));
    if (perShare > 0n) {
      const cutLow = unit - ceil(absolute * unit, perShare);
      const cutHigh = unit - floor(absolute * unit, perShare);
      if (cutHigh >= share[0] && cutLow <= share[1]) {
        sum = max(sum, first.integral * min(cutHigh, share[1]) + absolute * unit);
      }
    }
  }
  return normalizedGap(increasingGap ? A : a, A) * sum < unit ** 3n;
}

function verifyDrop(box, cap, increasingGap, depth = 0) {
  if (strongDropBound(box[0], box[1], box[2], cap, increasingGap)) {
    accepted++;
    depthUsed = Math.max(depthUsed, depth);
    return;
  }
  assert(depth < 32, `Unverified drop box ${box.map(range => range.join(":")).join(", ")}`);
  const [a] = box[0];
  const shareWeight = a >= fraction(1, 10)[0] ? fraction(7, 10)[0]
    : max(fraction(7, 10)[0], min(40n * unit, div(fraction(7, 100), point(sq(point(a))[0] + box[2][0]))[1]));
  const widths = box.map(([lo, hi], i) => i === 0 ? max(3n * (hi - lo), 9n * unit * (hi - lo) / (10n * a)) : i === 1 ? hi - lo : shareWeight * (hi - lo) / unit);
  const axis = widths.reduce((largest, value, i) => value > widths[largest] ? i : largest, 0);
  const [lo, hi] = box[axis];
  const mid = (lo + hi) / 2n;
  const low = [...box];
  const high = [...box];
  low[axis] = [lo, mid];
  high[axis] = [mid, hi];
  verifyDrop(low, cap, increasingGap, depth + 1);
  verifyDrop(high, cap, increasingGap, depth + 1);
}

function strongDropShells(dropBands, increasingGap = false) {
  for (const [start, end, ceiling] of dropBands) {
    const previous = accepted;
    const aEnd = end[1];
    for (let a = start[0]; a < aEnd; a += aStep) {
      verifyDrop([[a, min(a + aStep, aEnd)], [fraction(1, 2)[0], unit], [0n, unit]], ceiling[1], increasingGap);
    }
    console.log(`Drop cores through ${Number(aEnd) / Number(unit)}, cap ${Number(ceiling[1]) / Number(unit)}: ${accepted - previous} boxes`);
  }
  console.log(`Drop shells verified: ${accepted} boxes, ${transfers} transfers, maximum subdivision depth ${depthUsed}`);
}

function verifyIncreasingGap(start, end) {
  function muZero(a, upper) {
    const x = mul(point(a), point(j[upper ? 0 : 1]));
    const { value, derivative } = besselSeries(one, divInt(sq(x), 4));
    return div(derivative, value)[upper ? 1 : 0];
  }
  let checked = 0;
  const width = fraction(1, 2000)[0];
  for (let a = start; a < end; a += width) {
    const A = min(a + width, end);
    const core = sq([a, A]);
    const Y = sub(one, core);
    const mu1 = [slope(A, false), slope(a, true)];
    const mu0 = [muZero(A, false), muZero(a, true)];
    const largeBracket = add(mul(Y, add(mu1, mu0)), mul(two, core));
    const derivative = sub(mul(fraction(5), Y), mul(sub(mu1, mu0), largeBracket));
    assert(derivative[0] > 0n, "The normalized slope gap may fail to increase");
    checked++;
  }
  console.log(`Increasing normalized slope gap verified: ${checked} intervals`);
}

function twoPlateauBound(box) {
  const [[a, A], firstOccupation, secondOccupation, share] = box;
  const first = firstLayer(a, A, firstOccupation, share, 16);
  if (!first) return false;

  const inverseFirst = div(one, firstOccupation);
  const inverseSecond = div(one, secondOccupation);
  const totalAt = f => add(mul(point(f), inverseFirst), mul(sub(one, point(f)), inverseSecond));
  const lo = totalAt(share[0]);
  const hi = totalAt(share[1]);
  const end = layerEndpoint(sq([a, A]), [min(lo[0], hi[0]), max(lo[1], hi[1])]);
  const delta = div(mul(first.Y, div(sub(one, share), secondOccupation)), first.yEnd);
  const gap = normalizedGap(a, A);
  for (const cells of [1, 16]) {
    const second = layerBounds(first.yEnd, end, delta, secondOccupation, first.u, first.inverseSquare, cells);
    if (second) {
      const mix = f => f * first.integral + (unit - f) * second.integral;
      if (gap * max(mix(share[0]), mix(share[1])) < unit ** 3n) return true;
    }
  }
  return false;
}

function verifyTwoPlateaus(box, depth = 0) {
  if (box[1][1] < box[2][0]) return;
  if (twoPlateauBound(box)) {
    accepted++;
    depthUsed = Math.max(depthUsed, depth);
    return;
  }
  assert(depth < 27, `Unverified two-plateau box ${box.map(range => range.join(":")).join(", ")}`);
  const weights = [80n, 20n, 24n, 9n];
  const widths = box.map(([lo, hi], i) => weights[i] * (hi - lo));
  const axis = widths.reduce((largest, value, i) => value > widths[largest] ? i : largest, 0);
  const [lo, hi] = box[axis];
  const mid = (lo + hi) / 2n;
  const left = [...box];
  const right = [...box];
  left[axis] = [lo, mid];
  right[axis] = [mid, hi];
  verifyTwoPlateaus(left, depth + 1);
  verifyTwoPlateaus(right, depth + 1);
}

function twoPlateauShells(start, end) {
  verifyTwoPlateaus([
    [start[0], end[1]], [fraction(9, 10)[0], unit],
    [fraction(1, 5)[0], unit], [fraction(7, 20)[0], fraction(23, 25)[1]],
  ]);
  console.log(`Two-plateau shells verified: ${accepted} boxes, ${transfers} transfers, maximum subdivision depth ${depthUsed}`);
}

// Exact two-layer Schur formula for the angular energy with its tail
// lowered to mode three. Coefficients are enclosed by energy comparison.
const half = fraction(1,2);

function piInterval() {
  function atanInverse(n) {
    let sum = zero;
    for (let k=0; k<18; k++) {
      sum = add(sum,fraction((-1)**k,BigInt(2*k+1)*BigInt(n)**BigInt(2*k+1)));
    }
    const tail = fraction(1,37n*BigInt(n)**37n)[1];
    return [sum[0],sum[1]+tail];
  }
  return sub(mul(fraction(16),atanInverse(5)),mul(four,atanInverse(239)));
}
const pi = piInterval();

function sinc(z) {
  assert(max(-z[0],z[1])<=fraction(16,5)[0],"Sinc series range");
  let term = one, result = one;
  for (let n=1; n<=16; n++) {
    term = divInt(mul(neg(term), sq(z)), (2*n)*(2*n+1));
    result = add(result,term);
  }
  return allowError(result);
}

function endpointCoefficients(left, ratio, q, mode, cells) {
  const h = divInt([logPoint(ratio[0])[0],logPoint(ratio[1])[1]],2);
  const time = point(divInt(h,cells)[1]);
  const totalTime = mul(time,fraction(cells));
  const rescale = div(h,totalTime);
  const angleMode = div(fraction(4+5*mode*mode,4),sq(q));
  const radiusStep = exponential(divInt([logPoint(ratio[0])[0],logPoint(ratio[1])[1]],cells));
  let radius = left;
  let c = one, dc = zero, s = zero, ds = one;
  for (let i=0; i<cells; i++) {
    const next = mul(radius,radiusStep);
    const range = mul(rescale,sub(angleMode,mul(J,[radius[0],next[1]])));
    const V = point(range[0]);
    if (mul(V,sq(totalTime))[0]<=-9n*unit) return null;
    if (max(-V[0],V[0])*sq(time)[1] > quarter[1]*unit) return null;
    const {C,S} = constantTransfer(V,time);
    const derivative = mul(V,S);
    [c,dc] = [add(mul(C,c),mul(S,dc)),add(mul(derivative,c),mul(C,dc))];
    [s,ds] = [add(mul(C,s),mul(S,ds)),add(mul(derivative,s),mul(C,ds))];
    radius = next;
  }
  if (s[0]<=0n) return null;
  return [div(c,s),neg(div(one,s)),div(ds,s)];
}

function twoJunctionEnclosure(box, cells) {
  const [[a,A],p,q,f] = box;
  const y = sq([a,A]), Y = sub(one,y);
  const d1 = div(mul(Y,f),p), d2 = div(mul(Y,sub(one,f)),q);
  // Use separate thickness enclosures to avoid subtracting correlated endpoints.
  const middle = add(y,d1);
  const mu = [slope(A,false),slope(a,true)];
  const ratio1 = add(one,div(d1,y)), ratio2 = add(one,div(d2,middle));
  const layers = [[y,ratio1,p],[middle,ratio2,q]];
  const modes = layers.map(([left,ratio,occupation]) => [1,3].map(mode =>
    endpointCoefficients(left,ratio,occupation,mode,cells)));
  if (modes.flat().some(value => value === null)) return null;
  const [[inner1,inner3],[outer1,outer3]] = modes;
  const extract = ([A0,B,C]) => {
    const S = add(A0,point(mu[0]));
    if (S[0]<=0n) return null;
    const F = div(one,S);
    return {F,c:mul(neg(B),F), T:sub(C,mul(sq(B),F))};
  };
  const first = extract(inner1), tail = extract(inner3);
  if (!first || !tail) return null;

  const rho = div(q,p);
  const P = mul(pi,half);
  const b = div(sqrt(fraction(8)),pi);
  const prob = sq(b);
  // r is the wide first mode restricted to the narrow arc.
  const meanR = mul(mul(q,sqrt(div(two,p))),sinc(mul(P,rho)));
  const normR = mul(rho,add(one,sinc(mul(pi,rho))));
  const cross = mul(sqrt(rho),add(sinc(mul(P,sub(rho,one))),sinc(mul(P,add(rho,one)))));
  const meanE = mul(b,sqrt(q));
  const c = tail.c, d = mul(sub(first.c,c),mul(b,sqrt(p)));
  const normK = add(add(mul(sq(c),q),mul(two,mul(mul(c,d),meanR))),mul(sq(d),normR));
  const dotKE = add(mul(c,meanE),mul(d,cross));
  const dotKR = add(mul(c,meanR),mul(d,normR));

  // G = h I with the first outer direction replaced by h1.
  const h = add(tail.T,outer3[0]), h1 = add(tail.T,outer1[0]);
  if (min(h[0],h1[0])<=0n) return null;
  const adjust = sub(div(one,h1),div(one,h));
  const kGk = add(div(normK,h),mul(adjust,sq(dotKE)));
  const kGr = add(div(dotKR,h),mul(adjust,mul(dotKE,cross)));
  const rGr = add(div(normR,h),mul(adjust,sq(cross)));
  const gapT = sub(tail.T,first.T);
  const denominator = sub(one,mul(gapT,rGr));
  if (denominator[0]<=0n) return null;
  const inner = mul(p,add(mul(prob,first.F),mul(sub(one,prob),tail.F)));
  const outer = add(kGk,div(mul(gapT,sq(kGr)),denominator));
  const normalized = add(inner,outer);
  return mul(div(point(normalizedGap(a,A)),Y),normalized)[1];
}

function certifyJunctionNeighborhood() {
  const boxCount = [16,8,16,12];
  const bounds = [[fraction(9349,10000)[0],fraction(187,200)[1]], [fraction(9999,10000)[0],unit],
    [fraction(61,100)[0],fraction(62,100)[1]],[fraction(82,100)[0],fraction(84,100)[1]]];
  let boxes = 0, upper = 0n;
  function grid(box) {
    if (box.length === bounds.length) {
      const bound = twoJunctionEnclosure(box,16);
      assert(bound !== null && bound < unit, `Unverified junction box ${box.map(range=>range.join(":")).join(", ")}; upper ${bound}`);
      boxes++;
      upper = max(upper,bound);
      return;
    }
    const axis = box.length;
    const [lo,hi] = bounds[axis], n = BigInt(boxCount[axis]);
    for (let i=0n;i<n;i++) grid([...box,[lo+floor(i*(hi-lo),n), lo+ceil((i+1n)*(hi-lo),n)]]);
  }
  grid([]);
  console.log(`Two-layer junction neighborhood: ${boxes} boxes, upper ${ceil(upper,unit/1000000n)}/1000000`);
}

function certifyJunctionSeed() {
  const box = [[74,76],[91,93],[39,41],[59,61]].map(([lo,hi]) => [
    fraction(lo,100)[0],fraction(hi,100)[1],
  ]);
  let boxes = 0, upper = 0n;
  function visit(current, depth) {
    const bound = twoJunctionEnclosure(current,16);
    if (bound !== null && bound < unit) {
      boxes++;
      upper = max(upper,bound);
      return;
    }
    assert(depth < 30,"Seed subdivision exhausted");
    const widths = current.map(([lo,hi]) => hi-lo);
    const axis = widths.reduce((best,width,i) => width > widths[best] ? i : best,0);
    const [lo,hi] = current[axis], mid = (lo+hi)/2n;
    for (const endpoints of [[lo,mid],[mid,hi]]) {
      const child = [...current];
      child[axis] = endpoints;
      visit(child,depth+1);
    }
  }
  visit(box,0);
  console.log(`Junction seed: ${boxes} boxes, upper ${ceil(upper,unit/1000000n)}/1000000`);
}

function complianceRange(a, widths, profile) {
  const y0 = sq(a);
  const mean = profile.reduce((total, q, i) => add(total, mul(q, widths[i])), zero);
  const span = div(sub(one, y0), mean);
  const cells = 192;
  let y = y0;
  let u = [slope(a[1], false), slope(a[0], true)];
  let heightInverse = one;
  let integral = zero;
  for (const [index, q] of profile.entries()) {
    const start = y;
    const width = mul(widths[index], span);
    for (let i = 1; i <= cells; i++) {
      const end = add(start, mul(width, fraction(i, cells)));
      const v = div(end, y);
      const duration = [divInt(logPoint(v[0]), 2)[0], divInt(logPoint(v[1]), 2)[1]];
      const angular = div(angle, sq(q));
      const kLow = sub(angular, mul(J, end))[0];
      const kHigh = sub(angular, mul(J, y))[1];
      const lower = constantTransfer(point(kLow), duration);
      const upper = constantTransfer(point(kHigh), duration);
      const wLow = add(lower.C, mul(point(u[0]), lower.S));
      const wHigh = add(upper.C, mul(point(u[1]), upper.S));
      assert(wLow[0] > 0n && wHigh[0] > 0n, "A trial profile failed the positive comparison");
      const increase = [div(upper.S, wHigh)[0], div(lower.S, wLow)[1]];
      integral = add(integral, mul(q, mul(heightInverse, increase)));
      heightInverse = div(heightInverse, sq([wLow[0], wHigh[1]]));
      const dLow = add(mul(point(kLow), lower.S), mul(point(u[0]), lower.C));
      const dHigh = add(mul(point(kHigh), upper.S), mul(point(u[1]), upper.C));
      u = [div(dLow, wLow)[0], div(dHigh, wHigh)[1]];
      y = end;
    }
  }
  return integral;
}

function noQuasiconvexity() {
  const a = fraction(3, 4);
  const widths = [fraction(3, 10), fraction(3, 10), fraction(2, 5)];
  const first = [fraction(7, 10), fraction(23, 100), fraction(22, 100)];
  const second = [fraction(55, 100), fraction(53, 100), fraction(43, 400)];
  const middle = first.map((q, i) => divInt(add(q, second[i]), 2));
  const profiles = [first, second, middle];
  const expectedMean = fraction(367, 1000)[0];
  for (const profile of profiles) {
    const [lo, hi] = profile.reduce((total, q, i) => add(total, mul(q, widths[i])), zero);
    assert(lo === expectedMean && hi === expectedMean, "Trial profiles must have the same area and outer radius");
  }
  const ranges = profiles.map(profile => complianceRange(a, widths, profile));
  assert(max(ranges[0][1], ranges[1][1]) < ranges[2][0], "Expected strict increase at midpoint");
  for (const [i, [lo, hi]] of ranges.entries()) {
    const precision = 10n ** 6n;
    console.log(`Profile ${i + 1}: [${floor(lo * precision, unit)}/${precision}, ${ceil(hi * precision, unit)}/${precision}]`);
  }
}

if (process.argv.includes("--drop")) strongDropShells([
  [fraction(1, 10), fraction(1, 5), fraction(16, 100)],
  [fraction(1, 5), fraction(2, 5), fraction(18, 100)],
  [fraction(2, 5), fraction(3, 5), fraction(20, 100)],
  [fraction(3, 5), fraction(4, 5), fraction(24, 100)],
]);
else if (process.argv.includes("--drop-edges")) strongDropShells([
  [fraction(1, 28), fraction(1, 10), fraction(1, 10)],
  [fraction(4, 5), fraction(9, 10), fraction(14, 100)],
]);
else if (process.argv.includes("--drop-high")) {
  const start = fraction(9, 10);
  const end = fraction(187, 200);
  verifyIncreasingGap(start[0], end[1]);
  strongDropShells([[start, end, fraction(1, 10)]], true);
}
else if (process.argv.includes("--two-low")) twoPlateauShells(fraction(2, 5), fraction(1, 2));
else if (process.argv.includes("--two-high")) twoPlateauShells(fraction(1, 2), fraction(3, 5));
else if (process.argv.includes("--junction-neighborhood")) certifyJunctionNeighborhood();
else if (process.argv.includes("--junction-seed")) certifyJunctionSeed();
else if (process.argv.includes("--no-quasiconvexity")) noQuasiconvexity();
else nearlyConstantShells();
