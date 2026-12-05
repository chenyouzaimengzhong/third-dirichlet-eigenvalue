// Rational comparisons for the shell cap and near-disk cases of (S).
// The research note justifies the comparison on each interval of inner radii.

function gcd(a, b) {
  while (b !== 0n) [a, b] = [b, a % b];
  return a < 0n ? -a : a;
}

function rational(n, d = 1) {
  n = BigInt(n);
  d = BigInt(d);
  const divisor = gcd(n, d) * (d < 0n ? -1n : 1n);
  return [n / divisor, d / divisor];
}

const add = ([a, b], [c, d]) => rational(a * d + b * c, b * d);
const negate = ([a, b]) => [-a, b];
const subtract = (a, b) => add(a, negate(b));
const multiply = ([a, b], [c, d]) => rational(a * c, b * d);
const divide = ([a, b], [c, d]) => rational(a * d, b * c);
const square = a => multiply(a, a);
const less = ([a, b], [c, d]) => a * d < b * c;
const max = (a, b) => less(a, b) ? b : a;
const min = (a, b) => less(a, b) ? a : b;

function assert(ok, message) {
  if (!ok) throw new Error(message);
}

const zero = rational(0);
const one = rational(1);
const two = rational(2);
const p = rational(43, 100);
const jLower = rational(383, 100);
const jUpper = rational(383171, 100000);
const jSquaredUpper = square(jUpper);
const order = rational(2449, 1000);

function besselSeriesBounds(nu, x) {
  const t = divide(square(x), rational(4));
  let term = one;
  let valueLower = zero;
  let derivativeLower = zero;
  for (let k = 0; k <= 13; k++) {
    valueLower = add(valueLower, term);
    derivativeLower = add(derivativeLower, multiply(add(nu, rational(2 * k)), term));
    term = divide(multiply(negate(t), term), multiply(rational(k + 1), add(nu, rational(k + 1))));
  }
  assert(less(zero, valueLower), "Bessel denominator enclosure must be positive");
  const valueUpper = add(valueLower, term);
  const derivativeUpper = add(derivativeLower, multiply(add(nu, rational(28)), term));
  return { valueLower, valueUpper, derivativeLower, derivativeUpper };
}

// Lower bound for x J'_nu(x) / J_nu(x), evaluated at an upper bound for x.
function besselSlopeLower(nu, a) {
  const { valueLower, valueUpper, derivativeLower } = besselSeriesBounds(nu, multiply(jUpper, a));
  return divide(derivativeLower, less(derivativeLower, zero) ? valueLower : valueUpper);
}

function innerReferenceSlopeUpper(a) {
  const { valueLower, valueUpper, derivativeUpper } = besselSeriesBounds(rational(49, 20), multiply(jLower, a));
  return divide(derivativeUpper, less(derivativeUpper, zero) ? valueUpper : valueLower);
}

function verifyInterfaceInterval(aLower, aUpper) {
  const mu0 = besselSlopeLower(one, aUpper);
  const mu1 = besselSlopeLower(order, aUpper);
  const value = add(rational(1, 2), add(multiply(p, mu0), multiply(subtract(one, p), mu1)));
  const beta = divide(value, less(value, zero) ? aLower : aUpper);
  const lhs = multiply(rational(119, 125), subtract(one, square(aLower)));
  const s = subtract(multiply(two, lhs), one);
  if (less(beta, zero)) return less(s, divide(beta, jLower));
  if (less(s, zero)) return true;
  return less(multiply(square(s), add(jSquaredUpper, square(beta))), square(beta));
}

const scale = 100000000n;
const minusOne = rational(-1);
const three = rational(3);
const kMin = rational(-30);
const kMax = rational(20);
const angleFactor = rational(9, 4);
const riccatiSlopeBound = rational(64);
const yStep = rational(1, 1000);

function roundDown([n, d]) {
  const scaled = n * scale;
  const correction = scaled < 0n && scaled % d !== 0n ? 1n : 0n;
  return rational(scaled / d - correction, scale);
}

function linearRiccatiStep(alpha, k, y) {
  assert(!less(k, kMin), "Riccati rate bound");
  const hUpper = divide(yStep, multiply(two, y));
  const hLower = divide(yStep, multiply(two, add(y, yStep)));
  const maxAbs = add(max(alpha, negate(alpha)), multiply(riccatiSlopeBound, hUpper));
  const coarseRate = subtract(k, square(maxAbs));
  assert(!less(coarseRate, negate(riccatiSlopeBound)) && !less(riccatiSlopeBound, coarseRate), "Linear barrier rate");
  const falling = !less(zero, coarseRate);
  const extreme = add(alpha, multiply(falling ? coarseRate : k, hUpper));
  const abs = value => max(value, negate(value));
  const candidate = subtract(k, square(max(abs(alpha), abs(extreme))));
  const rate = falling ? min(zero, candidate) : candidate;
  const h = less(rate, zero) ? hUpper : hLower;
  const next = min(three, roundDown(add(alpha, multiply(rate, h))));
  return { next, rate, hLower, hUpper };
}

function verifyShootingInterval(aLower, aUpper, cap, capStartsAt) {
  const aLowerSquared = square(aLower);
  const aUpperSquared = square(aUpper);
  const radialFactor = multiply(jSquaredUpper, aUpperSquared);
  const angularGrowth = multiply(angleFactor, square(divide(aLowerSquared, subtract(one, aLowerSquared))));
  const cappedAngle = divide(angleFactor, square(cap));
  let alpha = roundDown(besselSlopeLower(order, aUpper));
  assert(less(minusOne, alpha) && !less(three, alpha), "Initial Riccati barrier");
  let minimum = alpha;
  for (let j = 1000; j <= 4000; j++) {
    const y = rational(j, 1000);
    const z = subtract(y, one);
    const growingAngle = multiply(angularGrowth, square(z));
    const tailSlope = subtract(multiply(two, multiply(angularGrowth, z)), radialFactor);
    if (!less(subtract(growingAngle, multiply(radialFactor, y)), one) && !less(tailSlope, zero)) {
      return { minimum, steps: j - 1000 };
    }
    const yRight = add(y, yStep);
    const angleLower = less(y, capStartsAt) ? angleFactor : cappedAngle;
    const k = min(kMax, subtract(max(angleLower, growingAngle), multiply(radialFactor, yRight)));
    alpha = linearRiccatiStep(alpha, k, y).next;
    minimum = min(minimum, alpha);
    assert(less(minusOne, alpha), `Riccati barrier crossed -1 at mesh point ${j}`);
  }
  throw new Error("Tail comparison did not start by y=4");
}

const checkpointFraction = rational(2, 5);

function innerRiccatiAtUnitRadius(aLower, aUpper, firstCap = one, capFraction = checkpointFraction) {
  const radialFactor = multiply(jSquaredUpper, square(aUpper));
  const last = divide(one, square(aLower));
  const earliest = divide(one, square(aUpper));
  const checkpoint = add(one, multiply(capFraction, subtract(last, one)));
  const capAngle = divide(angleFactor, square(firstCap));
  let alpha = roundDown(besselSlopeLower(order, aUpper));
  let growth = zero;
  assert(less(minusOne, alpha), "Initial inner Riccati bound");
  for (let j = 1000; ; j++) {
    const y = rational(j, 1000);
    if (!less(y, last)) return { alpha, growth };
    const angle = less(y, checkpoint) ? angleFactor : capAngle;
    const right = add(y, yStep);
    const k = min(zero, subtract(angle, multiply(radialFactor, right)));
    const step = linearRiccatiStep(alpha, k, y);
    alpha = step.next;
    if (!less(alpha, zero) && !less(earliest, right)) {
      growth = roundDown(add(growth, multiply(alpha, step.hLower)));
    }
    assert(less(minusOne, alpha), "Inner slope dropped below -1");
  }
}

function innerSlopeAtUnitRadius(aLower, aUpper, firstCap = one) {
  return innerRiccatiAtUnitRadius(aLower, aUpper, firstCap).alpha;
}

function extendLogBound(logBound, alpha, rate, hLower, hUpper) {
  const linear = add(one, alpha);
  const halfRate = divide(rate, two);
  const polynomial = h => add(logBound, multiply(h, add(linear, multiply(halfRate, h))));
  let lowest = min(logBound, polynomial(hUpper));
  if (less(zero, rate) && less(linear, zero)) {
    const vertex = divide(negate(linear), rate);
    if (less(vertex, hUpper)) {
      lowest = min(lowest, polynomial(vertex));
    }
  }
  const hLinear = less(linear, zero) ? hUpper : hLower;
  const hQuadratic = less(rate, zero) ? hUpper : hLower;
  const next = add(logBound, add(multiply(linear, hLinear), multiply(halfRate, square(hQuadratic))));
  return { next: roundDown(next), lowest };
}

function verifyUnitRadiusSplit(outerBudget, pUpper, initialSlope, tangentSlack = zero) {
  const angularGrowth = divide(angleFactor, square(outerBudget));
  const capAngle = divide(angleFactor, square(pUpper));
  const seamOffset = divide(outerBudget, pUpper);
  const seamPotential = subtract(capAngle, multiply(jSquaredUpper, add(one, seamOffset)));
  const seamSlope = subtract(multiply(two, multiply(angularGrowth, seamOffset)), jSquaredUpper);
  if (!less(initialSlope, minusOne) && !less(seamPotential, one) && !less(seamSlope, zero)) return 0;
  let alpha = initialSlope;
  let logBound = zero;
  let tangentSurplus = tangentSlack;
  for (let j = 1000; j <= 3000; j++) {
    const y = rational(j, 1000);
    const z = subtract(y, one);
    const angle = multiply(angularGrowth, square(z));
    const tailSlope = subtract(multiply(two, multiply(angularGrowth, z)), jSquaredUpper);
    if (!less(logBound, zero) && !less(alpha, minusOne) && !less(subtract(angle, multiply(jSquaredUpper, y)), one) && !less(tailSlope, zero)) {
      return j - 1000;
    }
    const k = min(kMax, subtract(max(capAngle, angle), multiply(jSquaredUpper, add(y, yStep))));
    const step = linearRiccatiStep(alpha, k, y);
    const logInterval = extendLogBound(logBound, alpha, step.rate, step.hLower, step.hUpper);
    const zLower = min(rational(1, 8), logInterval.lowest);
    assert(!less(zLower, rational(-1, 4)), "Logarithm outside Taylor bound");
    const surplusRate = subtract(multiply(two, zLower), multiply(rational(4), square(zLower)));
    tangentSurplus = roundDown(add(tangentSurplus, multiply(yStep, surplusRate)));
    assert(!less(tangentSurplus, zero), "Integrated tangent bound");
    logBound = logInterval.next;
    alpha = step.next;
  }
  throw new Error("Unit-radius split did not reach a positive tail by y=3");
}

assert(less(square(jSquaredUpper), multiply(square(rational(119, 125)), multiply(rational(27), subtract(rational(9), square(p))))), "Interface mass factor");
for (let i = 770; i < 840; i++) {
  assert(verifyInterfaceInterval(rational(i, 1000), rational(i + 1, 1000)), `Interface interval ${i}`);
}

function verifyRange(start, end, cap, capStartsAt = one) {
  let minimum = three;
  let steps = 0;
  for (let i = start; i < end; i++) {
    try {
      const result = verifyShootingInterval(rational(i, 1000), rational(i + 1, 1000), cap, capStartsAt);
      minimum = min(minimum, result.minimum);
      steps += result.steps;
    } catch (error) {
      throw new Error(`Riccati interval ${i}/1000`, { cause: error });
    }
  }
  console.log(`Cap ${cap.join("/")} from y=${capStartsAt.join("/")}, Riccati intervals: ${end - start}, linear barriers: ${steps}`);
  console.log(`Smallest rational mesh bound for w'/w: ${minimum.join("/")}`);
}

console.log(`Interface intervals verified: 70`);
verifyRange(840, 985, p, rational(101, 100));
verifyRange(975, 985, one);

const splitStart = 953;
const splitEnd = 975;
let splitSteps = 0;
for (let i = splitStart; i < splitEnd; i++) {
  const aLower = rational(i, 1000);
  const initialSlope = innerSlopeAtUnitRadius(aLower, rational(i + 1, 1000));
  for (let k = 0; k < 100; k++) {
    try {
      const budget = multiply(subtract(one, square(aLower)), rational(100 - k, 100));
      splitSteps += verifyUnitRadiusSplit(budget, rational(k + 1, 100), initialSlope);
    } catch (error) {
      throw new Error(`Unit-radius split interval ${i}/1000, ${k}/100`, { cause: error });
    }
  }
}
console.log(`Unit-radius split intervals: ${(splitEnd - splitStart) * 100}, linear barriers: ${splitSteps}`);

const twoSplitStart = 935;
const aStart = rational(twoSplitStart, 1000);
const referenceSlope = besselSeriesBounds(rational(49, 20), multiply(jLower, aStart));
assert(less(referenceSlope.derivativeUpper, zero), "Upper bound for the inner reference slope");
const secondWeight = subtract(one, checkpointFraction);
let accepted = 0;
let twoSplitSteps = 0;
const slopes = new Map();

function verifyTwoCheckpointBox(aBand, firstBand, secondBand, depth = 0) {
  const [aLower, aUpper] = aBand;
  const [p1Lower, p1Upper] = firstBand;
  const [p2Lower, p2Upper] = secondBand;
  if (less(p1Upper, p2Lower)) return;

  const key = [aLower, aUpper, p1Upper].join(";");
  if (!slopes.has(key)) slopes.set(key, innerSlopeAtUnitRadius(aLower, aUpper, p1Upper));
  const used = add(multiply(checkpointFraction, max(p1Lower, p2Lower)), multiply(secondWeight, p2Lower));
  const budget = multiply(subtract(one, square(aLower)), subtract(one, used));
  const miss = subtract(one, aUpper);
  const slack = divide(multiply(square(miss), miss), two);
  try {
    twoSplitSteps += verifyUnitRadiusSplit(budget, min(p1Upper, p2Upper), slopes.get(key), slack);
    accepted++;
  } catch (error) {
    const bands = [aBand, firstBand, secondBand];
    if (depth === 12) {
      throw new Error(`Two-checkpoint box ${bands.map(band => band.map(value => value.join("/")).join(" to ")).join("; ")}`, { cause: error });
    }
    const widths = bands.map(([lower, upper], index) => multiply(subtract(upper, lower), rational(index === 0 ? 20 : 1)));
    const axis = widths.reduce((largest, value, index) => less(widths[largest], value) ? index : largest, 0);
    const [lower, upper] = bands[axis];
    const middle = divide(add(lower, upper), two);
    bands[axis] = [lower, middle];
    verifyTwoCheckpointBox(...bands, depth + 1);
    bands[axis] = [middle, upper];
    verifyTwoCheckpointBox(...bands, depth + 1);
  }
}

for (let i = twoSplitStart; i < splitStart; i++) {
  const aLower = rational(i, 1000);
  const aUpper = rational(i + 1, 1000);
  const budget = subtract(one, square(aLower));
  const plainSlope = innerSlopeAtUnitRadius(aLower, aUpper);
  for (let k = 0; k < 50; k++) {
    const p2Lower = rational(k, 50);
    const p2Upper = rational(k + 1, 50);
    try {
      twoSplitSteps += verifyUnitRadiusSplit(multiply(budget, subtract(one, p2Lower)), p2Upper, plainSlope);
      accepted++;
      continue;
    } catch {
      // The tighter envelope below also uses the occupation at the first checkpoint.
    }
    for (let m = Math.floor(k / 2); m < 25; m++) {
      verifyTwoCheckpointBox([aLower, aUpper], [rational(m, 25), rational(m + 1, 25)], [p2Lower, p2Upper]);
    }
  }
}
console.log(`Two-checkpoint boxes verified: ${accepted}, linear barriers: ${twoSplitSteps}`);

let halfSteps = 0;
let halfBoxes = 0;
const halfStart = 770;
const halfEnd = twoSplitStart;
const halfSlopes = new Map();

function halfOccupationSlack(aLower, aUpper, alpha, growth) {
  const missing = subtract(one, aUpper);
  const tLower = add(missing, add(divide(square(missing), two), divide(multiply(square(missing), missing), three)));
  const muUpper = innerReferenceSlopeUpper(aLower);
  const deltaUpper = subtract(muUpper, besselSlopeLower(one, aUpper));
  const denominator = multiply(deltaUpper, add(muUpper, divide(rational(21, 20), tLower)));
  assert(less(zero, denominator), "Positive reference compliance denominator");
  const weight = less(alpha, zero) ? square(aLower) : add(one, multiply(two, growth));
  return divide(multiply(rational(24, 5), multiply(weight, tLower)), denominator);
}

function verifyHalfBox(aBand, pBand, depth = 0) {
  const [aLower, aUpper] = aBand;
  const [pLower, pUpper] = pBand;
  const key = aBand.join(";");
  if (!halfSlopes.has(key)) {
    const { alpha, growth } = innerRiccatiAtUnitRadius(aLower, aUpper, rational(1, 2), zero);
    halfSlopes.set(key, { alpha, slack: halfOccupationSlack(aLower, aUpper, alpha, growth) });
  }
  const { alpha, slack } = halfSlopes.get(key);
  const budget = multiply(subtract(one, square(aLower)), subtract(one, pLower));
  try {
    halfSteps += verifyUnitRadiusSplit(budget, pUpper, alpha, slack);
    halfBoxes++;
  } catch (error) {
    if (depth === 10) throw new Error(`Half-occupation box ${key}; ${pBand.join(";")}`, { cause: error });
    if (less(multiply(rational(10), subtract(aUpper, aLower)), subtract(pUpper, pLower))) {
      const middle = divide(add(pLower, pUpper), two);
      verifyHalfBox(aBand, [pLower, middle], depth + 1);
      verifyHalfBox(aBand, [middle, pUpper], depth + 1);
    } else {
      const middle = divide(add(aLower, aUpper), two);
      verifyHalfBox([aLower, middle], pBand, depth + 1);
      verifyHalfBox([middle, aUpper], pBand, depth + 1);
    }
  }
}

for (let i = halfStart; i < halfEnd; i += 5) {
  const aLower = rational(i, 1000);
  const aUpper = rational(Math.min(i + 5, halfEnd), 1000);
  for (let k = 0; k < 10; k++) {
    verifyHalfBox([aLower, aUpper], [rational(k, 20), rational(k + 1, 20)]);
  }
}
console.log(`Half-occupation boxes verified: ${halfBoxes}, linear barriers: ${halfSteps}`);
