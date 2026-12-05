// Reconstruct a D3 star-shaped test region from a narrow peak in the ray relaxation.
// Only the reconstruction and old objective use floating point. The arc tests use BigInt.
const cells = Number(process.argv[2] ?? 512);
if (!Number.isSafeInteger(cells) || cells < 64 || cells > 16384) {
  throw new Error("Use an integer cell count between 64 and 16384.");
}

const j11Squared = 3.8317059702075125 ** 2;
const relativeGap = 7.015586669815619 ** 2 / j11Squared - 1;
const betaSteps = 1250;
const width = 0.64;
const floor = 1e-6;
const radiusScale = 10000;
const integrand = [];
let mass = 0;
let independentProfiles = 0;
const profiles = [1, 2, 3, 4, 6, 8, 12].map(p => ({
  secondMoment: (p + 1) / (p + 4),
  fourthMoment: (p + 1) * (p + 2) / ((p + 4) * (p + 5)),
  radialEnergy: (p + 3) * (p + 2 + 1 / p),
}));

for (let i = 0; i < cells; i++) {
  const phi = (i + 0.5) * Math.PI / cells;
  const x = 2 * Math.sin(phi / 2) / width;
  const bump = Math.exp(-(x ** 6));
  const g = floor + bump;
  const slope = 6 * x ** 5 * Math.cos(phi / 2) * bump / width;
  let minimum = Infinity;
  for (let k = 1; k <= betaSteps; k++) {
    const beta = k / betaSteps;
    const radial = (1 + relativeGap * (beta - 1 / 3) ** 2) * g ** 2;
    const angular = (5 / j11Squared) * slope ** 2 / beta;
    minimum = Math.min(minimum, radial + angular);
  }
  integrand.push(Math.sqrt(minimum));
  // Each profile is the actual radial test t^p(1-t^2), with exact moments
  // and energy. We still allow independent profile choices at each angle.
  let profileMinimum = Infinity;
  for (const { secondMoment, radialEnergy } of profiles) {
    const radial = radialEnergy * g ** 2;
    const angular = 5 * slope ** 2 / secondMoment;
    profileMinimum = Math.min(profileMinimum, radial + angular);
  }
  independentProfiles += Math.sqrt(profileMinimum / j11Squared);
  mass += g ** 2;
}

const perimeter = integrand.reduce((total, value) => total + value, 0);
const radii = integrand.map(value => Math.round(radiusScale * Math.sqrt(value * cells / perimeter)));
if (radii.some(radius => radius <= 0)) throw new Error("The reconstructed core is empty.");

// The star radius is radii[i] / radiusScale on the i-th cell of 0 < phi < pi,
// extended by reflection and then threefold rotation in the physical angle theta.
// Normalize the disk of equal area to radius one. The resulting radii squared are
// exactly cells * radii[i] ** 2 / squaredSum, without taking square roots.
const count = BigInt(cells);
const sorted = [...radii].sort((a, b) => b - a).map(BigInt);
const squaredSum = sorted.reduce((total, radius) => total + radius ** 2n, 0n);
function arcCount(radiusNumerator, radiusDenominator) {
  return BigInt(sorted.filter(radius =>
    count * radius ** 2n * radiusDenominator ** 2n > squaredSum * radiusNumerator ** 2n
  ).length);
}

const checks = [
  { radius: [1n, 4n], cap: [8n, 25n] },
  { radius: [1n, 1n], cap: [53n, 200n] },
  { radius: [3n, 2n], cap: [1n, 4n] },
];
const arcFractions = checks.map(({ radius, cap }) => {
  const occupied = arcCount(...radius);
  if (occupied * cap[1] > count * cap[0]) throw new Error(`Arc bound failed at ${radius.join("/")}.`);
  return { radius: radius.join("/"), fraction: `${occupied}/${count}`, cap: cap.join("/") };
});

let maxOuterProduct = 0;
for (let i = 0; i < sorted.length; i++) {
  const radius = sorted[i];
  if (i + 1 < sorted.length && sorted[i + 1] === radius) continue;
  if (25n * count * radius ** 2n < 81n * squaredSum) break;
  // Just below this radius, exactly i+1 cells survive. Between jumps, r q(r)
  // is increasing, so these left limits suffice to test r q(r) <= 6/25.
  const occupied = BigInt(i + 1);
  const productSquaredNumerator = occupied ** 2n * radius ** 2n;
  const productSquaredDenominator = count * squaredSum;
  if (625n * productSquaredNumerator > 36n * productSquaredDenominator) {
    throw new Error("Outer bound on radius times occupied fraction failed.");
  }
  maxOuterProduct = Math.max(maxOuterProduct,
    Math.sqrt(Number(productSquaredNumerator) / Number(productSquaredDenominator)));
}

// Rational inequalities used by the piecewise supersolution in the note.
const lowerBounds = [
  [16n, 1n],
  [5625n, 256n],
  [3n * 40000n + 4n * 2809n, 3n * 2809n],
  [16n, 1n],
  [625n * 361n - 16n * 8100n, 16n * 361n],
];
if (lowerBounds.some(([p, q]) => 2n * p < 31n * q)) throw new Error("Radial certificate failed.");

console.log(JSON.stringify({
  cellsPerHalfPeriod: cells,
  oldRayRelaxationRatio: perimeter ** 2 / (cells * mass),
  independentActualRadialProfilesRatio: independentProfiles ** 2 / (cells * mass),
  radiusMin: Number(sorted.at(-1)) * Math.sqrt(cells / Number(squaredSum)),
  radiusMax: Number(sorted[0]) * Math.sqrt(cells / Number(squaredSum)),
  arcFractions,
  maxOuterProduct,
  certifiedLambda3TimesAreaOverPi: 31 / 2,
}, null, 2));
