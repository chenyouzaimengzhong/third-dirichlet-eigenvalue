// A lower certificate for (S) on one D3 star, in logarithmic polar coordinates.
// The floating-point solve proposes a positive vector. Only exact integer
// inequalities decide whether the certificate passes.

const angles = 128;
const angleFrom = 36;
const angleTo = 92;
const radiusNumerator = [1n];
const radiusDenominator = [5n];
while (4n * radiusNumerator.at(-1) < 5n * radiusDenominator.at(-1)) {
  radiusNumerator.push(101n * radiusNumerator.at(-1));
  radiusDenominator.push(100n * radiusDenominator.at(-1));
}
const rows = radiusNumerator.length - 1;
const massScale = 1000000n;
// Conservative coefficients for 1/(log(101/100))² and 5/(2 pi / angles)².
const radialWeight = 10100;
const angleWeight = 245 * angles ** 2 / 1936;
const target = 74 / 5;
const scale = 1936n * 49n * 5n * massScale;
const radialExact = BigInt(radialWeight) * scale;
const angleExact = (245n * BigInt(angles ** 2)) * (scale / 1936n);

function rowData(i) {
  const insideCore = 4n * radiusNumerator[i] < 3n * radiusDenominator[i];
  const p = radiusNumerator[i + 1] ** 2n * massScale;
  const q = radiusDenominator[i + 1] ** 2n;
  const massUpper = (p + q - 1n) / q;
  const potential = insideCore ? 1 : 256 / 49;
  const exactPotential = insideCore ? scale : 256n * (scale / 49n);
  return { insideCore, massUpper, potential, exactPotential };
}

const grid = Array.from({ length: rows }, (_, i) => rowData(i));
const index = new Int32Array(rows * angles).fill(-1);
let size = 0;
for (let i = 0; i < rows; i++) {
  for (let j = 0; j < angles; j++) {
    if (grid[i].insideCore || (j >= angleFrom && j < angleTo)) index[i * angles + j] = size++;
  }
}

const diagonal = new Float64Array(size);
const diagonalExact = new Array(size);
const edges = new Array(size);
for (let i = 0; i < rows; i++) {
  for (let j = 0; j < angles; j++) {
    const site = index[i * angles + j];
    if (site === -1) continue;
    const degree = i === 0 ? 1 : 2; // natural boundary at r=1/5, zero ghost above the top
    const { massUpper, potential, exactPotential } = grid[i];
    diagonal[site] = degree * radialWeight + 2 * angleWeight + potential
      - target * Number(massUpper) / Number(massScale);
    diagonalExact[site] = BigInt(degree) * radialExact + 2n * angleExact
      + exactPotential - 74n * massUpper * (scale / (5n * massScale));
    edges[site] = [
      i > 0 ? index[(i - 1) * angles + j] : -1,
      i + 1 < rows ? index[(i + 1) * angles + j] : -1,
      index[i * angles + (j + angles - 1) % angles],
      index[i * angles + (j + 1) % angles],
    ];
  }
}

function multiply(input, output) {
  for (let i = 0; i < size; i++) {
    const [down, up, left, right] = edges[i];
    output[i] = diagonal[i] * input[i]
      - radialWeight * ((input[down] ?? 0) + (input[up] ?? 0))
      - angleWeight * ((input[left] ?? 0) + (input[right] ?? 0));
  }
}

const v = new Float64Array(size);
const residual = new Float64Array(size).fill(1);
const direction = Float64Array.from(diagonal, d => 1 / d);
const image = new Float64Array(size);
let product = direction.reduce((sum, value) => sum + value, 0);
let iterations = 0;
for (; iterations < 4000; iterations++) {
  multiply(direction, image);
  let denominator = 0;
  for (let i = 0; i < size; i++) denominator += direction[i] * image[i];
  if (!(denominator > 0)) throw new Error("The trial shift is too large for this grid.");
  const step = product / denominator;
  let nextProduct = 0;
  for (let i = 0; i < size; i++) {
    v[i] += step * direction[i];
    residual[i] -= step * image[i];
    nextProduct += residual[i] ** 2 / diagonal[i];
  }
  if (nextProduct < 1e-14) break;
  for (let i = 0; i < size; i++) direction[i] = residual[i] / diagonal[i] + nextProduct / product * direction[i];
  product = nextProduct;
}

const witness = Array.from(v, value => BigInt(Math.round(value * 1e10)));
let minMargin = null;
for (let i = 0; i < size; i++) {
  if (witness[i] <= 0n) throw new Error(`Nonpositive certificate coordinate ${i}.`);
  const [down, up, left, right] = edges[i];
  const margin = diagonalExact[i] * witness[i]
    - radialExact * ((witness[down] ?? 0n) + (witness[up] ?? 0n))
    - angleExact * ((witness[left] ?? 0n) + (witness[right] ?? 0n));
  if (margin <= 0n) throw new Error(`Integer certificate failed in row ${i}.`);
  if (minMargin === null || margin < minMargin) minMargin = margin;
}

// gamma <= 1/5000. Use top radius < 127/100, delta-t < 1/100,
// delta-phi < 1/20, and pi > 3 in the rectangular cell Poincare bound.
const radiusTopN = radiusNumerator.at(-1);
const radiusTopD = radiusDenominator.at(-1);
if (100n * radiusTopN >= 127n * radiusTopD) throw new Error("Top radius bound failed.");
const lower = 1 / (1 / target + 1 / 5000);
console.log(JSON.stringify({
  radialRows: rows,
  angularCells: angles,
  activeCells: size,
  iterations,
  minimumExactRowMargin: String(minMargin),
  spectralLowerBound: lower,
  diskThresholdUpperBound: 14.7,
}, null, 2));
