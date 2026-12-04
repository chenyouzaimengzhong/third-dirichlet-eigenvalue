// Usage: node faber-krahn-grid.mjs [subdivision] [thresholdInThousandths] [eigenvalueIndex=1]
// Defaults for index 1: 13, 18169. Defaults for index 3: 18, 46125.
// All certificate checks use BigInt.

import { shiftedGridInertia } from "./grid-inertia.mjs";

const eigenvalueIndex = Number(process.argv[4] ?? 1);
if (![1, 3].includes(eigenvalueIndex)) throw new Error("Use eigenvalue index 1 or 3.");
const subdivision = Number(process.argv[2] ?? (eigenvalueIndex === 1 ? 13 : 18));
const thresholdInThousandths = Number(process.argv[3] ?? (eigenvalueIndex === 1 ? 18169 : 46125));
if (!Number.isSafeInteger(subdivision) || subdivision < 1 ||
    !Number.isSafeInteger(thresholdInThousandths) || thresholdInThousandths < 1) {
  throw new Error("Use positive integers for both arguments.");
}

const n = 2 * subdivision;
const p = BigInt(thresholdInThousandths);
const numerator = 9n * p;
const denominator = 9000n * BigInt(n) ** 2n - p;
if (denominator <= 0n) {
  throw new Error("Refine the mesh so that 1 - h^2 times the threshold / 9 is positive.");
}

function* selections(start = 0, cells = []) {
  if (cells.length === 4) {
    yield cells;
    return;
  }
  for (let i = start; i <= 9 - (4 - cells.length); i++) {
    yield* selections(i + 1, [...cells, [i % 3, Math.floor(i / 3)]]);
  }
}

function canonicalKey(cells) {
  const keys = [];
  for (const swap of [false, true]) {
    for (const sx of [-1, 1]) {
      for (const sy of [-1, 1]) {
        const transformed = cells.map(([x, y]) => swap ? [sx * y, sy * x] : [sx * x, sy * y]);
        const left = Math.min(...transformed.map(([x]) => x));
        const bottom = Math.min(...transformed.map(([, y]) => y));
        keys.push(transformed.map(([x, y]) => [x - left, y - bottom].join(",")).sort().join(";"));
      }
    }
  }
  return keys.sort()[0];
}

function adjacency(cells, rowMajor = false) {
  const side = 3 * subdivision;
  const indexOf = new Int32Array(side * side).fill(-1);
  const occupied = [];
  for (const [cellX, cellY] of cells) {
    for (let y = cellY * subdivision; y < (cellY + 1) * subdivision; y++) {
      for (let x = cellX * subdivision; x < (cellX + 1) * subdivision; x++) {
        occupied.push([x, y]);
      }
    }
  }
  if (rowMajor) occupied.sort(([x1, y1], [x2, y2]) => (y1 - y2) || (x1 - x2));
  for (const [i, [x, y]] of occupied.entries()) indexOf[y * side + x] = i;
  const surrounding = new Int32Array(4 * occupied.length).fill(-1);
  for (const [i, [x, y]] of occupied.entries()) {
    if (x > 0) surrounding[4 * i] = indexOf[y * side + x - 1];
    if (x + 1 < side) surrounding[4 * i + 1] = indexOf[y * side + x + 1];
    if (y > 0) surrounding[4 * i + 2] = indexOf[(y - 1) * side + x];
    if (y + 1 < side) surrounding[4 * i + 3] = indexOf[(y + 1) * side + x];
  }
  return { occupied, surrounding };
}

function exactResidual(vector, surrounding) {
  return vector.map((value, i) => {
    let laplacian = 4n * value;
    for (let j = 4 * i; j < 4 * i + 4; j++) {
      const neighbor = surrounding[j];
      if (neighbor >= 0) laplacian -= vector[neighbor];
    }
    return denominator * laplacian - numerator * value;
  });
}

function positiveCertificate(cells) {
  const { occupied, surrounding } = adjacency(cells);
  const vector = new Float64Array(occupied.length);
  const diagonal = 4 - Number(numerator) / Number(denominator);
  if (diagonal <= 0) return null;

  // Successive over-relaxation for (K - numerator/denominator I) z = 1.
  const relaxation = 1.85;
  for (let sweep = 1; sweep <= Math.max(2000, 30 * n); sweep++) {
    for (let i = 0; i < vector.length; i++) {
      let sum = 1;
      for (let j = 4 * i; j < 4 * i + 4; j++) {
        const neighbor = surrounding[j];
        if (neighbor >= 0) sum += vector[neighbor];
      }
      vector[i] += relaxation * (sum / diagonal - vector[i]);
    }

    if (sweep % 40 !== 0) continue;
    if (vector.some(value => !Number.isFinite(value) || Math.abs(value) > 1e12)) return null;
    const witness = Array.from(vector, value => BigInt(Math.round(1e6 * value)));
    if (witness.some(value => value <= 0n)) continue;
    if (exactResidual(witness, surrounding).every(value => value > 0n)) return sweep;
  }
  return null;
}

function squareRelaxationWitness() {
  // The fine matrix for the unit square separates. Round its sine mode,
  // then check the sign of the Rayleigh numerator with integer arithmetic.
  const square = [[0, 0], [1, 0], [0, 1], [1, 1]];
  const { occupied, surrounding } = adjacency(square);
  const vector = occupied.map(([x, y]) => BigInt(Math.round(
    1e9 * Math.sin(Math.PI * (x + 1) / (n + 1)) * Math.sin(Math.PI * (y + 1) / (n + 1)),
  )));
  return exactResidual(vector, surrounding).reduce((sum, value, i) => sum + value * vector[i], 0n);
}

const threshold = thresholdInThousandths / 1000;
if (eigenvalueIndex === 3) {
  const results = new Map();
  let shapes = 0;
  let certifiedShapes = 0;
  let relaxationFeasibleShapes = 0;
  for (const cells of selections()) {
    shapes++;
    const key = canonicalKey(cells);
    if (!results.has(key)) {
      const { surrounding } = adjacency(cells, true);
      results.set(key, shiftedGridInertia(surrounding, numerator, denominator));
    }
    const result = results.get(key);
    if (result === null) continue;
    if (result.negative < eigenvalueIndex) certifiedShapes++;
    else relaxationFeasibleShapes++;
  }
  console.log(JSON.stringify({
    status: certifiedShapes === shapes ? "certified-continuum-lower-bound" : "not-certified",
    eigenvalueIndex,
    mesh: "1/" + n,
    threshold,
    shapes,
    symmetryClasses: results.size,
    certifiedShapes,
    relaxationFeasibleShapes,
    undecidedShapes: shapes - certifiedShapes - relaxationFeasibleShapes,
    classInertia: Object.fromEntries(results),
  }, null, 2));
  if (certifiedShapes !== shapes) process.exitCode = 1;
} else {
const squareRayleighNumerator = squareRelaxationWitness();
if (squareRayleighNumerator < 0n) {
  console.log(JSON.stringify({
    status: "relaxation-feasible-for-square",
    mesh: "1/" + n,
    threshold,
    exactSquareRayleighNumerator: squareRayleighNumerator.toString(),
  }, null, 2));
} else {
  const results = new Map();
  let checked = 0;
  let certified = 0;
  for (const cells of selections()) {
    checked++;
    const key = canonicalKey(cells);
    if (!results.has(key)) results.set(key, positiveCertificate(cells));
    if (results.get(key) !== null) certified++;
  }
  const successes = [...results.values()].filter(sweeps => sweeps !== null);
  console.log(JSON.stringify({
    status: certified === checked ? "certified-continuum-lower-bound" : "undecided",
    mesh: "1/" + n,
    threshold,
    shapes: checked,
    symmetryClasses: results.size,
    certifiedShapes: certified,
    certifiedClasses: successes.length,
    maxProposalSweeps: successes.length ? Math.max(...successes) : null,
  }, null, 2));
  if (certified !== checked) process.exitCode = 1;
}
}
