// Numerical HJB exploration. The control is not required to be monotone.
// Report the interpolated Bellman value and a separate ODE replay of its policy.

const j = 3.8317059702075125;
const J = j * j;
const invalid = -Infinity;

function besselSlope(order, a) {
  let term = 1;
  let value = 1;
  let derivative = order;
  for (let k = 1; k <= 25; k++) {
    term *= -(J * a * a / 4) / (k * (order + k));
    value += term;
    derivative += (order + 2 * k) * term;
  }
  return derivative / value;
}

// Constant-potential transfer, evaluated at the geometric midpoint of y=r².
function transfer(y, end, q) {
  const h = Math.log(end / y) / 2;
  const K = 9 / (4 * q * q) - J * Math.sqrt(y * end);
  const k = Math.sqrt(Math.abs(K));
  if (K < 0 && k * h >= Math.PI) return null;
  const C = K > 0 ? Math.cosh(k * h) : Math.cos(k * h);
  const S = k === 0 ? h : K > 0 ? Math.sinh(k * h) / k : Math.sin(k * h) / k;
  return { C, S, KS: K * S };
}

function replay(a, initialSlope, policy, maxLogStep = 0.00015) {
  let y = a * a;
  let u = initialSlope;
  let w = 1;
  let value = 0;
  for (const { end, q } of policy) {
    const span = Math.log(end / y) / 2;
    const n = Math.max(1, Math.ceil(span / maxLogStep));
    const start = y;
    for (let k = 1; k <= n; k++) {
      const right = k === n ? end : start * Math.exp(2 * span * k / n);
      const flow = transfer(y, right, q);
      const height = flow === null ? -1 : flow.C + u * flow.S;
      if (!(height > 0)) throw new Error(`Zero of w during policy replay at y=${right}`);
      value += q * flow.S / (w * w * height);
      u = (flow.KS + u * flow.C) / height;
      w *= height;
      y = right;
    }
  }
  return { value, u };
}

function blend(left, right, weight) {
  if (weight === 0) return left;
  if (weight === 1) return right;
  if (left === invalid || right === invalid) return invalid;
  return left + weight * (right - left);
}

function solve(a, initialSlope, grid) {
  const { steps, yCells, uStep, qCells, radiusSquaredLimit } = grid;
  const base = Array.from({ length: steps + 1 }, (_, i) => Math.exp(2 * (1 - i / steps) * Math.log(a)));
  const qMin = 1 / qCells;
  const qValues = [...Array.from({ length: qCells }, (_, k) => (k + 1) / qCells), 0.99, 0.98]
    .sort((left, right) => right - left);
  const excessLimit = radiusSquaredLimit - 1;
  const zStep = excessLimit / yCells;
  const uMin = -12;
  const uKnee = 8;
  const uKneeIndex = Math.round((uKnee - uMin) / uStep);
  const uTailStep = 1;
  const uCells = uKneeIndex + Math.ceil(Math.max(0, 1.5 / qMin + 2 - uKnee));
  const uNodes = Array.from({ length: uCells + 1 }, (_, i) => i <= uKneeIndex
    ? uMin + i * uStep
    : uKnee + (i - uKneeIndex) * uTailStep);
  const stride = uNodes.length;
  const tables = Array.from({ length: steps + 1 });
  tables[steps] = new Float64Array((yCells + 1) * stride);

  function buildMoves(i, excess) {
    const y = base[i] + excess;
    const area = base[i + 1] - base[i];
    const moves = [];
    for (const q of qValues) {
      const nextExcess = excess + area * (1 / q - 1);
      if (nextExcess > excessLimit + 1e-12) continue;
      const index = Math.min(yCells, nextExcess / zStep);
      const row = Math.min(yCells - 1, Math.floor(index));
      const end = base[i + 1] + nextExcess;
      const flow = transfer(y, end, q);
      if (flow !== null) moves.push({ ...flow, q, end, nextExcess, row, fraction: index - row });
    }
    return moves;
  }

  function moveValue(table, u, move) {
    const height = move.C + u * move.S;
    if (!(height > 0)) return invalid;
    const slope = (move.KS + u * move.C) / height;
    const index = slope <= uKnee ? (slope - uMin) / uStep : uKneeIndex + (slope - uKnee) / uTailStep;
    if (index < 0 || index > uCells) return invalid;
    const column = Math.min(uCells - 1, Math.floor(index));
    const uFraction = index - column;
    const offset = move.row * stride + column;
    const left = blend(table[offset], table[offset + 1], uFraction);
    const right = blend(table[offset + stride], table[offset + stride + 1], uFraction);
    const continuation = blend(left, right, move.fraction);
    return move.q * move.S / height + continuation / (height * height);
  }

  for (let i = steps - 1; i >= 1; i--) {
    const table = new Float64Array((yCells + 1) * stride);
    for (let row = 0; row <= yCells; row++) {
      const moves = buildMoves(i, row * zStep);
      for (let column = 0; column <= uCells; column++) {
        let best = invalid;
        for (const move of moves) best = Math.max(best, moveValue(tables[i + 1], uNodes[column], move));
        table[row * stride + column] = best;
      }
    }
    tables[i] = table;
  }

  let excess = 0;
  let u = initialSlope;
  let value;
  const policy = [];
  for (let i = 0; i < steps; i++) {
    let best = invalid;
    let chosen;
    for (const move of buildMoves(i, excess)) {
      const candidate = moveValue(tables[i + 1], u, move);
      if (candidate > best) {
        chosen = move;
        best = candidate;
      }
    }
    if (!chosen) throw new Error(`No grid policy at a=${a}, stage=${i}, u=${u}`);
    if (i === 0) value = best;
    policy.push({ end: chosen.end, q: chosen.q });
    excess = chosen.nextExcess;
    u = (chosen.KS + u * chosen.C) / (chosen.C + u * chosen.S);
  }
  return { value, policy };
}

const cases = [0.04, 0.08, 0.15, 0.25, 0.4, 0.5, 0.6, 0.7, 0.8, 0.85, 0.88, 0.9, 0.925, 0.934];
const fineCases = [0.04, 0.25, 0.4, 0.5, 0.7, 0.8, 0.9, 0.934];
const coarse = { steps: 80, yCells: 64, uStep: 0.125, qCells: 20, radiusSquaredLimit: 3 };
const fine = { steps: 160, yCells: 128, uStep: 0.0625, qCells: 40, radiusSquaredLimit: 3 };
const wider = { ...fine, yCells: 192, radiusSquaredLimit: 4 };

function run(a, name, grid) {
  const mu1 = besselSlope(Math.sqrt(6), a);
  const delta = mu1 - besselSlope(1, a);
  const disk = replay(a, mu1, [{ end: 1, q: 1 }]);
  const { value, policy } = solve(a, mu1, grid);
  const checked = replay(a, mu1, policy);
  const checkedFine = replay(a, mu1, policy, 0.000075);
  const residual = Math.abs(policy.reduce((sum, { end, q }, i) => sum + q * (end - (i === 0 ? a * a : policy[i - 1].end)), 0) - (1 - a * a));
  if (residual > 1e-12) throw new Error(`Policy budget error: ${residual}`);
  const upward = policy.slice(1).reduce((rise, move, i) => Math.max(rise, move.q - policy[i].q), 0);
  const minimumQ = Math.min(...policy.map(move => move.q));
  const summary = [name, a, delta * disk.value, delta * value, delta * checkedFine.value,
    delta * Math.abs(checked.value - checkedFine.value), upward, minimumQ, policy.at(-1).end];
  console.log(summary.map(value => typeof value === "number" ? value.toFixed(9) : value).join("\t"));
}

const mode = process.argv[2] ?? "all";
if (!["all", "coarse", "fine", "wider"].includes(mode)) throw new Error("Use all, coarse, fine, or wider");
console.log("grid\ta\tB_constant\tDP_ratio\treplay_ratio\treplay_change\tmax_upward_q\tmin_q\tend_y");
if (mode === "all" || mode === "coarse") for (const a of cases) run(a, "coarse", coarse);
if (mode === "all" || mode === "fine") for (const a of fineCases) run(a, "fine", fine);
if (mode === "all" || mode === "wider") for (const a of [0.04, 0.4, 0.5, 0.934]) run(a, "wider", wider);
const a = 0.5;
const mu1 = besselSlope(Math.sqrt(6), a);
const yMiddle = a * a + 0.7 * (1 - a * a) / 0.99;
const end = yMiddle + 0.3 * (1 - a * a) / 0.55;
const witness = replay(a, mu1, [{ end: yMiddle, q: 0.99 }, { end, q: 0.55 }]);
console.log(`Two-layer monotone witness at a=1/2: ${(witness.value * (mu1 - besselSlope(1, a))).toFixed(9)}`);
