// Interval LDL^T for the shifted four-neighbor Dirichlet stencil.
// Each endpoint is a BigInt in units of 2^(-bits).

function floorDivide(a, b) {
  if (b < 0n) return floorDivide(-a, -b);
  const quotient = a / b;
  return a < 0n && a % b !== 0n ? quotient - 1n : quotient;
}

function multiply(a, b, c, d, bits) {
  if (a >= 0n) {
    if (c >= 0n) return [(a * c) >> bits, -((-b * d) >> bits)];
    if (d <= 0n) return [(b * c) >> bits, -((-a * d) >> bits)];
    return [(b * c) >> bits, -((-b * d) >> bits)];
  }
  if (b <= 0n) return multiply(-b, -a, -d, -c, bits);
  if (c >= 0n) return [(a * d) >> bits, -((-b * d) >> bits)];
  if (d <= 0n) return multiply(-d, -c, -b, -a, bits);

  const ad = a * d;
  const bc = b * c;
  const ac = a * c;
  const bd = b * d;
  return [(ad < bc ? ad : bc) >> bits, -((-(ac > bd ? ac : bd)) >> bits)];
}

function intervalInertia(surrounding, shiftNumerator, shiftDenominator, bits) {
  const size = surrounding.length / 4;
  let bandwidth = 0;
  for (let row = 0; row < size; row++) {
    for (let slot = 4 * row; slot < 4 * row + 4; slot++) {
      bandwidth = Math.max(bandwidth, surrounding[slot] - row);
    }
  }
  const stride = bandwidth + 1;
  const lower = Array(size * stride).fill(0n);
  const upper = Array(size * stride).fill(0n);
  const scale = 1n << bits;
  const scaleSquared = scale * scale;
  const diagonalNumerator = (4n * shiftDenominator - shiftNumerator) * scale;
  const diagonalLower = floorDivide(diagonalNumerator, shiftDenominator);
  const diagonalUpper = -floorDivide(-diagonalNumerator, shiftDenominator);
  for (let row = 0; row < size; row++) {
    const start = row * stride;
    lower[start] = diagonalLower;
    upper[start] = diagonalUpper;
    for (let slot = 4 * row; slot < 4 * row + 4; slot++) {
      const col = surrounding[slot];
      if (col > row) {
        lower[start + col - row] = -scale;
        upper[start + col - row] = -scale;
      }
    }
  }

  let negative = 0;
  for (let pivot = 0; pivot < size; pivot++) {
    const base = pivot * stride;
    const last = Math.min(bandwidth, size - 1 - pivot);
    const pivotLower = lower[base];
    const pivotUpper = upper[base];
    if (pivotLower <= 0n && pivotUpper >= 0n) return null;
    if (pivotUpper < 0n) negative++;
    const inverseLower = floorDivide(scaleSquared, pivotUpper);
    const inverseUpper = -floorDivide(-scaleSquared, pivotLower);
    for (let j = 1; j <= last; j++) {
      const a = lower[base + j];
      const b = upper[base + j];
      if (a === 0n && b === 0n) continue;
      const [multiplierLower, multiplierUpper] = multiply(a, b, inverseLower, inverseUpper, bits);
      const rowStart = (pivot + j) * stride;
      for (let k = j; k <= last; k++) {
        const c = lower[base + k];
        const d = upper[base + k];
        if (c === 0n && d === 0n) continue;
        const [changeLower, changeUpper] = multiply(multiplierLower, multiplierUpper, c, d, bits);
        const entry = rowStart + k - j;
        lower[entry] -= changeUpper;
        upper[entry] -= changeLower;
      }
    }
  }
  return negative;
}

export function shiftedGridInertia(surrounding, shiftNumerator, shiftDenominator) {
  // A pivot interval containing zero is inconclusive, never a sign decision.
  for (const bits of [96n, 192n, 384n]) {
    const negative = intervalInertia(surrounding, shiftNumerator, shiftDenominator, bits);
    if (negative !== null) return { negative, bits: Number(bits) };
  }
  return null;
}
