// Floating-point experiments for the shell-trace sufficient condition for (S).
// A positive margin in this scan is evidence for this family, not a certificate.
const j = 3.8317059702075125;
const J = j ** 2;
const samples = Number(process.argv[2] ?? 10000);
const compareJunction = process.argv.includes("--junction");
const compareMode2 = compareJunction || process.argv.includes("--mode2");
if (!Number.isSafeInteger(samples) || samples < 1) throw new Error("Use a positive sample count.");

function boundaryLogDerivative(order, x) {
  let term = 1;
  let sum = 1;
  let derivative = order;
  for (let n = 1; n <= 24; n++) {
    term *= -(x * x / 4) / (n * (n + order));
    sum += term;
    derivative += (order + 2 * n) * term;
  }
  return derivative / sum;
}

function test(layers, stepLimit, retainMode2 = false) {
  let areaFactor = 1;
  let end = 0;
  for (const { q, width } of layers) {
    areaFactor += q * Math.exp(2 * end) * Math.expm1(2 * width);
    end += width;
  }
  const a = 1 / Math.sqrt(areaFactor);
  const mu0 = boundaryLogDerivative(1, j * a);
  const mu1 = boundaryLogDerivative(Math.sqrt(6), j * a);
  let x = 0, w = 1, v = mu1, integral = 0;
  let firstMoment = 0;
  let secondMoment = 0;
  for (const { q, width } of layers) {
    const count = Math.ceil(width / stepLimit);
    const d = width / count;
    const potential = 9 / (4 * q * q);
    const acceleration = (at, value) => (potential - J * a * a * Math.exp(2 * at)) * value;
    let layerIntegral = 0;
    for (let i = 0; i < count; i++) {
      const w1 = w;
      const k1 = acceleration(x, w1);
      const v2 = v + d * k1 / 2, w2 = w + d * v / 2;
      const k2 = acceleration(x + d / 2, w2);
      const v3 = v + d * k2 / 2, w3 = w + d * v2 / 2;
      const k3 = acceleration(x + d / 2, w3);
      const v4 = v + d * k3, w4 = w + d * v3;
      const k4 = acceleration(x + d, w4);
      const nextW = w + (d / 6) * (v + 2 * v2 + 2 * v3 + v4);
      if (Math.min(w1, w2, w3, w4, nextW) <= 0) return { a, ratio: Infinity };
      const increment = (d / 6) * (1 / w1 ** 2 + 2 / w2 ** 2 + 2 / w3 ** 2 + 1 / w4 ** 2);
      integral += q * increment;
      layerIntegral += increment;
      w = nextW;
      v += (d / 6) * (k1 + 2 * k2 + 2 * k3 + k4);
      x += d;
    }
    if (retainMode2) {
      const arcMoment = q === 1 ? 0 : Math.SQRT2 * Math.sin(2 * Math.PI * q) / (2 * Math.PI);
      firstMoment += layerIntegral * arcMoment;
      secondMoment += layerIntegral * (q + Math.sin(4 * Math.PI * q) / (4 * Math.PI));
    }
  }
  const delta = mu1 - mu0;
  const ratio = delta * integral;
  if (!retainMode2) return { a, ratio };
  const c = boundaryLogDerivative(Math.sqrt(21), j * a) - mu1;
  const reduction = delta * c * firstMoment ** 2 / (1 + c * secondMoment);
  return { a, ratio, correctedRatio: ratio - reduction, reduction, c, firstMoment, secondMoment };
}

let state = 0x220173ac;
function random() {
  state ^= state << 13;
  state ^= state >>> 17;
  state ^= state << 5;
  return (state >>> 0) / 4294967296;
}

let worst = null;
let exceeded = 0;
const highest = [];
let highestMultiLayer = null;
let highestInteriorMultiLayer = null;
let highestThreePlus = null;
for (let i = 0; i < samples; i++) {
  const layerCount = 1 + Math.floor(random() * 8);
  const coverage = Array.from({ length: layerCount }, () => 0.1 + 0.9 * random()).sort((a, b) => b - a);
  const layers = coverage.map(q => ({ q, width: 0.01 + 0.99 * random() }));
  const result = test(layers, 0.005);
  if (result.ratio >= 1) exceeded++;
  const sample = { ...result, layers, index: i + 1 };
  if (!worst || result.ratio > worst.ratio) worst = sample;
  if (compareMode2) {
    highest.push(sample);
    highest.sort((a, b) => b.ratio - a.ratio);
    if (highest.length > 3) highest.pop();
    if (layerCount > 1 && (!highestMultiLayer || result.ratio > highestMultiLayer.ratio)) highestMultiLayer = sample;
    if (compareJunction && layerCount >= 3 && (!highestThreePlus || result.ratio > highestThreePlus.ratio)) highestThreePlus = sample;
    if (layerCount > 1 && result.a > 1 / 28 && result.a < 0.935 && coverage[0] > 0.5
      && (!highestInteriorMultiLayer || result.ratio > highestInteriorMultiLayer.ratio)) highestInteriorMultiLayer = sample;
  }
}

if (compareMode2) {
  const cases = highest.map(({ index, layers }) => ({ name: `scan #${index}`, layers }));
  if (highestMultiLayer && !highest.some(({ index }) => index === highestMultiLayer.index)) {
    cases.push({ name: `highest multilayer #${highestMultiLayer.index}`, layers: highestMultiLayer.layers });
  }
  if (highestInteriorMultiLayer && highestInteriorMultiLayer !== highestMultiLayer
    && !highest.some(({ index }) => index === highestInteriorMultiLayer.index)) {
    cases.push({ name: `highest interior multilayer #${highestInteriorMultiLayer.index}`, layers: highestInteriorMultiLayer.layers });
  }
  if (highestThreePlus) {
    cases.push({ name: `highest with at least three layers #${highestThreePlus.index}`, layers: highestThreePlus.layers });
  }

  // Same normalized squared radii as the two-layer witness in the research note.
  const coreSquared = 0.25;
  const middleSquared = coreSquared + 0.7 * (1 - coreSquared) / 0.99;
  const endSquared = middleSquared + 0.3 * (1 - coreSquared) / 0.55;
  cases.push({ name: "two-layer witness at a=1/2", layers: [
    { q: 0.99, width: Math.log(middleSquared / coreSquared) / 2 },
    { q: 0.55, width: Math.log(endSquared / middleSquared) / 2 },
  ] });
  const a = 0.934;
  cases.push({ name: "q=1 limit at a=0.934", layers: [{ q: 1, width: -Math.log(a) }] });
  const comparisons = cases.map(({ name, layers }) => {
    const coarse = test(layers, 0.00125, true);
    const fine = test(layers, 0.0003125, true);
    return {
      name, layers, ...fine,
      crossesTarget: fine.ratio > 1 && fine.correctedRatio <= 1,
      refinementChange: Math.max(Math.abs(fine.ratio - coarse.ratio), Math.abs(fine.correctedRatio - coarse.correctedRatio)),
    };
  });
  if (compareJunction) {
    const { shellBound } = await import("./k3-s-shell-junction.mjs");
    for (const item of comparisons.filter(item => item.layers.every(layer => layer.q < 1))) {
      const mu = boundaryLogDerivative(Math.sqrt(6), j * item.a);
      const delta = mu - boundaryLogDerivative(1, j * item.a);
      const compute = (order, step) => delta * shellBound(item.layers, j * item.a, mu, order, step);
      item.junction = compute(20, 0.00025);
      item.junctionRefinement = Math.abs(item.junction - compute(10, 0.001));
      if (item.layers.length === 1) {
        const layer = item.layers[0];
        const halves = Array.from({ length: 2 }, () => ({ q: layer.q, width: layer.width / 2 }));
        const split = delta * shellBound(halves, j * item.a, mu, 20, 0.00025);
        if (Math.abs(split - item.junction) > 1e-9) throw new Error("Equal-width junction mismatch");
      }
    }
  }
  console.log(JSON.stringify({ samples, criterionAtOrAboveOne: exceeded, comparisons }, null, 2));
} else {
  const { index, ...worstProfile } = worst;
  console.log(JSON.stringify({
    samples,
    criterionAtOrAboveOne: exceeded,
    worst: worstProfile,
    worstRefined: test(worst.layers, 0.00125),
  }, null, 2));
}
