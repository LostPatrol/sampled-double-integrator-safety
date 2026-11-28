// Evaluate conservative depth bounds with outward-rounded model constants and exact integer counts.
import assert from "node:assert/strict";
import { referenceOrbit, junctionActuator, format } from "./global-capture-certificates.mjs";
import {
  scale, one, point, integer, add, sub, mul, div, neg, exactHold, asNumber, parseCoordinate,
} from "./kernel-certificates.mjs";

const args = process.argv.slice(2);
const option = (key, fallback) => args.find(value => value.startsWith("--" + key + "="))
  ?.split("=")[1] ?? fallback;
const exact = value => point(parseCoordinate(value));
const abs = x => x < 0n ? -x : x;
const min = (...values) => values.reduce((a, b) => a < b ? a : b);
const max = (...values) => values.reduce((a, b) => a > b ? a : b);
const absMax = ([lo, hi]) => max(abs(lo), abs(hi));

/** Enclose the fixed-point square root by exact integer square roots. */
function squareRoot(value) {
  assert.ok(value[0] >= 0n);
  const floorRoot = n => {
    let lo = 0n;
    let hi = n + 1n;
    while (hi - lo > 1n) {
      const mid = (lo + hi) / 2n;
      if (mid ** 2n <= n) lo = mid;
      else hi = mid;
    }
    return lo;
  };
  const upperTarget = value[1] * scale;
  const upper = floorRoot(upperTarget);
  return [floorRoot(value[0] * scale), upper + (upper ** 2n < upperTarget ? 1n : 0n)];
}

/** Return an integer b such that 2^(-b) is below the positive fixed-point value. */
function reciprocalBits(value) {
  assert.ok(value > 0n);
  let bits = 0n;
  while (value < scale) {
    value *= 2n;
    bits++;
  }
  return bits;
}

/** Find the first passing exponent for an increasing exact integer predicate. */
function firstExponent(passes) {
  if (passes(0n)) return 0n;
  let lo = 0n;
  let hi = 1n;
  while (!passes(hi)) hi *= 2n;
  while (hi - lo > 1n) {
    const middle = (lo + hi) / 2n;
    if (passes(middle)) hi = middle;
    else lo = middle;
  }
  return hi;
}

/** Count contractions without rounding the iterated geometric bound. */
function geometricSteps(rate, upper, target) {
  assert.ok(0n <= rate && rate < scale && target > 0n);
  return firstExponent(n => upper * rate ** n <= target * scale ** n);
}

/** Enclose the derivative of the reflected block on an interior turn-time interval. */
function blockJacobian(end, prefix, time) {
  const { A, C } = exactHold(time);
  const slope = div(A, C);
  const rows = [
    [sub(div(end.C, C), one), sub(mul(end.C, slope), end.A)],
    [div(end.A, C), sub(mul(end.A, slope), end.E)],
  ];
  return rows.map(([a, b]) => [a, add(mul(a, prefix.A), mul(b, prefix.E))]);
}

/** Obtain both eigenvalues, the two velocity components, and the left coordinate rows. */
function spectralData([[a, b], [c, d]]) {
  assert.ok([a, b, c, d].every(value => value[0] > 0n));
  const trace = add(a, d);
  const diff = sub(a, d);
  const discr = squareRoot(add(mul(diff, diff), mul(integer(4), mul(b, c))));
  const perron = div(add(trace, discr), integer(2));
  const stable = div(sub(trace, discr), integer(2));
  const p = div(sub(perron, a), b);
  const q = div(sub(stable, a), b);
  const coordinate = div(one, sub(p, q));
  const left = [mul(neg(q), coordinate), coordinate];
  const leftStable = [mul(p, coordinate), neg(coordinate)];
  assert.ok(p[0] > 0n && q[1] < 0n && left.every(row => row[0] > 0n));
  return { perron, stable, p, q, left, leftStable };
}

/** Compute the turn equation's shift coefficient at a fixed phase. */
function turnSlope(coefficients) {
  return sub(coefficients.A, div(mul(coefficients.C, coefficients.E), coefficients.A));
}

/** Certify a noncaptured contraction cone and a slower ordered-gap decay in one local box. */
function localBox(orbit, prefix, fraction) {
  const { eta, wall, reference } = orbit;
  const { turn, xLast, lastSpeed } = reference;
  const data = spectralData(blockJacobian(orbit, prefix, turn));
  const { perron, stable, p, q, left, leftStable } = data;
  const gap = perron[0] - absMax(stable);
  assert.ok(gap > 0n);
  const nu = point(absMax(stable) + gap / fraction);
  const chi = point(perron[0] - gap / fraction);
  assert.ok(0n < nu[0] && nu[0] < chi[0] && nu[0] < scale);
  const slopeBound = max(scale, div(neg(q), p)[1],
    div(point(absMax(add(one, mul(eta, q)))), add(one, mul(eta, p)))[1]);
  const coordinateBound = add(mul(point(slopeBound), point(max(scale, p[1]))),
    point(max(scale, absMax(q))))[1];
  const minPoint = phase => {
    const k = turnSlope(exactHold(point(phase)));
    return {
      value: sub(add(xLast, mul(k, lastSpeed)), wall),
      slope: add(one, add(prefix.A, mul(k, prefix.E))),
    };
  };
  for (let pad = parseCoordinate("0.01"); pad > 1n; pad /= 2n) {
    const lo = turn[0] - pad;
    const hi = turn[1] + pad;
    if (lo <= 0n || hi >= scale) continue;
    const earlier = minPoint(lo);
    const later = minPoint(hi);
    if (earlier.value[1] >= 0n || later.value[0] <= 0n) continue;
    const t = blockJacobian(orbit, prefix, [lo, hi]);
    const component = (row, column) => add(mul(row[0], t[0][column]), mul(row[1], t[1][column]));
    if ([0, 1].some(i => component(left, i)[0] < mul(chi, left[i])[1])) continue;
    const error = [0, 1].map(i => absMax(sub(component(leftStable, i), mul(stable, leftStable[i]))));
    if (mul(point(error[0] + error[1]), point(coordinateBound))[1] > nu[0] - absMax(stable)) continue;
    const radius = min(div(point(-earlier.value[1]), earlier.slope)[0],
      div(point(later.value[0]), later.slope)[0]) / 2n;
    if (radius > 0n) return { ...data, nu, chi, radius, coordinateBound };
  }
  return undefined;
}

/** Combine the geometric entrance and spectral separation for one local box. */
function depthForBox(orbit, d, prefix, local, nBrake, deltaBits) {
  const { wall: W, eta, prefixLength, reference } = orbit;
  const { b, c, z, speed, sigma } = reference;
  const { radius, coordinateBound, left, leftStable, nu, chi } = local;
  const rho0 = min(radius, div(point(radius),
    mul(point(coordinateBound), point(absMax(leftStable[0]) + absMax(leftStable[1]))))[0]);
  const theta0 = div(sub(W, b), speed);
  const denom = add(d, eta);
  const lambda = div(sub(sigma, eta), denom);
  const negativeStep = max(0n, div(sub(sigma, theta0), add(d, theta0))[1]);
  const qMax = max(z[1], div(sub(W, c), eta)[1]);
  const qPositive = mul(point(max(scale, sigma[1])), point(qMax))[1];
  const qNegative = mul(point(max(scale, eta[1])), point(qMax))[1];
  let firstBlocks = 0n;
  if (lambda[1] >= 0n) {
    firstBlocks = 2n + geometricSteps(lambda[1], qPositive, rho0)
      + geometricSteps(negativeStep, qNegative, rho0);
  }
  if (lambda[0] < 0n) {
    const twoStep = add(mul(point(lambda[0]), point(lambda[0])),
      div(mul(integer(2), sub(eta, theta0)), denom))[1];
    firstBlocks = max(firstBlocks, 2n + 2n * geometricSteps(max(negativeStep, twoStep), qNegative, rho0));
  }

  // Compare the ordered gap and transverse bound using exact integer powers.
  const g = div(sub(one, d), d)[0];
  const blockGain = mul(prefix.E, point(g))[0];
  assert.ok(g > 0n && blockGain > 0n);
  const gapNumerator = mul(mul(point(max(left[0][1], div(left[1], eta)[1])),
    add(one, eta)), point(radius))[1];
  const product = left[1][0] * orbit.E[0] ** nBrake * g * blockGain ** firstBlocks;
  const divisor = scale ** (nBrake + firstBlocks + 2n) * 2n ** deltaBits;
  const localBlocks = 1n + firstExponent(n => product * chi[0] ** n * scale
    > gapNumerator * divisor * nu[0] ** n);
  const m = BigInt(prefixLength + 1);
  return { sufficientDepth: nBrake + m * (firstBlocks + localBlocks), firstBlocks, localBlocks, local };
}

/** Bound the common certificate depth and verify the seed slope gap in the lower proof. */
function depthBound(orbit, epsilon) {
  const { wall: W, prefixLength, reference } = orbit;
  const { b, c, z, speed } = reference;
  const prefix = exactHold(integer(prefixLength));
  const d = div(orbit.C, orbit.A);
  const k = sub(one, d);
  const rho = mul(integer(2), orbit.A);
  const a = neg(orbit.net);
  const V = div(add(mul(integer(2), W), mul(orbit.C, add(orbit.actuator, one))), orbit.A);
  const peak = sub(W, c);
  // An extra brake after the reference prefix must terminate, even at the fastest reflected speed.
  const block = exactHold(integer(prefixLength + 1));
  const reflectedSpeed = add(speed, div(peak, orbit.eta));
  const extraBrake = sub(mul(block.E, reflectedSpeed), mul(block.A, a));
  assert.ok(extraBrake[1] < 0n, "the interval could not certify termination of the extra brake");
  const seedGap = min(scale, z[0] / 2n, div(mul(peak, rho), mul(integer(2), mul(d, speed)))[0]);
  const V0 = point(max(scale, V[1]));
  const chordSlope = max(scale, div(one, d)[1]);
  const marginConstant = min(scale / 2n,
    div(point(seedGap), mul(integer(128), mul(V0, point(chordSlope))))[0]);
  const deltaBits = reciprocalBits(min(epsilon, scale)) + 6n + reciprocalBits(marginConstant);

  // A saturated prefix must reach nonpositive speed within this many holds.
  let nBrake = 0n;
  const velocityLoss = mul(orbit.A, a);
  for (let v = V[1]; v > 0n; v = sub(mul(orbit.E, point(v)), velocityLoss)[1]) nBrake++;
  let best;
  for (const fraction of [4n, 8n, 16n, 64n, 256n, 1024n, 4096n, 16384n]) {
    const box = localBox(orbit, prefix, fraction);
    if (!box) continue;
    const bound = depthForBox(orbit, d, prefix, box, nBrake, deltaBits);
    if (!best || bound.sufficientDepth < best.sufficientDepth) best = bound;
  }
  assert.ok(best, "the fixed precision could not certify a local box");
  const { local, sufficientDepth, firstBlocks, localBlocks } = best;

  // The rightmost seed tangent is the larger of the polygon and wall-rest secants.
  const nextV = prefixLength ? sub(mul(orbit.E, speed), velocityLoss) : neg(z);
  const polygonSlope = div(add(mul(k, speed), mul(d, nextV)), sub(speed, nextV));
  const wallSlope = div(sub(W, b), speed);
  const stableSlope = div(neg(one), local.q);
  const lowerWitnessGap = stableSlope[0] - max(polygonSlope[1], wallSlope[1]);
  assert.ok(lowerWitnessGap > 0n && local.stable[0] > 0n,
    "the fixed precision could not separate the stable tangent from the seed edge");

  // Quantify the strictly concave true boundary arc in the lower-bound construction.
  const tau = orbit.atTurn;
  const Kt = add(prefix.A, mul(prefix.E, turnSlope(tau)));
  const direction = sub(stableSlope, Kt);
  const turningRate = div(mul(tau.C, tau.E), mul(tau.A, tau.A));
  const projectionGain = add(mul(local.left[0], orbit.C), mul(local.left[1], orbit.A));
  const mixedTerm = mul(div(tau.A, mul(tau.C, tau.C)), mul(direction, direction));
  const fbb = div(mul(projectionGain, mixedTerm), mul(turningRate, reference.lastSpeed));
  const mainCurvature = div(neg(fbb), sub(local.perron, mul(local.stable, local.stable)));
  const boundaryCurvature = div(mul(mainCurvature, add(one, mul(stableSlope, local.p))),
    mul(stableSlope, mul(stableSlope, stableSlope)));
  assert.ok(direction[0] > 0n && boundaryCurvature[1] < 0n);
  return {
    brakingHolds: prefixLength + 1,
    perronInterval: local.perron.map(value => format(value)),
    stableInterval: local.stable.map(value => format(value)),
    seedSlopeGapLower: format(lowerWitnessGap), localRadius: format(local.radius),
    extraBrakeSpeedUpper: format(extraBrake[1]),
    boundaryCurvatureInterval: boundaryCurvature.map(value => format(value)),
    leadingDepthCoefficientApprox: (prefixLength + 1)
      / Math.log(asNumber(local.perron[0]) / asNumber(local.stable[0])),
    deltaAtLeastPowerOfTwo: "-" + deltaBits,
    prefixBrakeHolds: String(nBrake), firstBlocks: String(firstBlocks), localBlocks: String(localBlocks),
    sufficientDepth: String(sufficientDepth),
  };
}

const actuator = args.includes("--junction") ? junctionActuator() : exact(option("actuator", "1.85"));
const epsilon = parseCoordinate(option("epsilon", "0.001"));
assert.ok(epsilon > 0n);
console.log(JSON.stringify({
  actuator: actuator.map(value => format(value)), epsilon: format(epsilon),
  ...depthBound(referenceOrbit(actuator), epsilon),
}, null, 2));
