// Reproducible outward-rounded certificates for the normalized one-hold parameter class.
import assert from "node:assert/strict";
import { pathToFileURL } from "node:url";
import { hold, positionPeak, solveOneHold, wallSpeedExample } from "./damped-threshold.mjs";
import { checkpointPre, velocity, witness } from "./critical-kernel.mjs";

const args = process.argv.slice(2);
const option = (key, fallback) => args.find(value => value.startsWith("--" + key + "="))
  ?.split("=")[1] ?? fallback;
// All interval endpoints share this decimal fixed-point grid.
const requestedDigits = Number(option("digits", "20"));
assert.ok(Number.isSafeInteger(requestedDigits) && requestedDigits >= 20,
  "--digits must be an integer >= 20");
const digits = Math.max(requestedDigits, ...args.map(arg => /\.([0-9]+)$/.exec(arg)?.[1].length ?? 0));
const scale = 10n ** BigInt(digits);
const zero = [0n, 0n];
const one = [scale, scale];
const damping = parseCoordinate(option("damping", "2"));
const actuator = parseCoordinate(option("actuator", "1.85"));
const model = {
  damping: asNumber(damping),
  period: 1,
  disturbance: 1,
  actuator: asNumber(actuator),
};
assert.ok(damping >= 0n && actuator > scale);
const brakingMargin = actuator - scale;
const maximumNet = actuator + scale;

/** Round an exact integer fraction downward, including negative numerators. */
function floorDivide(a, b) {
  if (b < 0n) return floorDivide(-a, -b);
  return a / b - (a % b < 0n ? 1n : 0n);
}
const ceilDivide = (a, b) => -floorDivide(-a, b);
const point = x => [x, x];
const add = ([a, b], [c, d]) => [a + c, b + d];
const sub = ([a, b], [c, d]) => [a - d, b - c];
const neg = ([a, b]) => [-b, -a];
const integer = n => point(BigInt(n) * scale);
const minimum = values => values.reduce((a, b) => a < b ? a : b);
const maximum = values => values.reduce((a, b) => a > b ? a : b);
const absolute = x => x < 0n ? -x : x;
/** Convert only for floating-point proposals, even at high working precision. */
function asNumber(x) {
  return Number(x / (scale / 10n ** 20n)) / 1e20;
}

/** Encode a finite proposal as an exact decimal. It acquires no certificate yet. */
function decimal(value) {
  const [whole, fraction] = Math.abs(value).toFixed(16).split(".");
  const encoded = BigInt(whole + fraction) * (scale / 10n ** 16n);
  return value < 0 ? -encoded : encoded;
}

/** Parse an input decimal as an exact fixed-point state coordinate. */
function parseCoordinate(value) {
  const match = /^([+-]?)(\d+)(?:\.(\d+))?$/.exec(value);
  assert.ok(match && (match[3]?.length ?? 0) <= digits,
    `state coordinates must be decimals with at most ${digits} fractional places`);
  const [, minus, whole, fraction = ""] = match;
  const magnitude = BigInt(whole) * scale + BigInt(fraction.padEnd(digits, "0"));
  return minus === "-" ? -magnitude : magnitude;
}

/** Outward-rounded fixed-point interval product. */
function mul([a, b], [c, d]) {
  const products = [a * c, a * d, b * c, b * d];
  return [floorDivide(minimum(products), scale), ceilDivide(maximum(products), scale)];
}

/** Outward-rounded interval division with a nonzero denominator. */
function div([a, b], [c, d]) {
  assert.ok(c > 0n || d < 0n);
  const vertices = [[a, c], [a, d], [b, c], [b, d]];
  return [
    minimum(vertices.map(([n, h]) => floorDivide(n * scale, h))),
    maximum(vertices.map(([n, h]) => ceilDivide(n * scale, h))),
  ];
}

/** Enclose exp(-x) by an alternating series and repeated squaring. */
function expMinus(argument) {
  assert.ok(argument[0] >= 0n);
  let reduced = argument;
  let squarings = 0;
  while (reduced[1] > 2n * scale) {
    reduced = div(reduced, integer(2));
    squarings++;
  }
  let term = one;
  let sum = one;
  // Beyond this index, the alternating terms have decreasing magnitude.
  const terms = Math.max(36, digits + 16);
  for (let n = 1; n <= terms; n++) {
    term = div(mul(term, reduced), integer(n));
    sum = n % 2 === 0 ? add(sum, term) : sub(sum, term);
  }
  const remainder = div(mul(term, reduced), integer(terms + 1))[1];
  sum = [sum[0] - remainder, sum[1]];
  for (let k = 0; k < squarings; k++) sum = mul(sum, sum);
  return sum;
}

/** Rigorous hold coefficients, including the zero-damping limit. */
function exactHold(time) {
  if (damping === 0n) return { E: one, A: time, C: div(mul(time, time), integer(2)) };
  const gamma = point(damping);
  const E = expMinus(mul(gamma, time));
  const A = div(sub(one, E), gamma);
  const C = div(sub(time, A), gamma);
  return { E, A, C };
}

/** Prove critical constants from the sign-changing scalar root before use. */
function criticalConstants() {
  const end = exactHold(one);
  const d = div(end.C, end.A);
  const k = sub(one, d);
  const approximate = solveOneHold(model);
  const proposalEnd = hold(model.damping, 1);
  const net = -(proposalEnd.decay * approximate.speed + approximate.overshoot)
    / proposalEnd.velocityGain;
  const turn = Math.log1p(-model.damping * approximate.speed / net) / model.damping;
  let tLow = decimal(turn - 1e-12);
  let tHigh = decimal(turn + 1e-12);
  const root = t => {
    const at = exactHold(point(t));
    const G = div(at.C, end.A);
    return add(mul(integer(2), sub(at.A, mul(add(one, end.E), G))), sub(d, k));
  };
  assert.ok(root(tLow)[0] > 0n && root(tHigh)[1] < 0n);
  while (tHigh - tLow > 2n) {
    const middle = (tLow + tHigh) / 2n;
    const value = root(middle);
    if (value[0] > 0n) tLow = middle;
    else if (value[1] < 0n) tHigh = middle;
    else break;
  }
  const turnInterval = [tLow, tHigh];
  const at = exactHold(turnInterval);
  const q = div(sub(at.E, end.E), sub(one, at.E));
  const rho = mul(integer(2), end.A);
  const z = div(mul(rho, q), sub(one, q));
  const speed = add(rho, z);
  const b = div(mul(sub(d, k), speed), integer(2));
  const c = sub(mul(integer(2), end.C), b);
  const slope = div(sub(c, b), add(speed, z));
  const strip = sub(c, mul(slope, z));
  const eta = div(sub(mul(integer(2), at.A), end.A), add(one, end.E));
  const support = add(b, mul(eta, speed));
  const wall = mul(integer(2), at.C);
  const required = add(one, div(add(mul(end.E, speed), z), end.A));
  assert.ok(required[1] < actuator);
  return {
    ...end, wall, b, c, speed, z, rho, k, slope, strip, eta, support, G: div(at.C, end.A),
    turnInterval, atTurn: at,
  };
}

/** Apply the exact coefficient intervals to one rational state and held input. */
function propagate(coefficients, x, v, q) {
  return [
    add(point(x), add(mul(coefficients.A, point(v)), mul(coefficients.C, point(q)))),
    add(mul(coefficients.E, point(v)), mul(coefficients.A, point(q))),
  ];
}

/** Certify the upper intersample wall by bracketing any positive-velocity zero. */
function verifyPeak(constants, x, v, q) {
  if (x > constants.wall[0]) return false;
  const [lastX, lastV] = propagate(constants, x, v, q);
  if (lastX[1] > constants.wall[0]) return false;
  if (v <= 0n || q >= 0n || lastV[0] >= 0n) return true;
  const guessedTime = Math.log1p(-model.damping * asNumber(v) / asNumber(q)) / model.damping;
  const low = maximum([0n, decimal(guessedTime - 1e-10)]);
  const high = minimum([scale, decimal(guessedTime + 1e-10)]);
  if (low > high) return false;
  const [, before] = propagate(exactHold(point(low)), x, v, q);
  const [, after] = propagate(exactHold(point(high)), x, v, q);
  return before[0] >= 0n && (high === scale || after[1] <= 0n)
    && propagate(exactHold([low, high]), x, v, q)[0][1] <= constants.wall[0];
}

/** Enclose the stopping distance for a proposed wall velocity using a verified turn bracket. */
function wallBrakingDistance(speed) {
  const turn = Math.log1p(model.damping * asNumber(speed) / asNumber(brakingMargin)) / model.damping;
  const low = decimal(turn - 1e-10);
  const high = decimal(turn + 1e-10);
  assert.ok(low >= 0n && high < scale);
  const [, before] = propagate(exactHold(point(low)), 0n, speed, -brakingMargin);
  const [, after] = propagate(exactHold(point(high)), 0n, speed, -brakingMargin);
  assert.ok(before[0] > 0n && after[1] < 0n);
  return propagate(exactHold([low, high]), 0n, speed, -brakingMargin)[0];
}

/** Verify the strict hypotheses of the complete deterministic characterization. */
function verifyDeterministicClass(constants) {
  const guess = wallSpeedExample(model).speed;
  const X = [decimal(guess - 1e-7), decimal(guess + 1e-7)];
  const width = mul(integer(2), constants.wall);
  assert.ok(wallBrakingDistance(X[0])[1] < width[0]
    && wallBrakingDistance(X[1])[0] > width[1]);
  const y = sub(mul(point(brakingMargin), constants.A), mul(constants.E, X));
  assert.ok(y[0] > 0n && y[1] < constants.z[0] && X[0] > constants.speed[1]);
  const lambda = sub(div(one, mul(integer(2), constants.G)), one);
  assert.ok(lambda[0] > 0n && lambda[1] < scale);
  const vB = add(constants.speed, mul(lambda, sub(X, constants.speed)));
  const xB = sub(constants.support, mul(constants.eta, constants.rho));
  const xMin = sub(constants.wall, mul(constants.eta, vB));
  assert.ok(xMin[0] > -constants.wall[0] && xB[1] < constants.wall[0]
    && xB[1] < mul(integer(2), constants.C)[0]);
  assert.ok(vB[1] < add(constants.rho, constants.speed)[0]);
  const strictWall = [constants.wall[0] - decimal(0.000001), constants.wall[1]];
  assert.ok(verifyPeak({ ...constants, wall: strictWall }, xB[1], vB[1], -brakingMargin));
  return { wallSpeed: X, lambda, trapSpeedCap: vB };
}

/** Enclose the peak from a rational state under a rational constant net input. */
function peakInterval(constants, x, v, q) {
  const [lastX, lastV] = propagate(constants, x, v, q);
  if (v <= 0n) return [maximum([x, lastX[0]]), maximum([x, lastX[1]])];
  if (q >= 0n || lastV[0] >= 0n) return lastX;
  const guessed = Math.log1p(-model.damping * asNumber(v) / asNumber(q)) / model.damping;
  if (!Number.isFinite(guessed)) return undefined;
  const low = maximum([0n, decimal(guessed - 2e-14)]);
  const high = minimum([scale, decimal(guessed + 2e-14)]);
  if (low > high) return undefined;
  const before = propagate(exactHold(point(low)), x, v, q)[1];
  const after = propagate(exactHold(point(high)), x, v, q)[1];
  if (before[0] < 0n || (high !== scale && after[1] > 0n)) return undefined;
  return propagate(exactHold([low, high]), x, v, q)[0];
}

/** Prove a parabolic invariant tail with explicit curvature bounds at the turn. */
function certifyTail(constants, modelClass, preferredB) {
  const { atTurn, turnInterval, E, eta, wall, support, speed, rho, G } = constants;
  const lambda = modelClass.lambda;
  const vB = modelClass.trapSpeedCap;
  const prefix = constants.prefix ?? exactHold(zero);
  const lastSpeed = constants.lastSpeed ?? speed;
  const speedFloor = modelClass.trapSpeedFloor ?? rho;
  const positionFloor = modelClass.trapSupportFloor ?? wall;
  const t0 = div(one, integer(2));
  const C0 = exactHold(t0).C;
  assert.ok(turnInterval[0] > t0[1]);
  const qStar = neg(div(mul(atTurn.E, lastSpeed), atTurn.A));
  const qY = div(sub(eta, add(prefix.A, mul(atTurn.A, prefix.E))), atTurn.C);
  const vDelta = div(atTurn.A, atTurn.C);
  const vY = add(mul(atTurn.E, prefix.E), mul(atTurn.A, qY));
  const lambdaSquared = mul(lambda, lambda);
  const beta = div(add(one, point(lambdaSquared[1])), integer(2));
  const squareRemainder = div(beta, mul(sub(beta, point(lambdaSquared[1])), mul(G, G)));
  let B = preferredB ?? scale;
  for (let attempt = 0; attempt < 36; attempt++) {
    // Shrink the strip when curvature or the velocity box requires it.
    const baseRadius = modelClass.tailVelocityRadius ?? 0.01;
    const yBound = decimal(baseRadius / (2 ** (attempt % 6)));
    const radius = mul(point(B), mul(point(yBound), point(yBound)))[0];
    const y = [-yBound, yBound];
    const delta = [0n, radius];
    const v = add(speed, y);
    if (v[0] < speedFloor[1] || v[1] > vB[0] || support[0] - radius < positionFloor[1]) {
      if (attempt % 6 === 5) {
        if (preferredB !== undefined) return undefined;
        B *= 2n;
      }
      continue;
    }
    const qRef = add(qStar, add(div(delta, atTurn.C), mul(qY, y)));
    const velocityAtLastHold = add(lastSpeed, mul(prefix.E, y));
    const curvature = mul(E, sub(mul(point(damping), velocityAtLastHold), qRef));
    const referenceVelocity = add(mul(vDelta, delta), mul(vY, y));
    if (curvature[0] <= 0n || 2n * maximum(referenceVelocity.map(absolute))
      > mul(curvature, sub(turnInterval, t0))[0]) {
      if (attempt % 6 === 5) {
        if (preferredB !== undefined) return undefined;
        B *= 2n;
      }
      continue;
    }
    const gain = div(mul(integer(2), atTurn.C), mul(point(curvature[0]), C0));
    const mDelta = mul(gain, mul(vDelta, vDelta));
    const mY = mul(gain, mul(vY, vY));
    const loss = add(beta, add(div(mY, point(B)),
      mul(add(mDelta, mul(point(B), squareRemainder)), point(radius))));
    if (loss[1] < scale) return { B, radius, contractionLoss: loss[1] };
    if (attempt % 6 === 5) {
      if (preferredB !== undefined) return undefined;
      B *= 2n;
    }
  }
  throw new Error("could not certify a positive-radius tail for these parameters");
}

/** Enclose the greedy reflected successor at a rational corner. */
function greedyCorner(constants, x, v) {
  if (x >= constants.wall[0] || v <= 0n) return undefined;
  const wall = asNumber((constants.wall[0] + constants.wall[1]) / 2n);
  let low = -Math.max(1, model.actuator);
  let high = 0;
  for (let step = 0; step < 45; step++) {
    const q = (low + high) / 2;
    if (asNumber(x) + positionPeak(model.damping, 1, asNumber(v), q) <= wall) low = q;
    else high = q;
  }
  const drift = 2e-12;
  const lo = decimal(low - drift);
  const hi = decimal(high + drift);
  const peakLo = peakInterval(constants, x, v, lo);
  const peakHi = peakInterval(constants, x, v, hi);
  if (!peakLo || !peakHi || peakLo[1] > constants.wall[0] || peakHi[0] < constants.wall[1]) {
    return undefined;
  }
  const q = [lo - 2n * scale, hi - 2n * scale];
  return {
    actionLower: lo - scale,
    actionUpper: hi - scale,
    x: neg(add(point(x), add(mul(constants.A, point(v)), mul(constants.C, q)))),
    v: neg(add(mul(constants.E, point(v)), mul(constants.A, q))),
  };
}

/** Find a finite certified prefix into the analytic parabolic tail. */
function tailWitness(constants, modelClass, tails, x, v, steps) {
  if (x <= -constants.wall[0] || x >= constants.wall[0] || v >= modelClass.wallSpeed[0]) return 0;
  const theta = div(mul(modelClass.wallSpeed, sub(constants.wall, point(x))),
    mul(integer(2), constants.wall));
  if (v <= theta[1]) return 0;
  let xBox = point(x);
  let vBox = point(v);
  for (let n = 0; n <= steps; n++) {
    const R = add(xBox, mul(constants.eta, vBox));
    const delta = sub(constants.support, R);
    if (delta[0] < 0n) return 0;
    const y = sub(vBox, constants.speed);
    const maxY = point(maximum(y.map(absolute)));
    const squared = mul(maxY, maxY);
    if (n > 0 && tails.some(tail =>
      delta[1] <= tail.radius && delta[0] >= mul(point(tail.B), squared)[1])) {
      return n;
    }
    if (n === steps) return 0;
    const first = greedyCorner(constants, xBox[0], vBox[0]);
    if (!first || (n === 0 && first.actionLower < -actuator)) return 0;
    const sameCorner = xBox[0] === xBox[1] && vBox[0] === vBox[1];
    const last = sameCorner ? first : greedyCorner(constants, xBox[1], vBox[1]);
    if (!last) return 0;
    xBox = [first.x[0], last.x[1]];
    vBox = [first.v[0], last.v[1]];
  }
  return 0;
}

/** Check a rational held action into the target with no approximate feasibility tests. */
function certifyAction(constants, target, x, v, u) {
  if (absolute(u) > actuator) return false;
  const high = u + scale;
  const low = u - scale;
  if (!verifyPeak(constants, x, v, high) || !verifyPeak(constants, -x, -v, -low)) return false;
  const [xp, vp] = propagate(constants, x, v, high);
  const [xm, vm] = propagate(constants, x, v, low);
  return target.every(([a, b, bound]) =>
    add(mul(point(a), xp), mul(point(b), vp))[1] <= bound
    && add(mul(point(a), xm), mul(point(b), vm))[0] >= -bound);
}

/** Compute the same-sign convex hull from rational points using exact orientation. */
function safeHull(points) {
  const compare = (a, b) => a < b ? -1 : a > b ? 1 : 0;
  const sorted = points.slice().sort(([x, v], [y, w]) => compare(x, y) || compare(v, w));
  const cross = ([a, b], [c, d], [e, f]) => (c - a) * (f - b) - (d - b) * (e - a);
  const trace = ordered => {
    const hull = [];
    for (const point of ordered) {
      while (hull.length >= 2 && cross(hull.at(-2), hull.at(-1), point) <= 0n) hull.pop();
      hull.push(point);
    }
    return hull.slice(0, -1);
  };
  const vertices = [...trace(sorted), ...trace(sorted.reverse())];
  const cuts = [
    [scale, 0n, maximum(points.map(([x]) => absolute(x)))],
    [0n, scale, maximum(points.map(([, v]) => absolute(v)))],
  ];
  for (let i = 0; i < vertices.length; i++) {
    const [x, v] = vertices[i];
    const [y, w] = vertices[(i + 1) % vertices.length];
    const a = w - v;
    const b = x - y;
    if (a > 0n && b > 0n) {
      cuts.push([a, b, floorDivide(maximum(points.map(([p, speed]) => absolute(a * p + b * speed))), scale)]);
    }
  }
  return cuts;
}

/** Place extra rational section points near the physical walls. */
function positionGrid(axis, grid) {
  const count = BigInt(grid);
  return Array.from({ length: grid + 1 }, (_, index) => {
    const j = BigInt(Math.min(index, grid - index));
    const left = -axis + axis * (2n * j) ** 3n / count ** 3n;
    return 2 * index <= grid ? left : -left;
  });
}

/** Seed the inner hull with rigorously checked points in P and the braking arc. */
function certifiedSeeds(constants, axis, grid) {
  const approximate = solveOneHold(model);
  const { speed, nearCorner, positionLimit, overshoot } = approximate;
  const points = [[axis, 0n], [-axis, 0n]];
  const append = (x, v) => points.push([x, v], [-x, -v]);
  for (const [x, v] of [[nearCorner, speed], [positionLimit, -overshoot], [positionLimit, -speed]]) {
    const p = point(decimal(x * (1 - 1e-8)));
    const q = point(decimal(v * (1 - 1e-8)));
    const mV = add(p, mul(constants.slope, q));
    assert.ok(absolute(p[0]) <= constants.c[0]
      && absolute(q[0]) <= constants.speed[0]
      && maximum(mV.map(absolute)) <= constants.strip[0]);
    append(p[0], q[0]);
  }
  const a = brakingMargin;
  const b = maximumNet;
  const full = wallSpeedExample(model).speed;
  for (const x of positionGrid(axis, grid)) {
    let lower = 0;
    let upper = full;
    for (let iteration = 0; iteration < 50; iteration++) {
      const v = (lower + upper) / 2;
      if (asNumber(x) + positionPeak(model.damping, 1, v, -asNumber(a)) <= asNumber(constants.wall[0])) lower = v;
      else upper = v;
    }
    const v = decimal(lower - 1e-7);
    if (v <= 0n || !verifyPeak(constants, x, v, -a)) continue;
    const [atLow, lowV] = propagate(constants, x, v, -b);
    const [, highV] = propagate(constants, x, v, -a);
    if (x >= -constants.wall[0] && atLow[0] >= -constants.b[0]
      && lowV[0] >= -constants.speed[0] && highV[1] <= 0n) append(x, v);
  }
  assert.ok(points.some(([x, v]) => x === -axis && v > decimal(full - 1e-5)));
  return points;
}

/** Build the exact lower envelope of rational affine functions, preserving the source cuts. */
function envelope(cuts, forVelocity) {
  const lines = cuts.map((cut) => {
    const [a, b, r] = cut;
    return forVelocity ? { p: a, d: b, r, cut } : { p: b, d: a, r, cut };
  }).filter(({ d }) => d > 0n);
  const compare = (a, b) => a < b ? -1 : a > b ? 1 : 0;
  lines.sort((a, b) => compare(a.p * b.d, b.p * a.d) || compare(a.r * b.d, b.r * a.d));
  const active = [];
  for (const line of lines) {
    const previous = active.at(-1);
    if (previous && line.p * previous.d === previous.p * line.d) continue;
    while (active.length) {
      const last = active.at(-1);
      line.start = [line.r * last.d - last.r * line.d, line.p * last.d - last.p * line.d];
      if (!last.start || line.start[0] * last.start[1] > last.start[0] * line.start[1]) break;
      active.pop();
    }
    if (!active.length) delete line.start;
    active.push(line);
  }
  return active;
}

/** Drop redundant lines without inventing any new unverified cut. */
function reduceOuter(cuts) {
  const velocityCuts = cuts.filter(([x, v]) => x === 0n && v > 0n);
  const tightest = velocityCuts.reduce((a, b) => b[2] * a[1] < a[2] * b[1] ? b : a);
  return [tightest, ...envelope(cuts, false).map(({ cut }) => cut)];
}

/** Compute a rounded-outward predecessor over a finite checkpoint set. */
function outerStep(constants, target, checkpoints, speedBox, actuatorLimit = actuator) {
  const wall = point(constants.wall[1]);
  const rows = [[zero, zero, point(actuatorLimit)]];
  for (const { A, C } of checkpoints) rows.push([div(one, C), div(A, C), sub(div(wall, C), one)]);
  for (const [nx, nv, bound] of target) {
    // Exact rescaling prevents a shallow normal from rounding its input gain to zero.
    const length = maximum([nx, nv]);
    const factor = maximum([1n, scale / length]);
    const [a, b, r] = [factor * nx, factor * nv, factor * bound];
    const input = add(mul(point(a), constants.C), mul(point(b), constants.A));
    rows.push([
      div(point(a), input),
      div(add(mul(point(a), constants.A), mul(point(b), constants.E)), input),
      sub(div(point(r), input), one),
    ]);
  }
  rows.sort((a, b) => a[0][0] < b[0][0] ? -1 : a[0][0] > b[0][0] ? 1 : 0);
  const result = [...target];
  for (let i = 0; i < rows.length; i++) {
    for (let j = 0; j < i; j++) {
      const [a, b, r] = rows[i];
      const [c, d, s] = rows[j];
      const x = sub(a, c);
      const v = sub(b, d);
      const nx = maximum([0n, (x[0] + x[1]) / 2n]);
      const nv = maximum([0n, (v[0] + v[1]) / 2n]);
      if (nx === 0n && nv === 0n) continue;
      const errX = maximum(x.map(t => absolute(t - nx)));
      const errV = maximum(v.map(t => absolute(t - nv)));
      const padding = ceilDivide(errX * wall[1] + errV * speedBox, scale);
      result.push([nx, nv, r[1] + s[1] + padding]);
    }
  }
  return reduceOuter(result);
}

/** Lower/upper rounded section bound at a rational position. */
function velocityBound(cuts, x, upper) {
  const divide = upper ? ceilDivide : floorDivide;
  return minimum(cuts.filter(([, b]) => b > 0n).map(([a, b, r]) => divide(r * scale - a * x, b)));
}

/** Bound the gap everywhere, including between sampled positions. */
function globalGap(constants, inner, outer, axis, epsilon) {
  let gap = 0n;
  let section = 0n;
  const record = (bound, x) => {
    if (bound > gap) {
      gap = bound;
      section = x;
    }
  };
  for (const x of [-axis, axis]) {
    record(velocityBound(outer, x, true) - velocityBound(inner, x, false), x);
  }
  for (const { start } of [...envelope(inner, true), ...envelope(outer, true)]) {
    if (!start) continue;
    const lo = floorDivide(start[0] * scale, start[1]);
    const hi = ceilDivide(start[0] * scale, start[1]);
    if (lo < -axis || hi > axis) continue;
    const at = velocityBound(outer, lo, true) - velocityBound(inner, hi, false);
    record(at, (lo + hi) / 2n);
  }
  // At the left end, same-sign constraints permit moving a safe inward velocity to the wall.
  const left = velocityBound(outer, -constants.wall[1], true) - velocityBound(inner, -axis, false);
  // At the right end use maximum braking and a short positive time.
  const shortTime = epsilon === undefined
    ? decimal(0.0001) : minimum([decimal(0.0001), maximum([1n, epsilon / 4n])]);
  const short = exactHold(point(shortTime));
  const nearWall = add(point(constants.wall[1] - axis), mul(point(brakingMargin), short.C));
  const right = div(nearWall, short.A)[1];
  record(left, -axis);
  record(right, axis);
  return { gap, section };
}

/** Generate and certify bounds for the entire benchmark position domain. */
function run(grid, iterations, query, epsilon) {
  assert.ok(Number.isSafeInteger(grid ** 2) && grid >= 2 && Number.isInteger(grid));
  assert.ok(Number.isSafeInteger(iterations) && iterations >= 1);
  const constants = criticalConstants();
  const deterministicClass = verifyDeterministicClass(constants);
  const tail = certifyTail(constants, deterministicClass);
  const bulkTail = certifyTail(constants, deterministicClass, 16n * scale);
  const tails = bulkTail ? [tail, bulkTail] : [tail];
  // The first sampled endpoint gives a valid global speed limit.
  const speedBox = div(add(mul(integer(2), constants.wall), mul(point(maximumNet), constants.C)),
    constants.A)[1];
  const positionMargin = epsilon === undefined
    ? decimal(2e-9) : maximum([100n, minimum([decimal(2e-9), epsilon * epsilon / (100n * scale)])]);
  const axis = constants.wall[0] - positionMargin;
  const posWidth = asNumber(constants.wall[0]);
  const checkpoints = Array.from({ length: grid }, (_, i) =>
    exactHold(div(integer((i + 1) ** 2), integer(grid ** 2))));
  const approximateCheckpoints = Array.from({ length: grid }, (_, i) =>
    hold(model.damping, ((i + 1) / grid) ** 2));
  const positions = positionGrid(axis, 2 * grid);
  const points = certifiedSeeds(constants, axis, 2 * grid);
  let inner = safeHull(points);
  const eta = constants.eta[0];
  const support = constants.support[1] + ceilDivide((constants.eta[1] - eta) * speedBox, scale);
  let outer = [[scale, 0n, constants.wall[1]], [0n, scale, speedBox], [scale, eta, support]];
  let certified = 0;
  let tailWitnesses = 0;
  let longestTailPrefix = 0;
  const tailSteps = Number(option("tail-steps", "8"));
  assert.ok(Number.isSafeInteger(tailSteps) && tailSteps > 0);
  for (let iteration = 0; iteration < iterations; iteration++) {
    outer = outerStep(constants, outer, checkpoints, speedBox);
    const numeric = inner.map(line => line.map(asNumber));
    const proposal = checkpointPre(model, posWidth, asNumber(speedBox), numeric, approximateCheckpoints);
    for (const x of positions) {
      const current = velocityBound(inner, x, false);
      let low = asNumber(current);
      let high = velocity(proposal, asNumber(x));
      for (let step = 0; step < 26 && high > low + 2e-9; step++) {
        const candidate = decimal((high + low) / 2);
        const u = witness(model, posWidth, numeric, asNumber(x), asNumber(candidate));
        if (u !== undefined && certifyAction(constants, inner, x, candidate, decimal(u))) {
          low = asNumber(candidate);
          points.push([x, candidate], [-x, -candidate]);
          certified++;
        } else {
          high = asNumber(candidate);
        }
      }
      // Try finite capture independently of the previous polygon predecessor.
      let tailHigh = asNumber(velocityBound(outer, x, true));
      for (let attempt = 0; attempt < 3 && tailHigh > low + 3e-9; attempt++) {
        const candidate = decimal((tailHigh + low) / 2);
        const prefix = tailWitness(constants, deterministicClass, tails, x, candidate, tailSteps);
        if (prefix > 0) {
          low = asNumber(candidate);
          points.push([x, candidate], [-x, -candidate]);
          tailWitnesses++;
          longestTailPrefix = Math.max(longestTailPrefix, prefix);
        } else {
          tailHigh = asNumber(candidate);
        }
      }
    }
    inner = safeHull(points);
  }
  const { gap, section } = globalGap(constants, inner, outer, axis, epsilon);
  const aboutCenter = [velocityBound(inner, 0n, false), velocityBound(outer, 0n, true)];
  // Round the displayed certificates outward to nine decimal places.
  const reportingUnit = scale / 10n ** 9n;
  let classification;
  if (query) {
    const [x, v] = query.map(parseCoordinate);
    if (absolute(x) > constants.wall[1] || outer.some(([a, b, r]) =>
      absolute(a * x + b * v) > r * scale)) {
      classification = { input: query, status: "unsafe" };
    } else if (inner.every(([a, b, r]) => absolute(a * x + b * v) <= r * scale)) {
      classification = { input: query, status: "safe" };
    } else {
      classification = { input: query, status: "unresolved" };
    }
  }
  return {
    model, grid, iterations, certified, tailWitnesses, longestTailPrefix,
    wallInterval: constants.wall.map(asNumber),
    deterministicClass: Object.fromEntries(Object.entries(deterministicClass)
      .map(([key, value]) => [key, value.map(asNumber)])),
    tail: Object.fromEntries(Object.entries(tail).map(([key, value]) => [key, asNumber(value)])),
    bulkTail: bulkTail && Object.fromEntries(Object.entries(bulkTail)
      .map(([key, value]) => [key, asNumber(value)])),
    uniformUpwardVelocityGap: asNumber(ceilDivide(gap, reportingUnit) * reportingUnit),
    worstGapPosition: asNumber(section),
    verifiedGapBelowOneThousandth: gap < scale / 1000n,
    requestedTolerance: epsilon === undefined ? undefined : asNumber(epsilon),
    withinRequestedTolerance: epsilon === undefined ? undefined : gap <= epsilon,
    centerInterval: [asNumber(floorDivide(aboutCenter[0], reportingUnit) * reportingUnit),
      asNumber(ceilDivide(aboutCenter[1], reportingUnit) * reportingUnit)],
    classification,
    slices: [-0.4, -0.3, -0.2, -0.1, 0, 0.1, 0.2, 0.3, 0.4]
      .filter(x => absolute(decimal(x)) <= axis).map(x => ({
      x,
      speedInterval: [velocityBound(inner, decimal(x), false), velocityBound(outer, decimal(x), true)]
        .map(asNumber),
    })),
  };
}

/** Run the user-facing tolerance refinement when this module is invoked directly. */
function main() {
  assert.ok(damping > 0n, "the one-hold example requires positive damping");
  const [gridArg, roundsArg, xArg, vArg] = args.filter(value => !value.startsWith("--"));
  assert.equal(xArg === undefined, vArg === undefined, "provide both position and velocity");
  const epsilonArgument = option("epsilon", "");
  const epsilon = epsilonArgument ? parseCoordinate(epsilonArgument) : undefined;
  assert.ok(epsilon === undefined || epsilon > 0n);
  const maxGrid = Number(option("max-grid", "512"));
  let grid = Number(gridArg ?? 96);
  if (epsilon !== undefined) assert.ok(Number.isSafeInteger(maxGrid) && maxGrid >= grid,
    "max-grid must be an integer at least as large as the initial grid");
  const rounds = Number(roundsArg ?? 4);
  const query = xArg === undefined ? undefined : [xArg, vArg];
  let result;
  const refinement = [];
  for (;;) {
    result = run(grid, rounds, query, epsilon);
    refinement.push({ grid, gap: result.uniformUpwardVelocityGap, tailWitnesses: result.tailWitnesses });
    if (epsilon === undefined || result.withinRequestedTolerance || 2 * grid > maxGrid) break;
    grid *= 2;
  }
  assert.ok(result.certified > 0 && result.centerInterval[0] <= result.centerInterval[1]);
  const stopReason = epsilon === undefined ? "fixed-grid"
    : result.withinRequestedTolerance ? "tolerance-met" : "refinement-limit";
  console.log(JSON.stringify({ ...result, stopReason, refinement }, null, 2));
}

export {
  digits,
  scale, one, zero, point, integer, add, sub, neg, mul, div, asNumber, parseCoordinate,
  exactHold, criticalConstants, greedyCorner, peakInterval, certifyTail,
  floorDivide, ceilDivide, envelope, outerStep, velocityBound,
};

if (process.argv[1] && pathToFileURL(process.argv[1]).href === import.meta.url) main();
