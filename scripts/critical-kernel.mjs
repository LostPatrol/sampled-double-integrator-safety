// Explore inner and outer brackets for the sampled critical safety kernel.
import assert from "node:assert/strict";
import { pathToFileURL } from "node:url";
import { hold, positionPeak, solveOneHold, verifyPolygon, wallSpeedExample } from "./damped-threshold.mjs";

const roundingTolerance = 1e-11;

/** Compute the convex hull before retaining only constraints with same-sign normals. */
function sameSignHull(points) {
  const sorted = points.slice().sort(([a, b], [c, d]) => a - c || b - d);
  const cross = ([a, b], [c, d], [e, f]) => (c - a) * (f - b) - (d - b) * (e - a);
  const trace = (ordered) => {
    const chain = [];
    for (const point of ordered) {
      while (chain.length >= 2 && cross(chain.at(-2), chain.at(-1), point) <= 0) chain.pop();
      chain.push(point);
    }
    return chain.slice(0, -1);
  };
  const vertices = [...trace(sorted), ...trace(sorted.reverse())];
  const result = [
    [1, 0, Math.max(...points.map(([x]) => Math.abs(x)))],
    [0, 1, Math.max(...points.map(([, v]) => Math.abs(v)))],
  ];
  for (let i = 0; i < vertices.length; i++) {
    const [x, v] = vertices[i];
    const [x2, v2] = vertices[(i + 1) % vertices.length];
    const nx = v2 - v;
    const nv = x - x2;
    if (nx > 0 && nv > 0) {
      const a = nv / nx;
      result.push([1, a, Math.max(...points.map(([px, pv]) => Math.abs(px + a * pv)))]);
    }
  }
  return result;
}

/** Reduce same-sign halfspaces to the active lines of the monotone upper position graph. */
function compress(normals) {
  let speed = Infinity;
  const lines = [];
  for (const [x, v, value] of normals) {
    if (x <= 1e-15) {
      if (v > 1e-15) speed = Math.min(speed, value / v);
      continue;
    }
    lines.push({ slope: v / x, offset: value / x, start: -Infinity });
  }
  lines.sort((a, b) => a.slope - b.slope || a.offset - b.offset);
  const envelope = [];
  for (const next of lines) {
    if (envelope.at(-1)?.slope === next.slope) continue;
    while (envelope.length) {
      const previous = envelope.at(-1);
      next.start = (next.offset - previous.offset) / (next.slope - previous.slope);
      if (next.start > previous.start) break;
      envelope.pop();
    }
    if (envelope.length === 0) next.start = -Infinity;
    envelope.push(next);
  }
  const right = v => Math.min(...envelope.map(({ offset, slope }) => offset - slope * v));
  if (right(speed) + right(-speed) < 0) {
    let lower = 0;
    let upper = speed;
    for (let i = 0; i < 53; i++) {
      const middle = (lower + upper) / 2;
      if (right(middle) + right(-middle) >= 0) lower = middle;
      else upper = middle;
    }
    speed = upper + roundingTolerance;
  }
  const active = envelope.filter(({ start }, i) =>
    start <= speed && (envelope[i + 1]?.start ?? Infinity) >= -speed);
  return [[0, 1, speed], ...active.map(({ slope, offset }) => [1, slope, offset])];
}

/** Evaluate the maximum upward velocity at a fixed position in a symmetric graph. */
function velocity(rows, x) {
  return Math.min(...rows.filter(([, n]) => n > 0)
    .map(([p, n, bound]) => (bound - p * x) / n));
}

/** Form one relaxed predecessor using both saturated disturbance branches and wall checkpoints. */
function checkpointPre(model, wall, sizeLimit, target, checkpoints) {
  const { damping, period, disturbance, actuator } = model;
  const end = hold(damping, period);
  const rows = [[0, 0, actuator]];
  for (const { velocityGain, positionGain } of checkpoints) {
    rows.push([1 / positionGain, velocityGain / positionGain, wall / positionGain - disturbance]);
  }
  for (const [x, v, bound] of target) {
    const input = x * end.positionGain + v * end.velocityGain;
    rows.push([x / input, (x * end.velocityGain + v * end.decay) / input, bound / input - disturbance]);
  }
  rows.sort((a, b) => a[0] - b[0] || a[1] - b[1]);

  const cuts = [[1, 0, wall], [0, 1, sizeLimit]];
  for (let i = 0; i < rows.length; i++) {
    const [a, b, r] = rows[i];
    for (let j = 0; j < i; j++) {
      const [c, d, s] = rows[j];
      const nx = a - c;
      const nv = Math.max(0, b - d);
      const norm = Math.hypot(nx, nv);
      if (norm < 1e-14) continue;
      cuts.push([nx / norm, nv / norm, (r + s) / norm + roundingTolerance]);
    }
  }
  return compress(cuts);
}

/** Test one state against the exact extremum formula and all terminal halfspaces. */
function witness(model, wall, target, x, v) {
  const { damping, period, disturbance, actuator } = model;
  const end = hold(damping, period);
  let lower = -actuator;
  let upper = actuator;
  for (const [a, b, bound] of target) {
    const input = a * end.positionGain + b * end.velocityGain;
    const bias = a * x + (a * end.velocityGain + b * end.decay) * v;
    lower = Math.max(lower, disturbance + (-bound - bias) / input);
    upper = Math.min(upper, -disturbance + (bound - bias) / input);
  }
  if (lower > upper + roundingTolerance) return undefined;
  const safeLower = u => -x + positionPeak(damping, period, -v, -u + disturbance) <= wall + roundingTolerance;
  const safeUpper = u => x + positionPeak(damping, period, v, u + disturbance) <= wall + roundingTolerance;
  if (!safeLower(upper) || !safeUpper(lower)) return undefined;
  if (!safeLower(lower)) {
    let a = lower;
    let b = upper;
    for (let step = 0; step < 42; step++) {
      const u = (a + b) / 2;
      if (safeLower(u)) b = u;
      else a = u;
    }
    lower = b;
  }
  if (!safeUpper(lower)) return undefined;
  if (!safeUpper(upper)) {
    let a = lower;
    let b = upper;
    for (let step = 0; step < 42; step++) {
      const u = (a + b) / 2;
      if (safeUpper(u)) a = u;
      else b = u;
    }
    upper = a;
  }
  return (lower + upper) / 2;
}

/** Combine the invariant polygon, known wall endpoints and the exact braking arc. */
function seedPoints(model, solution, wall) {
  const { period, damping, disturbance, actuator } = model;
  const margin = actuator - disturbance;
  const end = hold(damping, period);
  const { nearCorner, speed, positionLimit, overshoot } = solution;
  const wallSpeed = wallSpeedExample(model).speed;
  const points = [[nearCorner, speed], [positionLimit, -overshoot], [positionLimit, -speed],
    [wall, -wallSpeed], [wall, 0]];
  for (let i = 0; i <= 24; i++) {
    const v = (margin * end.velocityGain - overshoot * i / 24) / end.decay;
    const distance = v / damping - margin * Math.log1p(damping * v / margin) / damping ** 2;
    const x = distance - wall;
    if (x <= wall) points.push([x, -v]);
  }
  return [...points, ...points.map(([x, v]) => [-x, -v])];
}

/** Expand a known safe polygon by selecting and verifying robust predecessor vertices. */
function bracket(model, steps, grid) {
  const solution = solveOneHold(model);
  const critical = verifyPolygon(model, solution);
  const { wall, eta, criticalSupport } = critical;
  const wallSpeed = wallSpeedExample(model).speed;
  const end = hold(model.damping, model.period);
  const speedCap = (2 * wall + end.positionGain * (model.actuator + model.disturbance)) / end.velocityGain;
  const checkpoints = Array.from({ length: grid }, (_, index) =>
    hold(model.damping, (index + 1) * model.period / grid));
  const xValues = Array.from({ length: grid + 1 }, (_, index) => wall * (2 * index / grid - 1));
  let points = seedPoints(model, solution, wall);
  let inner = compress(sameSignHull(points));
  let outer = [[1, 0, wall], [0, 1, speedCap], [1, eta, criticalSupport]];
  const progress = [];
  for (let step = 0; step < steps; step++) {
    outer = compress([...outer, ...checkpointPre(model, wall, speedCap, outer, checkpoints)]);
    const proposal = checkpointPre(model, wall, speedCap, inner, checkpoints);
    for (const x of xValues) {
      if (Math.abs(x) >= wall) continue;
      let lower = velocity(inner, x);
      let upper = velocity(proposal, x);
      if (upper <= lower) continue;
      const atUpper = witness(model, wall, inner, x, upper);
      if (atUpper !== undefined) {
        lower = upper;
      } else {
        for (let iteration = 0; iteration < 30; iteration++) {
          const middle = (lower + upper) / 2;
          if (witness(model, wall, inner, x, middle) !== undefined) lower = middle;
          else upper = middle;
        }
      }
      if (lower > velocity(inner, x) + 1e-10) points.push([x, lower], [-x, -lower]);
    }
    inner = compress(sameSignHull(points));
    const gaps = xValues.filter(x => Math.abs(x) < wall)
      .map(x => velocity(outer, x) - velocity(inner, x));
    progress.push({ step: step + 1, gridGap: Math.max(...gaps), inner: inner.length, outer: outer.length });
  }
  return {
    model, wall, progress, exploratoryFloatingPoint: true,
    slices: [-1, -.9, -.75, -.5, -.25, 0, .25, .5, .75, .9, 1].map(f => {
      const x = wall * f;
      if (f === -1) return { x, lower: wallSpeed, upper: wallSpeed };
      if (f === 1) return { x, lower: 0, upper: 0 };
      return { x, lower: velocity(inner, x), upper: velocity(outer, x) };
    }),
  };
}

export { checkpointPre, velocity, witness };

if (process.argv[1] && pathToFileURL(process.argv[1]).href === import.meta.url) {
  const model = { damping: 2, period: 1, disturbance: 1, actuator: 1.85 };
  const steps = Number(process.argv[2] ?? 12);
  const grid = Number(process.argv[3] ?? 64);
  const result = bracket(model, steps, grid);
  assert.ok(result.slices.every(({ lower, upper }) => lower <= upper + 1e-8));
  console.log(JSON.stringify(result, null, 2));
}
