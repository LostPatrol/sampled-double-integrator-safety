// Evaluate finite affine-word outer approximations and cross-check the all-parameter kernel formula.
import assert from "node:assert/strict";
import { pathToFileURL } from "node:url";
import { hold, positionPeak, solveMultiHold, solveOneHold } from "./damped-threshold.mjs";
import { checkpointPre, velocity } from "./critical-kernel.mjs";

// The computations are floating-point cross-checks, separate from the exact analytic theorem.
const tolerance = 2e-10;

/** Evaluate a truncated set from a finite time grid and an affine-word length. */
function affineWordKernel(model, width, phaseFractions, depth, feasibleSeed, knownRows = []) {
  const W = width / 2;
  const { period: h, damping: gamma, disturbance: D, actuator: U } = model;
  const { decay: E, velocityGain: A, positionGain: C } = hold(gamma, h);
  const d = C / A;
  const k = h - d;
  const rho = 2 * D * A;
  const speedLimit = (2 * W + C * (U + D)) / A;
  const supportLimit = W + k * speedLimit;
  const phases = phaseFractions.map(fraction => hold(gamma, fraction * h));
  assert.ok(phaseFractions.includes(1));
  const positionRows = phases.map(({ velocityGain, positionGain }) =>
    [1 / positionGain, velocityGain / positionGain, W / positionGain - D]);
  const seedRows = [[1, 0, W, 0], [0, 1, speedLimit, 0], [1, k, 0, 1],
    ...knownRows.map(([nx, nv, offset]) => [nx, nv, offset, 0])];
  const maps = [[1, A, 0, E, C * (D - U), A * (D - U)]];

  // Each map is encoded by its matrix entries, followed by its two translations.
  for (const [alpha, beta, offset] of positionRows) {
    seedRows.push([alpha, beta, U + offset, 0]);
    if (alpha > 1 / C) seedRows.push([alpha - 1 / C, beta - A / C, offset + W / C - D, 0]);
    maps.push([C * alpha - 1, C * beta - A, A * alpha, A * beta - E,
      C * (D - offset), A * (D - offset)]);
  }

  // Normalize each nonzero row by its velocity coefficient on x = y + d*v.
  const normalizedRows = [];
  let zeroRowLowerLimit = 0;
  /** Store a return-line row or the scalar restriction represented by a zero normal. */
  function addRow([nx, nv, offset, parameterGain]) {
    const scale = d * nx + nv;
    if (scale > 0) {
      normalizedRows.push([nx / scale, nv / scale, offset / scale, parameterGain / scale]);
    } else if (parameterGain > 0) {
      zeroRowLowerLimit = Math.max(zeroRowLowerLimit, -offset / parameterGain);
    } else {
      assert.ok(offset >= -tolerance, "a constant inequality excludes all states");
    }
  }

  let frontier = seedRows;
  for (let length = 0; length <= depth; length++) {
    const next = [];
    for (const [nx, nv, offset, parameterGain] of frontier) {
      addRow([nx, nv, offset, parameterGain]);
      if (length === depth || (nx === 0 && nv === 0)) continue;
      for (const [xx, xv, vx, vv, qx, qv] of maps) {
        next.push([Math.max(0, nx * xx + nv * vx), Math.max(0, nx * xv + nv * vv),
          offset - nx * qx - nv * qv, parameterGain]);
      }
    }
    frontier = next;
  }

  /** Check the single remaining scalar constraint using the two chord ends. */
  function feasible(r) {
    if (r < zeroRowLowerLimit - tolerance) return false;
    let qPositive = Infinity;
    let qNegative = Infinity;
    for (const [nx, , offset, parameterGain] of normalizedRows) {
      qPositive = Math.min(qPositive, offset + (parameterGain - nx) * r);
      qNegative = Math.min(qNegative, offset + (parameterGain + nx) * r);
    }
    return qPositive + qNegative >= rho - tolerance;
  }

  // The known invariant seed provides an anchor in the scalar feasible interval.
  let lo = feasibleSeed;
  let hi = supportLimit;
  assert.ok(feasible(lo), "the analytic invariant seed must satisfy the chord condition");
  for (let iteration = 0; iteration < 48; iteration++) {
    const candidate = (lo + hi) / 2;
    if (feasible(candidate)) lo = candidate;
    else hi = candidate;
  }

  const returnRows = normalizedRows.map(([nx, nv, offset, gain]) =>
    [nx, nv, offset + gain * hi]);
  /** Evaluate a vertical velocity boundary from the one-sided inequalities. */
  function upperVelocity(x) {
    let result = Infinity;
    for (const [nx, nv, offset] of returnRows) {
      if (nv > 0) result = Math.min(result, (offset - nx * x) / nv);
    }
    return result;
  }
  return { upperVelocity, rowCount: returnRows.length, scalarCap: hi, phases, speedLimit };
}

/** Compute the critical width and a feasible scalar anchor for a verification model. */
function criticalData(model) {
  const { period: h, damping: gamma, disturbance: D, actuator: U } = model;
  const { decay: E, velocityGain: A, positionGain: C } = hold(gamma, h);
  const d = C / A;
  const k = h - d;
  const rho = 2 * D * A;
  const ell = 2 * D * C;
  const a = U - D;

  /** Stopping distance with the last sample velocity set to zero. */
  function F(initialSpeed) {
    let total = k * initialSpeed;
    for (let v = E * initialSpeed - a * A; v > 0; v = E * v - a * A) total += h * v;
    return total;
  }

  let solution;
  if (gamma > 0) {
    solution = E * rho <= a * A + 1e-14 ? solveOneHold(model) : solveMultiHold(model);
  }
  if (solution?.overshoot > 1e-14) {
    let speed = rho + solution.overshoot;
    for (let j = 1; j < (solution.holds ?? 1); j++) speed = E * speed - a * A;
    const net = -(E * speed + solution.overshoot) / A;
    const tail = positionPeak(gamma, h, speed, net) - k * speed + d * solution.overshoot;
    const seed = solution.width / 2 - tail + d * solution.overshoot;
    const phase = Math.log1p(-gamma * speed / net) / (gamma * h);
    const blockTime = (solution.holds ?? 1) * h;
    const preTurn = hold(gamma, blockTime - h + phase * h);
    const block = hold(gamma, blockTime);
    const eta = (2 * preTurn.velocityGain - block.velocityGain) / (1 + block.decay);
    const support = ell - (solution.width / 2 - tail) + eta * (rho + solution.overshoot);
    return { width: solution.width, seed, turnFraction: phase, supportRow: [1, eta, support] };
  }

  const width = ell + F(rho);
  /** Compute the exact K_F boundary when the no-reversal maximality theorem applies. */
  function stoppingBoundary(x) {
    let lo = 0;
    let hi = width / k;
    for (let iteration = 0; iteration < 50; iteration++) {
      const middle = (lo + hi) / 2;
      if (F(middle) <= width / 2 - x) lo = middle;
      else hi = middle;
    }
    return lo;
  }
  return { width, seed: width / 2, stoppingBoundary };
}

/** Compare the affine-word construction with an independent predecessor computation. */
function verifyCase(label, damping, actuator) {
  const model = { damping, period: 1, disturbance: 1, actuator };
  const { width, seed, turnFraction, stoppingBoundary } = criticalData(model);
  const timeGrid = [0.25, 0.5, 0.75, 1];
  if (turnFraction !== undefined) timeGrid.push(turnFraction);
  timeGrid.sort((a, b) => a - b);
  const depth = 5;
  const outer = affineWordKernel(model, width, timeGrid, depth, seed);
  const W = width / 2;
  let direct = [[1, 0, W], [0, 1, outer.speedLimit]];
  for (let i = 0; i < depth + 1; i++) {
    direct = checkpointPre(model, W, outer.speedLimit, direct, outer.phases);
  }
  let contraction = 0;
  let analyticGap = stoppingBoundary ? 0 : null;
  for (let i = 0; i <= 24; i++) {
    const x = W * (i / 12 - 1);
    const boundary = outer.upperVelocity(x);
    assert.ok(boundary >= -tolerance && boundary <= velocity(direct, x) + 2e-7,
      label + " truncated words must imply the corresponding finite-horizon checks");
    contraction = Math.max(contraction, velocity(direct, x) - boundary);
    if (stoppingBoundary) {
      const exact = stoppingBoundary(x);
      assert.ok(boundary >= exact - tolerance, label + " the exact boundary must be inside");
      analyticGap = Math.max(analyticGap, boundary - exact);
    }
  }
  return {
    label, damping, actuator, width, scalarCap: outer.scalarCap, rowCount: outer.rowCount,
    wallUpper: outer.upperVelocity(-W), centerUpper: outer.upperVelocity(0),
    checkpointImprovement: contraction, analyticOuterGap: analyticGap,
  };
}

/** Verify the sharp wall obstruction using the explicit phase roots along a single word. */
function verifyWallWord() {
  const model = { damping: 2, period: 1, disturbance: 1, actuator: 2.5 };
  const { width, seed, supportRow } = criticalData(model);
  const W = width / 2;
  const { decay: E, velocityGain: A, positionGain: C } = hold(2, 1);
  // The speed is slightly above the independent directed-rounding certificate.
  const speed = 2.616767605;
  const phases = [1];
  let x = -W;
  let v = speed;
  for (let step = 0; step < 3; step++) {
    let lo = 0;
    let hi = 1;
    for (let iteration = 0; iteration < 52; iteration++) {
      const t = (lo + hi) / 2;
      const { velocityGain: At, positionGain: Ct, decay: Et } = hold(2, t);
      if (v * (At - Ct * Et / At) < W - x) lo = t;
      else hi = t;
    }
    const t = (lo + hi) / 2;
    phases.push(t);
    const { decay: Et, velocityGain: At } = hold(2, t);
    const net = -2 - Et * v / At;
    [x, v] = [-x - A * v - C * net, -E * v - A * net];
  }
  const outer = affineWordKernel(model, width, phases, 3, seed, [supportRow]);
  const wallUpper = outer.upperVelocity(-W);
  assert.ok(wallUpper >= 2.6167676032625 - tolerance && wallUpper < speed);
  return { testedSpeed: speed, wallUpper, rowCount: outer.rowCount };
}

/** Exercise every structural branch, including unsaturated and saturated transition cases. */
function main() {
  const transition = solveOneHold({ damping: 2, period: 1, disturbance: 1, actuator: 2.5 })
    .actualActuator;
  // These actuator caps put beta_1(rho) and beta_2(rho) at zero in the analytic model.
  const decay = Math.exp(-2);
  const twoHoldZero = 1 + 2 * decay * decay / (1 + decay);
  const cases = [
    ["undamped strong", 0, 4],
    ["undamped weak", 0, 2.2],
    ["damped no reversal", 0.2, 1.2],
    ["zero reversal one-hold endpoint", 2, 1 + 2 * decay],
    ["zero reversal two-hold endpoint", 2, twoHoldZero],
    ["saturated one hold", 2, 1.35],
    ["zero multiplier saturation", 2, transition],
    ["unsaturated one hold", 2, 2.5],
    ["two holds", 2, 1.1],
    ["three holds", 3, 1.002],
  ];
  console.log(JSON.stringify({
    cases: cases.map(args => verifyCase(...args)),
    wallWord: verifyWallWord(),
  }, null, 2));
}

export { affineWordKernel, criticalData };

if (process.argv[1] && pathToFileURL(process.argv[1]).href === import.meta.url) main();
