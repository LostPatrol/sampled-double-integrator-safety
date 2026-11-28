// Certify the exact wall-speed theorem and a tight numerical bracket for gamma*h = 2.
import assert from "node:assert/strict";
import {
  scale, one, point, integer, add, sub, neg, mul, div, asNumber, parseCoordinate,
  exactHold, criticalConstants, peakInterval, certifyTail,
} from "./kernel-certificates.mjs";

assert.equal(process.argv.length, 2, "this certificate uses the default normalized damping");

// These exact decimals bound the search speed and the family of actuator caps.
const speedCeiling = parseCoordinate("2.61678");
const minimumActuator = parseCoordinate("1.955");
const testedActuator = parseCoordinate("2");
const lowerSpeed = parseCoordinate("2.6167676032625");
const upperSpeed = parseCoordinate("2.6167676032628");

/** Use exact decimal endpoints for reported intervals. */
function display(value) {
  const digits = (value < 0n ? -value : value).toString().padStart(21, "0");
  return (value < 0n ? "-" : "") + digits.slice(0, -20) + "." + digits.slice(-20);
}

const constants = criticalConstants();
const { A, C, E, k, wall, speed, b, eta, support, rho, G } = constants;
const ell = mul(integer(2), C);
const width = mul(integer(2), wall);
const lambda = sub(div(one, mul(integer(2), G)), one);

/** Certify the interior stopping time and one reflected successor at a rational corner. */
function reflectedCorner(x, v) {
  const clearance = sub(wall, point(x));
  assert.ok(v > 0n && clearance[0] > 0n && mul(k, point(v))[0] > clearance[1]);

  // K_t = A_t - C_t E_t/A_t increases strictly from zero to k.
  let low = 0n;
  let high = scale;
  while (high - low > 2n) {
    const middle = (high + low) / 2n;
    const phase = exactHold(point(middle));
    const motion = sub(phase.A, div(mul(phase.C, phase.E), phase.A));
    const residue = sub(mul(point(v), motion), clearance);
    if (residue[1] < 0n) low = middle;
    else if (residue[0] > 0n) high = middle;
    else break;
  }
  assert.ok(low > 0n && high < scale);
  const phase = exactHold([low, high]);
  const net = neg(div(mul(point(v), phase.E), phase.A));
  const adverseNet = sub(net, integer(2));
  return {
    x: neg(add(point(x), add(mul(A, point(v)), mul(C, adverseNet)))),
    v: neg(add(mul(E, point(v)), mul(A, adverseNet))),
    input: sub(net, one),
  };
}

/** Propagate a box using monotonicity of the reflected map and the reversed action order. */
function reflectedBox({ x, v }) {
  const low = reflectedCorner(x[0], v[0]);
  const high = reflectedCorner(x[1], v[1]);
  return {
    x: [low.x[0], high.x[1]],
    v: [low.v[0], high.v[1]],
    input: [high.input[0], low.input[1]],
  };
}

/** Enclose the remaining distance to the critical support line. */
function deficit({ x, v }) {
  return sub(support, add(x, mul(eta, v)));
}

/** Follow the reflected greedy trajectory from the left wall. */
function wallOrbit(initialSpeed, holds) {
  const orbit = [];
  let current = { x: neg(wall), v: point(initialSpeed) };
  for (let index = 0; index < holds; index++) {
    current = reflectedBox(current);
    orbit.push({ ...current, deficit: deficit(current) });
  }
  return orbit;
}

// Check the exact safe start, the one-step upper obstruction and the common trap.
const d = div(C, A);
const seedSpeed = div(sub(add(wall, mul(d, speed)), b), k);
const seedActuator = sub(div(add(speed, mul(E, seedSpeed)), A), one);
assert.ok(seedSpeed[0] > speed[1] && seedSpeed[1] < lowerSpeed
  && mul(k, seedSpeed)[0] > width[1] && seedActuator[1] < minimumActuator);
const ceiling = wallOrbit(speedCeiling, 1)[0];
assert.ok(deficit({ x: neg(wall), v: point(speedCeiling) })[0] > 0n
  && ceiling.deficit[1] < 0n && ceiling.input[0] > -testedActuator);
assert.ok(lambda[0] > 0n && lambda[1] < scale);
const trapSpeedCap = add(speed, mul(lambda, sub(point(speedCeiling), speed)));
const trapPositionCap = sub(support, mul(eta, rho));
assert.ok(sub(wall, mul(eta, trapSpeedCap))[0] > -wall[0]
  && trapPositionCap[1] < wall[0] && trapPositionCap[1] < ell[0]
  && trapSpeedCap[1] < add(rho, speed)[0]);
const trapPeak = peakInterval(constants, trapPositionCap[1], trapSpeedCap[1], scale - minimumActuator);
assert.ok(trapPeak && trapPeak[1] < wall[0]);

// The lower endpoint enters the proven invariant tail, while the upper endpoint fails on hold three.
const tail = certifyTail(constants, { lambda, trapSpeedCap }, scale);
assert.ok(tail);
const safeOrbit = wallOrbit(lowerSpeed, 4);
assert.ok(safeOrbit.every(state => state.input[0] > -testedActuator && state.deficit[0] > 0n),
  JSON.stringify(safeOrbit.map(state => state.deficit.map(display))));
const last = safeOrbit.at(-1);
const y = sub(last.v, speed);
assert.ok(last.deficit[1] < tail.radius && last.deficit[0] > mul(point(tail.B), mul(y, y))[1]);
const rejected = wallOrbit(upperSpeed, 3).at(-1);
assert.ok(rejected.deficit[1] < 0n);

// The exact plateau onset is the necessary first braking magnitude at the maximal wall speed.
const cutoffLow = neg(safeOrbit[0].input)[0];
const cutoffHigh = neg(wallOrbit(upperSpeed, 1)[0].input)[1];
assert.ok(cutoffLow > minimumActuator && cutoffHigh < testedActuator);
console.log(JSON.stringify({
  normalizedDamping: 2,
  minimumActuator: display(minimumActuator),
  wallSpeed: [display(lowerSpeed), display(upperSpeed)],
  wallSpeedGap: display(upperSpeed - lowerSpeed),
  plateauActuator: [display(cutoffLow), display(cutoffHigh)],
  safeCaptureHolds: safeOrbit.length,
  finalSafeDeficit: last.deficit.map(display),
  finalRejectedDeficit: rejected.deficit.map(display),
  safeTailVelocityOffset: y.map(display),
  trapWallMargin: asNumber(wall[0] - trapPeak[1]),
}, null, 2));
