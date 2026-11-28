// Interval verification of local finite capture in saturated and two-hold critical examples.
import assert from "node:assert/strict";
import {
  scale, one, zero, point, integer, add, sub, neg, mul, div, asNumber, parseCoordinate,
  exactHold, greedyCorner, peakInterval, certifyTail,
} from "./kernel-certificates.mjs";

const end = exactHold(one);
const d = div(end.C, end.A);
const k = sub(one, d);
const ell = mul(integer(2), end.C);
const rho = mul(integer(2), end.A);
const exact = value => point(parseCoordinate(value));
const quantity = interval => interval.map(asNumber);
const midpoint = ([lower, upper]) => (lower + upper) / 2n;

/** Enclose the zero of a strictly increasing expression. */
function root(fn) {
  let low = scale / 2n;
  let high = scale;
  assert.ok(fn(low)[1] < 0n && fn(high)[0] > 0n);
  while (high - low > 2n) {
    const t = (low + high) / 2n;
    const bound = fn(t);
    if (bound[1] < 0n) low = t;
    else if (bound[0] > 0n) high = t;
    else break;
  }
  return [low, high];
}

/** Assemble the exact one- or two-hold critical orbit. */
function periodicConstants(actuatorText, blocks) {
  const cap = exact(actuatorText);
  const a = sub(cap, one);
  const prefixTime = integer(blocks - 1);
  const prefix = exactHold(prefixTime);
  const block = exactHold(integer(blocks));
  const normal = time => div(
    sub(mul(integer(2), exactHold(add(prefixTime, time)).A), block.A), add(one, block.E),
  );
  const finalMultiplier = time => sub(
    sub(mul(integer(2), exactHold(time).C), end.C), mul(normal(time), end.A),
  );
  let z;
  let turnInterval;
  if (blocks === 1) {
    z = div(sub(mul(a, end.A), mul(end.E, rho)), add(one, end.E));
    const s = add(rho, z);
    assert.ok(z[0] > 0n);
    turnInterval = root(t => {
      const hold = exactHold(point(t));
      return sub(mul(a, hold.A), mul(hold.E, s));
    });
    assert.ok(finalMultiplier(turnInterval)[0] > 0n);
  } else {
    const first = sub(mul(end.E, rho), mul(a, end.A));
    const second = sub(mul(end.E, first), mul(a, end.A));
    assert.ok(first[0] > 0n && second[1] < 0n && add(k, end.E)[1] < d[0]);
    turnInterval = root(t => finalMultiplier(point(t)));
    const tau = exactHold(turnInterval);
    const r = div(sub(tau.E, end.E), sub(one, tau.E));
    z = div(mul(r, first), sub(one, mul(r, end.E)));
    assert.ok(z[0] > 0n && z[1] < div(neg(second), add(one, block.E))[0]);
  }
  const atTurn = exactHold(turnInterval);
  const speed = add(rho, z);
  const lastSpeed = blocks === 1 ? speed : sub(mul(end.E, speed), mul(a, end.A));
  const G = div(atTurn.C, end.A);
  const H = sub(atTurn.A, mul(end.E, G));
  const T = add(mul(sub(H, k), lastSpeed), mul(sub(d, G), z));
  const beforeLastDistance = blocks === 1 ? zero : lastSpeed;
  const b = div(sub(mul(sub(d, k), speed), beforeLastDistance), integer(2));
  const c = sub(ell, b);
  const wall = add(c, T);
  const eta = normal(turnInterval);
  const support = add(b, mul(eta, speed));
  return {
    ...end, cap, a, prefix, turnInterval, atTurn, speed, lastSpeed, z,
    G, H, b, c, wall, eta, support, rho,
  };
}

/** Evaluate exact rectangular endpoint ranges for a held input. */
function endpoint(x, v, q) {
  return {
    x: add(x, add(mul(end.A, v), mul(end.C, q))),
    v: add(mul(end.E, v), mul(end.A, q)),
  };
}

/** Enclose a greedy step by its two comparable box corners. */
function greedyBox(constants, x, v) {
  const low = greedyCorner(constants, x[0], v[0]);
  const high = greedyCorner(constants, x[1], v[1]);
  assert.ok(low && high, "could not verify the greedy corner actions");
  return {
    x: [low.x[0], high.x[1]],
    v: [low.v[0], high.v[1]],
    u: [high.actionLower, low.actionUpper],
  };
}

/** Verify that the other disturbance branch enters the known wall-connected rectangle. */
function verifyReset(constants, reflected) {
  const x = sub(ell, reflected.x);
  const v = sub(rho, reflected.v);
  assert.ok(x[0] > 0n && x[1] < constants.wall[0]);
  assert.ok(v[0] > -constants.speed[0] && v[1] < 0n);
  return { x: quantity(x), v: quantity(v) };
}

/** Bound the Jacobian of the greedy map for the indicated turn-time interval. */
function jacobian(time) {
  const { A, C } = exactHold(time);
  const slope = div(A, C);
  return [
    [sub(div(end.C, C), one), sub(mul(end.C, slope), end.A)],
    [div(end.A, C), sub(mul(end.A, slope), end.E)],
  ];
}

/** Certify the saturated local contraction and one strict capture outside the original polygon. */
function saturatedCase() {
  const constants = periodicConstants("1.35", 1);
  const xRadius = parseCoordinate("0.0001");
  const vRadius = 11n * xRadius;
  const x = add(constants.b, [-xRadius, xRadius]);
  const v = add(constants.speed, [-vRadius, vRadius]);
  const box = greedyBox(constants, x, v);
  assert.ok(x[0] > -constants.wall[0] && x[1] < constants.wall[0]
    && box.x[0] > -constants.wall[0] && box.x[1] < constants.wall[0]
    && box.u[1] < constants.cap[0]);
  const net = add(box.u, one);
  const timePadding = parseCoordinate("0.008");
  const timeLow = point(constants.turnInterval[0] - timePadding);
  const timeHigh = point(constants.turnInterval[1] + timePadding);
  const before = exactHold(timeLow);
  const after = exactHold(timeHigh);
  assert.ok(add(mul(before.E, v), mul(before.A, net))[0] > 0n
    && add(mul(after.E, v), mul(after.A, net))[1] < 0n);
  const weightedRows = matrix => [
    add(matrix[0][0], mul(integer(11), matrix[0][1])),
    add(div(matrix[1][0], integer(11)), matrix[1][1]),
  ];
  const localRows = weightedRows(jacobian(timeLow));
  assert.ok(localRows.every(row => row[1] < exact("0.85")[0]));
  const perronRows = weightedRows(jacobian(constants.turnInterval));
  assert.ok(perronRows.every(row => row[0] > exact("0.73")[0]));
  const reset = verifyReset(constants, box);

  // The selected state has larger x than the cycle point, and is outside the invariant polygon.
  const initialX = midpoint(constants.b) + parseCoordinate("0.00005");
  const initialV = midpoint(constants.speed) - parseCoordinate("0.000155");
  const slope = div(sub(constants.c, constants.b), add(constants.speed, constants.z));
  assert.ok(sub(add(point(initialX), mul(slope, point(initialV))),
    sub(constants.c, mul(slope, constants.z)))[0] > 0n);
  const next = greedyCorner(constants, initialX, initialV);
  assert.ok(next && next.actionLower >= -constants.cap[0]
    && next.x[1] < constants.b[0] && next.v[1] < constants.speed[0]);
  const blockedPeak = peakInterval(constants,
    midpoint(constants.b) + parseCoordinate("0.00005"),
    midpoint(constants.speed) + parseCoordinate("0.0001"), -constants.a[0]);
  assert.ok(blockedPeak && blockedPeak[0] > constants.wall[1]);
  return {
    actuator: 1.35, turnTime: quantity(constants.turnInterval), contraction: "< 0.85",
    perronLowerBound: 0.73, reset,
    witness: { x: asNumber(initialX), v: asNumber(initialV), capturedAfterHolds: 1,
      reflectedX: quantity(next.x), reflectedV: quantity(next.v) },
    blockedNeighborVerified: true,
  };
}

/** Certify the two-hold local neighborhood, including the early disturbance branch. */
function twoHoldCase() {
  const constants = periodicConstants("1.1", 2);
  const { wall, speed, support, eta, a, b, c, z, lastSpeed, prefix, G, H } = constants;
  const lambda = div(sub(add(prefix.A, mul(prefix.E, H)), eta), G);
  const radius = parseCoordinate("0.0001");
  const velocityRadius = parseCoordinate("0.01");
  assert.ok(lambda[0] > 0n && lambda[1] < scale);
  assert.ok(add(mul(lambda, point(velocityRadius)), div(point(radius), G))[1] < velocityRadius);
  const v = add(speed, [-velocityRadius, velocityRadius]);
  const x = sub(sub(support, [0n, radius]), mul(eta, v));
  assert.ok(x[0] > -wall[0] && x[1] < wall[0] && v[0] > 0n);
  const plus = {
    x: add(sub(support, [0n, radius]), sub(mul(sub(end.A, eta), v), mul(a, end.C))),
    v: sub(mul(end.E, v), mul(a, end.A)),
  };
  const minus = endpoint(x, v, neg(add(a, integer(2))));
  assert.ok(plus.x[1] < wall[0] && plus.v[0] > 0n);
  // Strict containment of the early -D branch in the known invariant polygon.
  const g0 = div(sub(mul(k, lastSpeed), mul(d, z)), add(lastSpeed, z));
  const g1 = div(add(mul(k, speed), mul(d, lastSpeed)), sub(speed, lastSpeed));
  const maximumAbsolute = ([lo, hi]) => (-lo > hi ? -lo : hi);
  const minusFace = slope => add(
    sub(support, [0n, radius]),
    add(mul(sub(add(end.A, mul(slope, end.E)), eta), v),
      mul(add(end.C, mul(slope, end.A)), neg(add(a, integer(2))))),
  );
  assert.ok(maximumAbsolute(minus.x) < c[0] && maximumAbsolute(minus.v) < speed[0]);
  assert.ok(maximumAbsolute(minusFace(g0)) < sub(c, mul(g0, z))[0]);
  assert.ok(maximumAbsolute(minusFace(g1)) < add(b, mul(g1, speed))[0]);

  const lastBox = greedyBox(constants, plus.x, plus.v);
  assert.ok(lastBox.u[0] > -constants.cap[0] && lastBox.u[1] < constants.cap[0]
    && lastBox.x[0] > -wall[0] && lastBox.x[1] < wall[0]);
  const reset = verifyReset(constants, lastBox);

  const classBounds = {
    lambda, trapSpeedFloor: add(speed, point(-velocityRadius + 100n)),
    trapSpeedCap: add(speed, point(velocityRadius - 100n)),
    trapSupportFloor: add(support, point(-radius + 100n)),
    tailVelocityRadius: 0.005,
  };
  const tail = certifyTail(constants, classBounds);
  // Use a speed higher than the old polygon and a point deliberately outside the tail.
  const initialV = midpoint(speed) + parseCoordinate("0.002");
  const initialX = midpoint(support) - parseCoordinate("0.000002") - midpoint(mul(eta, point(initialV)));
  const y0 = sub(point(initialV), speed);
  const delta0 = sub(support, add(point(initialX), mul(eta, point(initialV))));
  assert.ok(initialV > speed[1] && y0[0] > 0n && delta0[0] > 0n && delta0[1] < radius
    && delta0[1] < mul(point(tail.B), mul(y0, y0))[0]);
  const intermediate = endpoint(point(initialX), point(initialV), neg(a));
  const captured = greedyBox(constants, intermediate.x, intermediate.v);
  const delta = sub(support, add(captured.x, mul(eta, captured.v)));
  const y = sub(captured.v, speed);
  const maxY = point(maximumAbsolute(y));
  assert.ok(delta[1] <= tail.radius && delta[0] > mul(point(tail.B), mul(maxY, maxY))[1]);
  const Kturn = sub(constants.atTurn.A,
    div(mul(constants.atTurn.C, constants.atTurn.E), constants.atTurn.A));
  assert.ok(add(G, mul(prefix.E, sub(Kturn, H)))[0] > 0n);
  return {
    actuator: 1.1, turnTime: quantity(constants.turnInterval), lambda: quantity(lambda),
    earlyResetStrictlyInsidePolygon: true, finalReset: reset,
    tail: Object.fromEntries(Object.entries(tail).map(([key, value]) => [key, asNumber(value)])),
    witness: { x: asNumber(initialX), v: asNumber(initialV), capturedAfterHolds: 2,
      tailDeficit: quantity(delta), tailVelocityOffset: quantity(y) },
  };
}

console.log(JSON.stringify({ saturated: saturatedCase(), twoHold: twoHoldCase() }, null, 2));
