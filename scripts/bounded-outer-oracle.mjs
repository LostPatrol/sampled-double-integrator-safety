// Certified finite-phase point rejection and return-cap search at fixed working precision.
import assert from "node:assert/strict";
import { referenceOrbit, junctionActuator } from "./global-capture-certificates.mjs";
import {
  scale, one, point, integer, add, sub, mul, div, neg, exactHold, asNumber,
  parseCoordinate, ceilDivide,
} from "./kernel-certificates.mjs";

const args = process.argv.slice(2);
const option = (key, fallback) => args.find(arg => arg.startsWith("--" + key + "="))?.split("=")[1] ?? fallback;
const exact = text => point(parseCoordinate(text));
const min = (a, b) => a < b ? a : b;
const max = (a, b) => a > b ? a : b;
const abs = x => x < 0n ? -x : x;
const midpoint = ([lo, hi]) => (lo + hi) / 2n;

/** Construct indexed phase evaluations and a rounded-out scalar minimum. */
function phaseOracle(wall, count, stats) {
  const dictionary = new Map();
  const phase = j => {
    if (!dictionary.has(j)) {
      const hold = exactHold(div(integer(j), integer(count)));
      dictionary.set(j, { ...hold, k: sub(hold.A, div(mul(hold.C, hold.E), hold.A)) });
    }
    return dictionary.get(j);
  };
  // This bounds the coefficient multiplying the turning sign in u'(t).
  const firstC = phase(1).C;
  const derivativeScale = div(phase(count).A, mul(firstC, firstC));
  return (x, v) => {
    const value = j => {
      stats.phaseEvaluations++;
      const { A, C } = phase(j);
      return sub(div(sub(sub(wall, point(x)), mul(A, point(v))), C), one);
    };
    let lo = 1;
    let hi = count;
    if (v > 0n) {
      while (hi - lo > 1) {
        const j = lo + Math.floor((hi - lo) / 2);
        const sign = sub(add(point(x), mul(phase(j).k, point(v))), wall);
        stats.phaseSigns++;
        if (sign[1] < 0n) lo = j;
        else if (sign[0] > 0n) hi = j;
        else {
          const sample = value(j);
          const loss = mul(derivativeScale, point(max(abs(sign[0]), abs(sign[1]))))[1];
          return [sample[0] - loss, sample[1]];
        }
      }
    }
    const a = value(lo);
    const b = value(hi);
    return [min(a[0], b[0]), min(a[1], b[1])];
  };
}

/** Follow one nominal path and reject only if a necessary interval test is violated. */
function outerPredicate(model, depth, phases, stats) {
  const { A, C, E, wall, net, actuator, eta, support, speedLimit } = model;
  const k = sub(one, div(C, A));
  const turn = phaseOracle(wall, phases, stats);
  const propagate = (x, v, input) => [
    add(x, add(mul(A, v), mul(C, input))),
    add(mul(E, v), mul(A, input)),
  ];
  return (r, initialX, initialV) => {
    stats.queries++;
    let x = initialX;
    let v = point(initialV);
    for (let n = 0; n <= depth; n++) {
      stats.states++;
      const y = add(x, mul(k, v));
      if (x[0] > wall[1] || v[0] > speedLimit || add(x, mul(eta, v))[0] > support[1] || y[0] > r) return false;
      // A containing wall-rest down-set permits an early accepting return.
      if (x[1] <= wall[0] && v[1] <= 0n) return true;
      const actionAtLower = turn(x[0], v[0]);
      const lowerAction = add(one, div(neg(add(add(wall, x), mul(A, v))), C));
      if (actionAtLower[1] < -actuator[1] || actionAtLower[1] < lowerAction[0]) return false;
      if (n === depth) return true;
      if (midpoint(y) <= midpoint(wall)) [x, v] = propagate(x, v, net);
      else {
        const left = propagate(point(x[0]), point(v[0]), sub(actionAtLower, one)).map(neg);
        const right = propagate(point(x[1]), point(v[1]), sub(turn(x[1], v[1]), one)).map(neg);
        [x, v] = left.map((value, i) => [value[0], right[i][1]]);
      }
    }
  };
}

/** Obtain an outward scalar section bound using sound rejections. */
function upperLimit(lo, hi, tolerance, test) {
  while (hi - lo > tolerance) {
    const at = (lo + hi) / 2n;
    if (test(at)) lo = at;
    else hi = at;
  }
  return hi;
}

/** Compute a certified return-cap upper bound and one vertical outer section. */
function main() {
  const depth = Number(option("depth", "8"));
  const phases = Number(option("phases", "512"));
  const tolerance = parseCoordinate(option("tolerance", "0.0000001"));
  const position = parseCoordinate(option("position", "-1"));
  assert.ok(Number.isSafeInteger(depth) && depth >= 0 && Number.isSafeInteger(phases)
    && phases >= 2 && tolerance > 0n && abs(position) <= scale);
  const actuator = args.includes("--junction") ? junctionActuator() : exact(option("actuator", "1.85"));
  const orbit = referenceOrbit(actuator);
  const { A, C, wall } = orbit;
  const d = div(C, A);
  const k = sub(one, d);
  const speedLimit = div(add(mul(integer(2), wall), mul(C, add(actuator, one))), A)[1];
  const capHi = add(wall, mul(k, point(speedLimit)))[1];
  const qLo = -speedLimit - div(add(add(point(capHi), wall), one), d)[1];
  const stats = { queries: 0, states: 0, phaseSigns: 0, phaseEvaluations: 0 };
  const allowed = outerPredicate({ ...orbit, speedLimit }, depth, phases, stats);
  const Rho = mul(integer(2), A);
  const cap = upperLimit(orbit.cap[1], capHi, tolerance, r => {
    const maxQ = side => upperLimit(qLo, speedLimit, tolerance, q =>
      allowed(r, add(point(side), mul(d, point(q))), q));
    return maxQ(r) + maxQ(-r) >= Rho[0];
  });
  const section = position === scale ? 0n
    : upperLimit(0n, speedLimit, tolerance, v => allowed(cap, mul(wall, point(position)), v));
  const unit = scale / 10n ** 9n;
  const outward = value => {
    const rounded = ceilDivide(value, unit);
    return String(rounded / 10n ** 9n) + "." + String(rounded % 10n ** 9n).padStart(9, "0");
  };
  console.log(JSON.stringify({
    depth, phases, bisectionTolerance: asNumber(tolerance), normalizedPosition: asNumber(position),
    tiltedSupportUpper: outward(cap), speedUpper: outward(section), ...stats,
  }, null, 2));
}

main();
