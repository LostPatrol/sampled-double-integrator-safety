// Outward-rounded two-sided speed certificates at the normalized critical travel.
import assert from "node:assert/strict";
import { spawnSync } from "node:child_process";
import { fileURLToPath, pathToFileURL } from "node:url";
import { hold } from "./damped-threshold.mjs";
import {
  digits, scale, one, zero, point, integer, add, sub, neg, mul, div, asNumber, parseCoordinate,
  exactHold, floorDivide, ceilDivide, envelope, outerStep, velocityBound,
} from "./kernel-certificates.mjs";

const args = process.argv.slice(2);
const option = (key, fallback) => args.find(value => value.startsWith("--" + key + "="))
  ?.split("=")[1] ?? fallback;
const minimum = (a, b) => a < b ? a : b;
const maximum = (a, b) => a > b ? a : b;
const absolute = x => x < 0n ? -x : x;
const exact = value => point(parseCoordinate(value));
const damping = Number(option("damping", "2"));
// The adaptive driver selects the interval-only phase search and its current bracket tolerance.
const rigorousPhases = args.includes("--rigorous-phases");
const phaseDigits = Number(option("phase-digits", "10"));
assert.ok(Number.isSafeInteger(phaseDigits) && phaseDigits > 0 && phaseDigits <= digits);
const phaseTolerance = scale / 10n ** BigInt(phaseDigits);
const speedSearchSteps = Number(option("speed-steps", "32"));
const end = exactHold(one);
const d = div(end.C, end.A);
const k = sub(one, d);
const rho = mul(integer(2), end.A);
const ell = mul(integer(2), end.C);

/** Enclose a uniquely located, increasing root without relying on a floating sign. */
function increasingZero(fn, lo, hi) {
  assert.ok(fn(lo)[1] < 0n && fn(hi)[0] > 0n, "root signs are unresolved");
  while (hi - lo > 2n) {
    const mid = (lo + hi) / 2n;
    const value = fn(mid);
    if (value[1] < 0n) lo = mid;
    else if (value[0] > 0n) hi = mid;
    else {
      // An exactly representable root can obscure the sign at the midpoint.
      const left = (lo + mid) / 2n;
      const right = (mid + hi) / 2n;
      if (left === lo || right === hi || fn(left)[1] >= 0n || fn(right)[0] <= 0n) break;
      lo = left;
      hi = right;
    }
  }
  return [lo, hi];
}

/** Enclose the actuator at the exact one-hold free/saturated junction. */
function junctionActuator() {
  const turn = increasingZero(t => {
    const { A, C } = exactHold(point(t));
    const H = sub(A, mul(end.E, div(C, end.A)));
    return neg(add(sub(d, k), mul(integer(2), sub(H, div(C, end.A)))));
  }, scale / 2n, scale);
  const decay = exactHold(turn).E;
  const ratio = div(sub(decay, end.E), sub(one, decay));
  const z = div(mul(rho, ratio), sub(one, ratio));
  return add(one, div(add(mul(end.E, add(rho, z)), z), end.A));
}

/** Locate the braking-count branch and sum its positive prefix velocities. */
function brakingBranch(actuator) {
  const net = sub(one, actuator);
  const deltaV = mul(end.A, net);
  const brake = v => add(mul(end.E, v), deltaV);
  let before = rho;
  let prefixLength = 0;
  let sigma = k;
  let power = one;
  let distance = mul(k, rho);
  let next = brake(before);
  while (next[0] > 0n) {
    before = next;
    distance = add(distance, before);
    power = mul(power, end.E);
    sigma = add(sigma, power);
    prefixLength++;
    next = brake(before);
  }
  assert.ok(next[1] <= 0n, "braking count could not be certified");
  const noReversal = next[0] === 0n || sigma[0] >= d[1];
  assert.ok(noReversal || sigma[1] < d[0], "reversal branch could not be certified");
  return { before, net, brake, prefixLength, power, sigma, noReversal,
    stoppingWall: div(add(ell, distance), integer(2)) };
}

/** Construct the critical orbit and outward enclosures from the scalar threshold theorem. */
function referenceOrbit(actuator, branch = brakingBranch(actuator)) {
  const { before, net, brake, prefixLength, power, sigma, noReversal } = branch;
  assert.ok(!noReversal, "the critical orbit requires positive reversal");
  const prefixTime = integer(prefixLength);
  const block = exactHold(integer(prefixLength + 1));
  const normal = time => div(
    sub(mul(integer(2), exactHold(add(prefixTime, time)).A), block.A), add(one, block.E),
  );
  const multiplier = t => {
    const time = point(t);
    return sub(sub(mul(integer(2), exactHold(time).C), end.C), mul(normal(time), end.A));
  };
  const freeTurn = exactHold(increasingZero(multiplier, scale / 2n, scale));
  const ratio = div(sub(freeTurn.E, end.E), sub(one, freeTurn.E));
  const freeZ = div(mul(ratio, before), sub(one, mul(ratio, power)));
  const saturatedZ = div(neg(brake(before)), add(one, block.E));
  const z = [minimum(freeZ[0], saturatedZ[0]), minimum(freeZ[1], saturatedZ[1])];
  const finalHold = saturatedZ[1] < freeZ[0] ? "saturated"
    : freeZ[1] < saturatedZ[0] ? "free" : "unresolved";
  assert.ok(z[0] > 0n, "positive reversal amplitude could not be certified");
  const speed = add(rho, z);
  const lastSpeed = add(before, mul(power, z));
  const turnDecay = div(add(z, mul(end.E, lastSpeed)), add(z, lastSpeed));
  const turn = increasingZero(t => sub(turnDecay, exactHold(point(t)).E), scale / 2n, scale);
  const atTurn = exactHold(turn);
  const G = div(atTurn.C, end.A);
  const H = sub(atTurn.A, mul(end.E, G));
  const overshoot = add(mul(sub(H, k), lastSpeed), mul(sub(d, G), z));

  // The orbit starts at x=b and proceeds along the saturated prefix until its turn.
  let intermediate = speed;
  let distance = zero;
  for (let j = 0; j < prefixLength; j++) {
    intermediate = brake(intermediate);
    distance = add(distance, intermediate);
  }
  const b = div(sub(mul(sub(d, k), speed), distance), integer(2));
  const c = sub(ell, b);
  const wall = add(c, overshoot);
  const eta = normal(turn);
  const support = add(b, mul(eta, speed));
  const cycle = [];
  let x = b;
  let v = speed;
  for (let j = 0; j <= prefixLength; j++) {
    cycle.push([x, v]);
    x = add(x, add(mul(end.A, v), mul(end.C, net)));
    v = brake(v);
  }
  const right = [...cycle, [c, neg(z)], [c, neg(speed)]];
  const vertices = [...right, ...right.map(([x, v]) => [neg(x), neg(v)]), [wall, zero]];
  return { ...end, wall, eta, support, prefixLength, atTurn, actuator, net, finalHold,
    reference: { b, c, z, speed, xLast: cycle.at(-1)[0], lastSpeed, turn, sigma },
    cycleSections: cycle.map(([x, v]) => ({ position: div(x, wall), speed: v })),
    cap: add(c, mul(d, z)), vertices: vertices.map(([x, v]) => [x[0], v[0]]) };
}

/** Build the concave right boundary of the exact rational seed down-hull. */
function seedChain(vertices) {
  const descending = (a, b) => a > b ? -1 : a < b ? 1 : 0;
  vertices.sort(([x, v], [y, w]) => descending(x, y) || descending(v, w));
  const chain = [];
  for (const [x, v] of vertices) {
    if (chain.length && v <= chain.at(-1)[1]) continue;
    while (chain.length >= 2) {
      const [a, u] = chain.at(-2);
      const [b, w] = chain.at(-1);
      if ((b - a) * (v - w) > (x - b) * (w - u)) break;
      chain.pop();
    }
    chain.push([x, v]);
  }
  return chain;
}

/** Test a rational corner against the seed profile using exact integer products. */
function inSeed(chain, x, v) {
  if (v <= chain[0][1]) return x <= chain[0][0];
  if (v > chain.at(-1)[1]) return false;
  let lo = 0;
  let hi = chain.length - 1;
  while (hi - lo > 1) {
    const mid = (lo + hi) >> 1;
    if (v <= chain[mid][1]) hi = mid;
    else lo = mid;
  }
  const [a, u] = chain[lo];
  const [b, w] = chain[hi];
  return (w - v) * a + (v - u) * b >= (w - u) * x;
}

/** Find a certified lower bound on the upper-wall action at a rational corner. */
function upperWallAction(wall, x, v, exactWall) {
  if (exactWall) {
    assert.ok(v < 0n);
    return sub(neg(one), div(mul(end.A, point(v)), end.C))[0];
  }
  if (x >= wall[0]) return undefined;
  const vx = point(v);
  const clearance = sub(wall, point(x));
  const terminal = sub(div(sub(clearance, mul(end.A, vx)), end.C), one);
  if (v <= 0n || mul(k, vx)[1] <= clearance[0]) return terminal[0];

  // Use a cheap proposal to shorten the bracket. Only checked rational phases
  // below can influence the returned action.
  const gap = asNumber(clearance[0]);
  const velocity = asNumber(v);
  let approximateLo = 0;
  let approximateHi = 1;
  for (let j = 0; j < 46; j++) {
    const t = (approximateLo + approximateHi) / 2;
    const { decay, positionGain, velocityGain } = hold(damping, t);
    if (velocity * (velocityGain - positionGain * decay / velocityGain) < gap) approximateLo = t;
    else approximateHi = t;
  }
  const left = Math.max(0, approximateLo - 2e-12);
  if (rigorousPhases) {
    // Sign-test v*k_t against the smaller enclosed clearance. At t=h the
    // turn can be absent, in which case the terminal action is still valid.
    let lo = 0n;
    let hi = scale;
    let bracketHold;
    const atPhase = t => {
      const at = exactHold(point(t));
      if (at.A[0] <= 0n) return undefined;
      const kt = sub(at.A, div(mul(at.C, at.E), at.A));
      return { at, position: mul(kt, vx) };
    };
    const proposedLeft = parseCoordinate(left.toFixed(16));
    const proposedRight = parseCoordinate(Math.min(1, approximateHi + 2e-12).toFixed(16));
    if (proposedLeft > 0n) {
      const checked = atPhase(proposedLeft);
      if (checked && checked.position[1] <= clearance[0]) {
        lo = proposedLeft;
        bracketHold = checked.at;
      }
    }
    if (lo < proposedRight && proposedRight < scale) {
      const checked = atPhase(proposedRight);
      if (checked && checked.position[0] > clearance[0]) hi = proposedRight;
    }
    while (hi - lo > phaseTolerance) {
      const mid = (lo + hi) / 2n;
      const checked = atPhase(mid);
      if (!checked) break;
      const { at, position } = checked;
      if (position[1] <= clearance[0]) {
        lo = mid;
        bracketHold = at;
      } else if (position[0] > clearance[0]) hi = mid;
      else {
        // Move a strictly positive distance to either side of an unresolved sign.
        const smaller = (lo + mid) / 2n;
        if (smaller === lo) break;
        const before = atPhase(smaller);
        if (!before || before.position[1] > clearance[0]) break;
        lo = smaller;
        bracketHold = before.at;
      }
    }
    if (!bracketHold) return undefined;
    return minimum(terminal[0], sub(neg(one), div(mul(bracketHold.E, vx), bracketHold.A))[0]);
  }

  // The turn only needs a certified lower bracket, since E_t / A_t decreases.
  if (left === 0) return undefined;
  const t = exact(left.toFixed(16));
  const { A, C, E } = exactHold(t);
  if (A[0] <= 0n) return undefined;
  const turnSlope = sub(A, div(mul(C, E), A));
  if (mul(turnSlope, vx)[1] > clearance[0]) return undefined;
  // If the active phase is h, include its action too.
  const turnLower = sub(neg(one), div(mul(E, vx), A))[0];
  return minimum(turnLower, terminal[0]);
}

/** Check the primitive conditions and return the data shared by both successor tests. */
function checkedNode(model, cap, x, v, exactWall) {
  const wall = model.wall;
  const position = exactWall ? wall : point(x);
  const y = add(position, mul(k, point(v)));
  if (v > model.speedBox || y[1] > cap) return undefined;
  // The sharp support rejects exterior trials before spending work on a phase search.
  if (add(position, mul(model.eta, point(v)))[0] > model.support[1]) return undefined;
  const action = upperWallAction(wall, x, v, exactWall);
  if (action === undefined || action < -model.actuator[0]) return undefined;
  // Compare the upper action against the reflected final-phase lower action.
  const lowerAction = add(one, div(neg(add(add(wall, position), mul(end.A, point(v)))), end.C));
  if (action < lowerAction[1]) return undefined;
  return { position, y, action };
}

/** Keep only the continuation not already certified by the analytic seed test. */
function checkedContinuation(model, v, exactWall, node) {
  const { mode, stats } = model.capture;
  const velocity = point(v);
  const braking = () => {
    stats.enclosures++;
    return [
      add(node.position, add(mul(end.A, velocity), mul(end.C, model.net)))[1],
      add(mul(end.E, velocity), mul(end.A, model.net))[1],
      false,
    ];
  };
  const reflection = () => {
    stats.enclosures++;
    const net = point(node.action - scale);
    return [
      exactWall ? sub(ell, model.wall)[1]
        : neg(add(node.position, add(mul(end.A, velocity), mul(end.C, net))))[1],
      neg(add(mul(end.E, velocity), mul(end.A, net)))[1],
      false,
    ];
  };
  if (mode === "tree") return [braking(), reflection()];

  // At y <= W the reflected successor is below P. At y >= W, braking enters the wall rest down-set.
  if (node.y[1] <= model.wall[0]) return [braking()];
  if (node.y[0] >= model.wall[1]) return [reflection()];

  // An unresolved sign needs a certified seed member, never a two-way continuation.
  stats.ambiguous++;
  const b = braking();
  const g = reflection();
  if (inSeed(model.seed, b[0], b[1]) || (b[0] <= model.wall[0] && b[1] <= 0n)) return [g];
  if (inSeed(model.seed, g[0], g[1])) return [b];
  stats.unresolved++;
  return undefined;
}

/** Verify the deterministic path, with the full tree available as a comparison baseline. */
function capture(model, cap, initial, depth, budget) {
  const { mode, stats } = model.capture;
  stats.calls++;
  let frontier = [initial];
  let visits = 0;
  for (let level = 0; frontier.length > 0; level++) {
    stats.maxWidth = Math.max(stats.maxWidth, frontier.length);
    stats.maxDepth = Math.max(stats.maxDepth, level);
    const successors = [];
    for (const [x, v, exactWall] of frontier) {
      if (++visits > budget) {
        stats.budgetHits++;
        return undefined;
      }
      stats.visits++;
      if (!exactWall && inSeed(model.seed, x, v)) continue;
      if (level >= depth) {
        stats.depthHits++;
        return undefined;
      }
      const node = checkedNode(model, cap, x, v, exactWall);
      if (!node) return undefined;
      const next = checkedContinuation(model, v, exactWall, node);
      if (!next) return undefined;
      stats.expanded++;
      successors.push(...next);
    }
    if (successors.length === 0) return { visits, longest: level };
    if (mode === "path") assert.ok(successors.length === 1);
    frontier = successors;
  }
}

/** Certify one side of the return chord using monotonicity along the return line. */
function chordSide(model, cap, y, depth, budget) {
  let lo = -model.speedBox - div(point(absolute(y) + scale), d)[1];
  let hi = minimum(model.speedBox, div(sub(model.wall, point(y)), d)[1]);
  const check = q => capture(model, cap, [add(point(y), mul(d, point(q)))[1], q, false], depth, budget);
  let witness = check(lo);
  if (!witness) return undefined;
  for (let i = 0; i < speedSearchSteps && hi - lo > 1n; i++) {
    const candidate = (lo + hi) / 2n;
    const result = check(candidate);
    if (result) {
      lo = candidate;
      witness = result;
    } else hi = candidate;
  }
  return { speed: lo, ...witness };
}

/** Use a finite, strictly certified chord to construct the invariant inner set. */
function jointChord(model, cap, depth, budget) {
  if (cap < model.cap[1]) return undefined;
  const positive = chordSide(model, cap, cap, depth, budget);
  const negative = chordSide(model, cap, -cap, depth, budget);
  if (positive && negative && positive.speed + negative.speed > rho[1]) {
    return { cap, positive, negative };
  }
  return undefined;
}

/** Transform exact physical-coordinate cuts into conservative normalized-position cuts. */
function normalizedCuts(cuts, wall) {
  return cuts.map(([a, b, c]) => {
    const coefficient = mul(point(a), wall);
    return [coefficient[0], b, c + coefficient[1] - coefficient[0]];
  });
}

/** Enclose all slope changes of the upper speed envelope, including both walls. */
function upperBreakpoints(cuts) {
  const events = [[-scale, -scale], [scale, scale]];
  for (const { start } of envelope(cuts, true)) {
    if (!start) continue;
    const [numerator, denominator] = start;
    if (numerator <= -denominator || numerator >= denominator) continue;
    events.push([floorDivide(numerator * scale, denominator), ceilDivide(numerator * scale, denominator)]);
  }
  return events;
}

/** Compute an outward cap for x+kv over all sections of the current outer model. */
function outerCap(model, cuts, breakpoints) {
  let cap = model.cap[1];
  for (const [left, right] of breakpoints) {
    const speed = velocityBound(cuts, left, true);
    cap = maximum(cap, add(mul(model.wall, point(right)), mul(k, point(speed)))[1]);
  }
  return cap;
}

/** Search for a chord cap, keeping only candidates with a complete proof. */
function findChord(model, cap, depth, budget, refinements, previous) {
  const base = model.cap[1];
  const near = base + maximum(1n, (cap - base) / 4096n);
  let best = previous ?? jointChord(model, near, depth, budget);
  if (!best) best = jointChord(model, base, depth, budget);
  let lo = best?.cap ?? base;
  // The admissible return cap can exceed the true tilted support of K.
  const headroom = maximum(cap - base, mul(k, rho)[1] / 16n);
  const hiLimit = add(model.wall, mul(k, point(model.speedBox)))[1];
  let hi = minimum(hiLimit, cap + headroom);
  for (let attempt = 0; attempt < refinements && hi - lo > 1n; attempt++) {
    const at = (hi + lo) / 2n;
    const proof = jointChord(model, at, depth, budget);
    if (proof) {
      best = proof;
      lo = at;
    } else hi = at;
  }
  return best;
}

/** Interpolate exact certified points, rounding the result down for use as a lower bound. */
function innerVelocity(points, x) {
  let left = 0;
  let right = points.length - 1;
  while (right - left > 1) {
    const mid = (left + right) >> 1;
    if (x < points[mid][0]) right = mid;
    else left = mid;
  }
  const [p, v] = points[left];
  const [q, w] = points[right];
  return floorDivide((q - x) * v + (x - p) * w, q - p);
}

/** Bound the gap over the true full position domain, including both physical walls. */
function uniformGap(cuts, breakpoints, points) {
  let gap = 0n;
  let worst = 0n;
  const record = (width, location) => {
    if (width > gap) {
      gap = width;
      worst = location;
    }
  };
  for (const [p, v] of points) record(velocityBound(cuts, p, true) - v, p);
  for (const [lo, hi] of breakpoints) {
    const upper = velocityBound(cuts, lo, true);
    const lower = minimum(innerVelocity(points, lo), innerVelocity(points, hi));
    record(upper - lower, (lo + hi) / 2n);
  }
  return { gap, worst };
}

/** Generate a grid dense near the walls, with fixed rational normalized coordinates. */
function sections(grid, cycleSections) {
  const count = BigInt(grid);
  const gridPoints = Array.from({ length: grid + 1 }, (_, index) => {
    const side = BigInt(Math.min(index, grid - index));
    const value = scale - scale * (2n * side) ** 3n / count ** 3n;
    return 2 * index <= grid ? -value : value;
  });
  for (const { position: [lo, hi] } of cycleSections) gridPoints.push((lo + hi) / 2n);
  return [...new Set(gridPoints)].sort((a, b) => a < b ? -1 : a > b ? 1 : 0);
}

/** Interpolate each exact cycle point to the two known safe wall rests. */
function seedVelocity(cycleSections, position) {
  let lower = 0n;
  for (const { position: p, speed } of cycleSections) {
    const right = div(point(scale - position), sub(one, p));
    const left = div(point(scale + position), add(one, p));
    lower = maximum(lower, mul(point(minimum(right[0], left[0])), speed)[0]);
  }
  return lower;
}

/** Render the chosen fixed-point number as an exact decimal string. */
function format(value, places = digits) {
  const magnitude = absolute(value);
  const whole = magnitude / scale;
  const fraction = (magnitude % scale).toString().padStart(digits, "0").slice(0, places);
  return (value < 0n ? "-" : "") + whole + "." + fraction;
}

/** Check both orientations of candidate speeds on every grid section. */
function certifySections(model, cuts, grid, chord, depth, budget, previous) {
  let longest = 0;
  let verified = 0;
  const points = sections(grid, model.cycleSections).map(p => {
    if (p === scale) return [p, 0n];
    const position = mul(point(p), model.wall);
    let lo = seedVelocity(model.cycleSections, p);
    if (previous) lo = maximum(lo, innerVelocity(previous, p));
    if (!chord) return [p, lo];
    let hi = velocityBound(cuts, p, true);
    for (let i = 0; i < (rigorousPhases ? speedSearchSteps : 25) && hi - lo > 1n; i++) {
      const speed = (lo + hi) / 2n;
      const forward = capture(model, chord.cap, [position[1], speed, false], depth, budget);
      const reverse = forward && capture(model, chord.cap,
        [-position[0], -speed, p === -scale], depth, budget);
      if (reverse) {
        lo = speed;
        verified++;
        longest = Math.max(longest, forward.longest, reverse.longest);
      } else hi = speed;
    }
    return [p, lo];
  });
  return { points, verified, longest };
}

/** Certify the piecewise-linear stopping-distance branch, using rounded line envelopes. */
function stoppingCertificate(actuator, branch, epsilon) {
  const wall = branch.stoppingWall;
  const speedBox = div(add(mul(integer(2), wall), mul(end.C, add(actuator, one))), end.A)[1];
  const inner = [];
  const outer = [];
  let slope = k;
  let offset = zero;
  let brakeOffset = zero;
  let power = one;
  let speed = point(speedBox);
  for (;;) {
    inner.push([wall[0], slope[1], wall[0] + offset[0]]);
    outer.push([wall[1], slope[0], wall[1] + offset[1]]);
    speed = branch.brake(speed);
    if (speed[1] <= 0n) break;
    power = mul(power, end.E);
    brakeOffset = add(mul(end.E, brakeOffset), mul(end.A, neg(branch.net)));
    slope = add(slope, power);
    offset = add(offset, brakeOffset);
  }
  const locations = [...new Set(upperBreakpoints(inner).flat())].sort((a, b) => a < b ? -1 : a > b ? 1 : 0);
  const points = locations.map(x => [x, velocityBound(inner, x, false)]);
  const { gap, worst } = uniformGap(outer, upperBreakpoints(outer), points);
  return {
    model: { damping: option("damping", "2"), actuator: actuator.map(value => format(value)), period: 1, disturbance: 1 },
    brakingHolds: branch.prefixLength + 1,
    finalHold: "no-reversal",
    workingDigits: digits,
    wallInterval: wall.map(value => format(value)),
    requestedTolerance: format(epsilon),
    status: gap <= epsilon ? "tolerance-met" : "refinement-limit",
    normalizedBounds: args.includes("--emit-bounds") ? {
      lowerPolyline: points.map(row => row.map(value => format(value))),
      upperCuts: envelope(outer, true).map(({ cut }) => cut.map(value => format(value))),
    } : undefined,
    rounds: [{ gap: format(gap), worstNormalizedPosition: format(worst) }],
  };
}

/** Refine the rigorous outer cut and the verified inner grid until the requested tolerance. */
function main() {
  let grid = Number(option("grid", "32"));
  const maxGrid = Number(option("max-grid", String(grid)));
  let depth = Number(option("depth", "100"));
  const budget = Number(option("budget", "1000"));
  const passes = Number(option("passes", "8"));
  const refinements = Number(option("cap-steps", "10"));
  const epsilon = parseCoordinate(option("epsilon", "0.005"));
  const captureMode = option("capture-mode", "path");
  assert.ok([grid, maxGrid, depth, budget, passes, refinements].every(Number.isSafeInteger)
    && grid >= 2 && grid % 2 === 0 && maxGrid >= grid
    && depth > 0 && budget > 0 && passes > 0 && refinements > 0 && epsilon > 0n
    && Number.isSafeInteger(speedSearchSteps) && speedSearchSteps > 0
    && ["tree", "path"].includes(captureMode));

  const junction = args.includes("--junction");
  assert.ok(!junction || parseCoordinate(option("damping", "2")) > 0n,
    "the positive-reversal junction requires positive damping");
  const actuator = junction ? junctionActuator() : exact(option("actuator", "1.85"));
  const branch = brakingBranch(actuator);
  if (branch.noReversal) {
    console.log(JSON.stringify(stoppingCertificate(actuator, branch, epsilon), null, 2));
    return;
  }
  const orbit = referenceOrbit(actuator, branch);
  const maxNet = add(actuator, one);
  const speedBox = div(add(mul(integer(2), orbit.wall), mul(end.C, maxNet)), end.A)[1];
  const model = { ...orbit, speedBox, seed: seedChain(orbit.vertices) };
  // Count work across all proposed chord and section witnesses, including failed attempts.
  const captureStats = { calls: 0, visits: 0, expanded: 0, enclosures: 0, maxWidth: 0, maxDepth: 0,
    ambiguous: 0, unresolved: 0, budgetHits: 0, depthHits: 0 };
  model.capture = { mode: captureMode, stats: captureStats };
  const paddedSupport = orbit.support[1] + ceilDivide((orbit.eta[1] - orbit.eta[0]) * speedBox, scale);
  let outer = [[scale, 0n, orbit.wall[1]], [0n, scale, speedBox], [scale, orbit.eta[0], paddedSupport]];
  let points;
  let chord;
  let gap;
  let cuts;
  const rounds = [];
  const displayPlaces = rigorousPhases ? digits : 9;
  const decimalUnit = scale / 10n ** BigInt(displayPlaces);
  const displayUpper = value => format(ceilDivide(value, decimalUnit) * decimalUnit, displayPlaces);
  const displayLower = value => format(floorDivide(value, decimalUnit) * decimalUnit, displayPlaces);
  for (;;) {
    const checkpoints = Array.from({ length: grid },
      (_, j) => exactHold(div(integer((j + 1) ** 2), integer(grid ** 2))));
    checkpoints.push(orbit.atTurn);
    for (let n = 0; n < passes; n++) outer = outerStep(model, outer, checkpoints, speedBox, actuator[1]);
    cuts = normalizedCuts(outer, orbit.wall);
    const breakpoints = upperBreakpoints(cuts);
    const cap = outerCap(model, cuts, breakpoints);
    chord = findChord(model, cap, depth, budget, refinements, chord);
    const certified = certifySections(model, cuts, grid, chord, depth, budget, points);
    points = certified.points;
    const checked = uniformGap(cuts, breakpoints, points);
    gap = checked.gap;
    rounds.push({
      grid, depth, outerRows: cuts.length, certified: certified.verified, longestTreePath: certified.longest,
      innerReturnCap: chord && format(chord.cap), tiltedSupportUpper: displayUpper(cap), gap: format(gap),
      worstNormalizedPosition: format(checked.worst),
      wallSpeedInterval: [displayLower(points[0][1]), displayUpper(velocityBound(cuts, -scale, true))],
      centerSpeedInterval: [displayLower(innerVelocity(points, 0n)), displayUpper(velocityBound(cuts, 0n, true))],
    });
    if (gap <= epsilon || 2 * grid > maxGrid) break;
    grid *= 2;
    depth *= 2;
  }
  console.log(JSON.stringify({
    model: { damping: digits === 20 ? damping : option("damping", "2"),
      actuator: actuator.map(value => format(value)), period: 1, disturbance: 1 },
    workingDigits: digits,
    brakingHolds: orbit.prefixLength + 1,
    finalHold: junction ? "zero-multiplier-junction" : orbit.finalHold,
    wallInterval: [displayLower(orbit.wall[0]), displayUpper(orbit.wall[1])],
    chord: chord && {
      rootCap: format(chord.cap),
      positiveSpeed: format(chord.positive.speed), negativeSpeed: format(chord.negative.speed),
      strictWidthMargin: format(chord.positive.speed + chord.negative.speed - rho[1]),
      maxDepth: Math.max(chord.positive.longest, chord.negative.longest),
    },
    requestedTolerance: format(epsilon),
    status: gap <= epsilon ? "tolerance-met" : "refinement-limit",
    capture: { mode: captureMode, ...captureStats },
    normalizedBounds: args.includes("--emit-bounds") ? {
      lowerPolyline: points.map(([p, v]) => [format(p), format(v)]),
      upperCuts: envelope(cuts, true).map(({ cut }) => cut.map(value => format(value))),
    } : undefined,
    rounds,
  }, null, 2));
}

/** Escalate the arithmetic and witness-search budgets until a verified gap meets the target. */
function adaptiveMain() {
  const maxRounds = Number(option("max-rounds", "0"));
  const initialGrid = Number(option("grid", "16"));
  const initialDepth = Number(option("depth", "24"));
  const passes = Number(option("passes", "8"));
  const capSteps = Number(option("cap-steps", "12"));
  const speedSteps = Number(option("speed-steps", "32"));
  const epsilon = parseCoordinate(option("epsilon", "0.005"));
  assert.ok(Number.isSafeInteger(maxRounds) && maxRounds >= 0 && epsilon > 0n);
  assert.ok([initialGrid, initialDepth, passes, capSteps, speedSteps].every(n => Number.isSafeInteger(n) && n > 0)
    && initialGrid % 2 === 0);
  const managed = /^(--auto|--max-rounds=|--grid=|--max-grid=|--depth=|--budget=|--digits=|--passes=|--cap-steps=|--speed-steps=|--phase-digits=)/;
  const forwarded = args.filter(arg => !managed.test(arg));
  const script = fileURLToPath(import.meta.url);
  const attempts = [];
  let result;
  for (let n = 0; maxRounds === 0 || n < maxRounds; n++) {
    const grid = initialGrid * 2 ** n;
    const depth = initialDepth + 12 * n;
    const workingDigits = digits + 8 * n;
    const budget = option("capture-mode", "path") === "tree" ? Math.max(1000, 2 ** n * (depth + 1)) : depth + 1;
    const child = spawnSync(process.execPath, [script, ...forwarded, "--rigorous-phases",
      `--digits=${workingDigits}`, `--phase-digits=${10 + 3 * n}`, `--grid=${grid}`, `--max-grid=${grid}`,
      `--depth=${depth}`, `--budget=${budget}`, `--passes=${passes + 4 * n}`,
      `--speed-steps=${speedSteps + 6 * n}`, `--cap-steps=${capSteps + 4 * n}`],
    { encoding: "utf8", maxBuffer: 64 * 1024 * 1024 });
    if (child.error) throw child.error;
    if (child.status !== 0) {
      const unresolved = /root signs are unresolved|braking count could not be certified|reversal branch could not be certified|positive reversal amplitude could not be certified/.exec(child.stderr);
      if (!unresolved) throw new Error(child.stderr || `certificate worker exited with ${child.status}`);
      attempts.push({ grid, depth, workingDigits, unresolved: unresolved[0] });
      continue;
    }
    result = JSON.parse(child.stdout);
    attempts.push({ grid, depth, workingDigits, gap: result.rounds.at(-1).gap });
    if (result.status === "tolerance-met") break;
  }
  console.log(JSON.stringify({ requestedTolerance: format(epsilon), status: "refinement-limit", ...result,
    adaptiveAttempts: attempts }, null, 2));
}

export { referenceOrbit, junctionActuator, format };

if (process.argv[1] && pathToFileURL(process.argv[1]).href === import.meta.url) {
  if (args.includes("--auto")) adaptiveMain();
  else main();
}
