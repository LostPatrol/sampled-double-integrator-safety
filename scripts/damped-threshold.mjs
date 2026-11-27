// Verify damped-axis thresholds, critical support, and exact wall-speed arcs.
import assert from "node:assert/strict";
import { pathToFileURL } from "node:url";

const tolerance = 1e-10;

/** Evaluate the exact transition coefficients of a damped hold. */
function hold(damping, time) {
  if (damping === 0) return { decay: 1, velocityGain: time, positionGain: time * time / 2 };
  const decay = Math.exp(-damping * time);
  const velocityGain = -Math.expm1(-damping * time) / damping;
  const positionGain = (time - velocityGain) / damping;
  return { decay, velocityGain, positionGain };
}

/** Compute continuous saturated braking distance. */
function brakingDistance(damping, margin, speed) {
  const ratio = damping * speed / margin;
  const integral = ratio < 1e-3
    ? ratio ** 2 * (1 / 2 - ratio / 3 + ratio ** 2 / 4 - ratio ** 3 / 5)
    : ratio - Math.log1p(ratio);
  return margin * integral / damping ** 2;
}

/** Find a zero of a continuous increasing function on a verified bracket. */
function increasingZero(fn, lower, upper) {
  assert.ok(fn(lower) <= tolerance && fn(upper) >= -tolerance);
  for (let step = 0; step < 65; step++) {
    const middle = (lower + upper) / 2;
    if (fn(middle) < 0) lower = middle;
    else upper = middle;
  }
  return (lower + upper) / 2;
}

/** Compare the actual extreme hold trajectories with the exact stopping certificate. */
function verifyBrakingArc(model, geometry, initialPosition, speed, returnSpeed) {
  const { damping, period, disturbance, actuator } = model;
  const { wall, nearCorner, speedLimit } = geometry;
  const margin = actuator - disturbance;
  const end = hold(damping, period);
  const stopTime = Math.log1p(damping * speed / margin) / damping;
  assert.ok(stopTime <= period + tolerance && initialPosition <= wall + tolerance);
  const low = initialPosition - positionPeak(damping, period, speed, -margin);
  const high = initialPosition + positionPeak(damping, period, -speed, actuator + disturbance);
  assert.ok(Math.abs(low + wall) < tolerance && high <= wall + tolerance);

  // The higher disturbance endpoint dominates the whole capture rectangle.
  const targetPosition = initialPosition - end.velocityGain * speed
    + end.positionGain * (actuator + disturbance);
  const targetSpeed = -end.decay * speed + end.velocityGain * (actuator + disturbance);
  const lowSpeed = targetSpeed - 2 * disturbance * end.velocityGain;
  assert.ok(lowSpeed >= -tolerance);
  const velocityExcess = targetSpeed - speedLimit;
  const capturePosition = velocityExcess > tolerance
    ? nearCorner - (nearCorner + wall) * velocityExcess / (returnSpeed - speedLimit)
    : nearCorner;
  assert.ok(targetSpeed <= returnSpeed + tolerance && targetPosition <= capturePosition + tolerance);
  return { speed, stopTime, endSpeedUnderWorstBraking: lowSpeed };
}

/** Find the peak of the position increment along one constant-input hold. */
function positionPeak(damping, period, velocity, netInput) {
  const atEnd = hold(damping, period);
  const endVelocity = atEnd.decay * velocity + atEnd.velocityGain * netInput;
  const endPosition = atEnd.velocityGain * velocity + atEnd.positionGain * netInput;
  if (velocity <= 0 || endVelocity >= 0) return Math.max(0, endPosition);
  const turnTime = Math.log1p(-damping * velocity / netInput) / damping;
  const atTurn = hold(damping, turnTime);
  return atTurn.velocityGain * velocity + atTurn.positionGain * netInput;
}

/** Solve the scalar time equation and construct the certified polygon. */
function solve({ damping, period, disturbance, actuator }) {
  const { decay, velocityGain, positionGain } = hold(damping, period);
  const endWeight = positionGain / velocityGain;
  const startWeight = period - endWeight;
  const reversal = 2 * disturbance * velocityGain;
  const positionJump = 2 * disturbance * positionGain;
  const capacity = (actuator - disturbance) * velocityGain - decay * reversal;
  assert.ok(capacity >= -tolerance, "parameters outside the one-hold branch");

  let lower = period / 2;
  let upper = period;
  for (let iteration = 0; iteration < 60; iteration++) {
    const time = (lower + upper) / 2;
    const turn = hold(damping, time);
    const difference = turn.velocityGain - (1 + decay) * turn.positionGain / velocityGain;
    if (2 * difference + endWeight - startWeight > 0) lower = time;
    else upper = time;
  }

  const turnTime = (lower + upper) / 2;
  const turnDecay = Math.exp(-damping * turnTime);
  const ratio = (turnDecay - decay) / (1 - turnDecay);
  const unconstrained = reversal * ratio / (1 - ratio);
  const overshoot = Math.min(unconstrained, Math.max(0, capacity) / (1 + decay));
  const speed = reversal + overshoot;
  const nearCorner = (endWeight - startWeight) * speed / 2;
  const positionLimit = positionJump - nearCorner;
  const slope = (positionLimit - nearCorner) / (speed + overshoot);
  const stripLimit = positionLimit - slope * overshoot;
  const brake = (decay * speed + overshoot) / velocityGain;
  const tail = positionPeak(damping, period, speed, -brake) - startWeight * speed
    + endWeight * overshoot;
  const width = 2 * (positionLimit + tail);
  if (overshoot === unconstrained) {
    const rootWidth = 4 * disturbance * hold(damping, turnTime).positionGain;
    assert.ok(Math.abs(rootWidth - width) < tolerance);
  }

  return {
    width, overshoot, unconstrained, actualActuator: disturbance + brake,
    speed, nearCorner, positionLimit, slope, stripLimit, startWeight, endWeight,
    oldWidth: period * reversal,
  };
}

/** Integrate the absolute disturbance kernel for an arbitrary terminal half-space. */
function disturbanceSupport(damping, period, positionNormal, velocityNormal) {
  const end = hold(damping, period);
  const integral = positionNormal * end.positionGain + velocityNormal * end.velocityGain;
  const endKernel = positionNormal * end.velocityGain + velocityNormal * end.decay;
  if (velocityNormal * endKernel >= 0) return Math.abs(integral);
  const rootDecay = positionNormal / (positionNormal - damping * velocityNormal);
  const root = hold(damping, -Math.log(rootDecay) / damping);
  const first = positionNormal * root.positionGain + velocityNormal * root.velocityGain;
  return Math.abs(first) + Math.abs(integral - first);
}

/** Check wall-entry certificates and the exact support identity for a reversing cycle. */
function verifyCriticalKernel(model, geometry) {
  const { damping, period, disturbance, actuator } = model;
  const { width, overshoot, positionLimit, speedLimit, firstPosition, turnSpeed, edges, holds } =
    geometry;
  const wall = width / 2;
  const clearance = wall - positionLimit;
  const end = hold(damping, period);
  const endWeight = end.positionGain / end.velocityGain;
  const startWeight = period - endWeight;
  const turnNet = -(end.decay * turnSpeed + overshoot) / end.velocityGain;
  const turn = Math.log1p(-damping * turnSpeed / turnNet) / damping;
  assert.ok(turn > period / 2 && turn < period);
  assert.ok(clearance > 0 && clearance < endWeight * overshoot);

  /** Find an admissible one-hold action from the right wall into the old polygon. */
  function wallAction(velocity) {
    let lower = -overshoot;
    let upper = speedLimit;
    for (let step = 0; step < 60; step++) {
      const q = (lower + upper) / 2;
      const xPlus = wall + startWeight * velocity + endWeight * q;
      if (edges.every(({ slope, bound }) => xPlus + slope * q <= bound)) lower = q;
      else upper = q;
    }
    const action = (lower - end.decay * velocity) / end.velocityGain - disturbance;
    const xNext = wall + end.velocityGain * velocity + end.positionGain * action;
    const vNext = end.decay * velocity + end.velocityGain * action;
    const worstPeak = Math.max(
      wall + positionPeak(damping, period, velocity, action + disturbance),
      -wall + positionPeak(damping, period, -velocity, -action + disturbance),
    );
    if (Math.abs(action) > actuator + tolerance
      || Math.abs(vNext) + disturbance * end.velocityGain > speedLimit + tolerance
      || worstPeak > wall + tolerance) return undefined;
    for (const { slope, bound } of edges) {
      const support = disturbance * disturbanceSupport(damping, period, 1, slope);
      if (Math.abs(xNext + slope * vNext) + support > bound + tolerance) return undefined;
    }
    return action;
  }

  const restAction = wallAction(0);
  assert.ok(restAction < -disturbance && restAction > -actuator);
  assert.notEqual(wallAction(-speedLimit), undefined);
  let extension = speedLimit / 8;
  for (let step = 0; step < 50 && wallAction(-speedLimit - extension) === undefined; step++) {
    extension /= 2;
  }
  let inwardSpeed = speedLimit + extension;
  assert.ok(inwardSpeed > speedLimit);
  assert.notEqual(wallAction(-inwardSpeed), undefined);
  const wallToCornerSpeed = (wall + endWeight * speedLimit - firstPosition) / startWeight;
  const wallToCornerAction = (speedLimit + end.decay * wallToCornerSpeed)
    / end.velocityGain - disturbance;
  if (wallToCornerAction <= actuator) {
    assert.notEqual(wallAction(-wallToCornerSpeed), undefined);
    inwardSpeed = Math.max(inwardSpeed, wallToCornerSpeed);
  }

  // Test the two endpoints and midpoint of the exact position-speed arc when physical.
  const margin = actuator - disturbance;
  for (const y of [0, overshoot / 2, overshoot]) {
    const startingSpeed = (margin * end.velocityGain - y) / end.decay;
    const position = brakingDistance(damping, margin, startingSpeed) - wall;
    if (position > wall + tolerance) continue;
    verifyBrakingArc(model, { wall, nearCorner: firstPosition, speedLimit },
      position, startingSpeed, speedLimit);
  }

  const endTime = holds * period;
  const peakCoefficients = hold(damping, (holds - 1) * period + turn);
  const blockCoefficients = hold(damping, endTime);
  const eta = (2 * peakCoefficients.velocityGain - blockCoefficients.velocityGain)
    / (1 + blockCoefficients.decay);
  const criticalSupport = firstPosition + eta * speedLimit;
  const tangentCoefficient = hold(damping, (holds - 1) * period).velocityGain
    + end.decay ** (holds - 1) * (hold(damping, turn).velocityGain
    - hold(damping, turn).positionGain * hold(damping, turn).decay
    / hold(damping, turn).velocityGain);
  assert.ok(eta > tangentCoefficient);

  // Exercise the drift identity at an independent state and input sequence.
  const initialX = -wall / 3;
  const initialV = speedLimit / 4;
  let x = initialX;
  let v = initialV;
  let difference = 0;
  for (let stage = 0; stage < holds; stage++) {
    const final = stage === holds - 1;
    const action = actuator * (stage % 2 === 0 ? 0.3 : -0.2);
    const untilPeak = (holds - 1 - stage) * period + turn;
    const segmentStart = hold(damping, untilPeak);
    const segmentEnd = hold(damping, Math.max(0, untilPeak - period));
    const terminalStart = hold(damping, endTime - stage * period);
    const terminalEnd = hold(damping, endTime - (stage + 1) * period);
    const lambda = 2 * (segmentStart.positionGain - segmentEnd.positionGain)
      - (terminalStart.positionGain - terminalEnd.positionGain)
      - eta * (terminalStart.velocityGain - terminalEnd.velocityGain);
    const referenceAction = final ? turnNet - disturbance : -actuator;
    if (final) {
      assert.ok(lambda >= -tolerance);
      assert.ok(Math.abs(lambda * (referenceAction + actuator)) <= tolerance);
      const turnCoefficients = hold(damping, turn);
      const counterfactualPeak = x + turnCoefficients.velocityGain * v
        + turnCoefficients.positionGain * (action + disturbance);
      difference += 2 * (wall - counterfactualPeak);
    } else {
      assert.ok(lambda > 0);
    }
    difference += lambda * (action - referenceAction);
    const net = action + (final ? -disturbance : disturbance);
    x += end.velocityGain * v + end.positionGain * net;
    v = end.decay * v + end.velocityGain * net;
  }
  assert.ok(Math.abs(difference + x + eta * v + initialX + eta * initialV) < tolerance);
  return {
    wall, previousPositionLimit: positionLimit, previousSpeedLimit: speedLimit,
    restAction, inwardSpeed, eta, criticalSupport,
  };
}

/** Independently verify every vertex with exact hold extrema and disturbance support. */
function verifyPolygon(model, solution) {
  const { damping, period, disturbance, actuator } = model;
  const end = hold(damping, period);
  const {
    speed, nearCorner, positionLimit, slope, stripLimit, startWeight, endWeight, overshoot, width,
  } = solution;
  const right = [[nearCorner, speed], [positionLimit, -overshoot], [positionLimit, -speed]];
  const vertices = [...right, ...right.map(([x, v]) => [-x, -v])];
  const normals = [[1, 0, positionLimit], [0, 1, speed], [1, slope, stripLimit]];

  for (const [position, velocity] of vertices) {
    const action = -((position + startWeight * velocity) / (endWeight + slope)
      + end.decay * velocity) / end.velocityGain;
    assert.ok(Math.abs(action) <= actuator + tolerance);

    const nextPosition = position + end.velocityGain * velocity + end.positionGain * action;
    const nextVelocity = end.decay * velocity + end.velocityGain * action;
    for (const [nx, nv, bound] of normals) {
      const support = disturbance * disturbanceSupport(damping, period, nx, nv);
      assert.ok(Math.abs(nx * nextPosition + nv * nextVelocity) + support <= bound + tolerance);
    }

    const peak = position + positionPeak(damping, period, velocity, action + disturbance);
    const negativePeak = -position + positionPeak(damping, period, -velocity, -action + disturbance);
    assert.ok(Math.max(peak, negativePeak) <= width / 2 + tolerance);
  }
  if (overshoot > 1e-7) {
    return verifyCriticalKernel(model, {
      width, overshoot, positionLimit, speedLimit: speed, firstPosition: nearCorner,
      turnSpeed: speed, edges: [{ slope: 0, bound: positionLimit }, { slope, bound: stripLimit }],
      holds: 1,
    });
  }
}

/** Intersect an ordered convex polygon with one closed half-space. */
function clip(polygon, nx, nv, bound) {
  const norm = Math.hypot(nx, nv);
  if (norm < 1e-14) return bound < -tolerance ? [] : polygon;
  const next = [];
  for (let index = 0; index < polygon.length; index++) {
    const from = polygon[index];
    const to = polygon[(index + 1) % polygon.length];
    const fromGap = (nx * from[0] + nv * from[1] - bound) / norm - tolerance;
    const toGap = (nx * to[0] + nv * to[1] - bound) / norm - tolerance;
    if (fromGap <= 0) next.push(from);
    if ((fromGap <= 0) !== (toGap <= 0)) {
      const fraction = fromGap / (fromGap - toGap);
      next.push([from[0] + fraction * (to[0] - from[0]), from[1] + fraction * (to[1] - from[1])]);
    }
  }
  if (next.length <= 1) return next;
  return next.filter((point, index) => {
    const previous = next[(index + next.length - 1) % next.length];
    return Math.hypot(point[0] - previous[0], point[1] - previous[1]) > 1e-12;
  });
}

/** Convert one affine state-action inequality into an upper or lower input bound. */
function addInputBound(bounds, nx, nv, coefficient, value) {
  if (Math.abs(coefficient) <= 1e-14) {
    bounds.direct.push([nx, nv, value]);
    return;
  }
  const side = coefficient > 0 ? bounds.upper : bounds.lower;
  side.push([-nx / coefficient, -nv / coefficient, value / coefficient]);
}

/**
 * Iterate a finite-horizon outer approximation. Terminal disturbance support is
 * exact. Intersample wall constraints are relaxed to finitely many checkpoint times.
 */
function outerPredecessor(model, width, horizon, timeSteps) {
  const { damping, period, disturbance, actuator } = model;
  const end = hold(damping, period);
  const wall = width / 2;
  // Infinite viability implies this velocity bound from the first sampled endpoint.
  const limit = (width + end.positionGain * (actuator + disturbance)) / end.velocityGain;
  let polygon = [[-wall, -limit], [wall, -limit], [wall, limit], [-wall, limit]];
  const checkpoints = Array.from({ length: timeSteps }, (_, index) => hold(
    damping, period * (index + 1) / timeSteps,
  ));

  for (let step = 1; step <= horizon; step++) {
    const bounds = { direct: [], lower: [[0, 0, -actuator]], upper: [[0, 0, actuator]] };
    for (const { velocityGain, positionGain } of checkpoints) {
      const wallWithMargin = wall - disturbance * positionGain;
      addInputBound(bounds, 1, velocityGain, positionGain, wallWithMargin);
      addInputBound(bounds, -1, -velocityGain, -positionGain, wallWithMargin);
    }

    for (let index = 0; index < polygon.length; index++) {
      const [x, v] = polygon[index];
      const [nextX, nextV] = polygon[(index + 1) % polygon.length];
      const nx = nextV - v;
      const nv = x - nextX;
      const norm = Math.hypot(nx, nv);
      if (norm <= 1e-12) continue;
      const support = disturbance * disturbanceSupport(damping, period, nx / norm, nv / norm);
      addInputBound(
        bounds,
        nx / norm,
        (nx * end.velocityGain + nv * end.decay) / norm,
        (nx * end.positionGain + nv * end.velocityGain) / norm,
        (nx * x + nv * v) / norm - support,
      );
    }

    // Eliminate u by requiring every lower bound to lie below every upper bound.
    for (const [nx, nv, bound] of bounds.direct) polygon = clip(polygon, nx, nv, bound);
    for (const [lx, lv, lower] of bounds.lower) {
      for (const [ux, uv, upper] of bounds.upper) {
        polygon = clip(polygon, lx - ux, lv - uv, upper - lower);
        if (polygon.length < 3) return { horizon: step, vertices: polygon.length };
      }
    }
  }
  return { horizon, vertices: polygon.length };
}

/** Audit the formula in both capacity-limited and unconstrained subregions. */
function verifyParametricCases() {
  let cases = 0;
  for (const scale of [0.05, 0.3, 1, 2, 3, 5, 10]) {
    for (const period of [0.25, 1, 2]) {
      for (const disturbance of [0.4, 1, 2]) {
        for (const extra of [0, 0.002, 0.1, 0.75, 3]) {
          const model = {
            damping: scale / period,
            period,
            disturbance,
            actuator: disturbance * (1 + 2 * Math.exp(-scale) + extra),
          };
          const solution = solve(model);
          if (extra === 0) assert.ok(Math.abs(solution.width - solution.oldWidth) < tolerance);
          else assert.ok(solution.width < solution.oldWidth);
          verifyPolygon(model, solution);
          cases++;
        }
      }
    }
  }
  return cases;
}

/** Match the multi-hold lower bound with the polygon through the periodic extremes. */
function solveMultiHold(model) {
  const { damping, period, disturbance, actuator } = model;
  const { decay, velocityGain, positionGain } = hold(damping, period);
  const margin = actuator - disturbance;
  const endWeight = positionGain / velocityGain;
  const startWeight = period - endWeight;
  const reversal = 2 * disturbance * velocityGain;
  const positionJump = 2 * disturbance * positionGain;

  // Determine the stopping index and derivative from the base reversal speed.
  let brakeSpeed = decay * reversal - margin * velocityGain;
  let holds = 1;
  let derivative = startWeight;
  let distance = startWeight * reversal;
  let finalBaseSpeed = reversal;
  // Use the same zero tolerance on both sides of a braking-index transition.
  while (brakeSpeed > tolerance) {
    derivative += period * decay ** holds;
    distance += period * brakeSpeed;
    finalBaseSpeed = brakeSpeed;
    brakeSpeed = decay * brakeSpeed - margin * velocityGain;
    holds++;
  }
  if (holds === 1 || derivative >= endWeight || -brakeSpeed <= tolerance) return undefined;

  const overshootBound = -brakeSpeed / (1 + decay ** holds);
  const oldWidth = positionJump + distance;
  const finalVelocityGain = decay ** (holds - 1);

  // Solve in turn time. Each derivative evaluation uses one hold, regardless of the braking index.
  let lowTime = period / 2;
  let highTime = period;
  for (let step = 0; step < 60; step++) {
    const middle = (lowTime + highTime) / 2;
    const turn = hold(damping, middle);
    const G = turn.positionGain / velocityGain;
    const H = turn.velocityGain - decay * G;
    const slope = derivative - endWeight
      + 2 * (finalVelocityGain * (H - startWeight) + endWeight - G);
    if (slope > 0) lowTime = middle;
    else highTime = middle;
  }
  const freeTurn = hold(damping, (lowTime + highTime) / 2);
  const turnRatio = (freeTurn.decay - decay) / (1 - freeTurn.decay);
  const freeOvershoot = turnRatio * finalBaseSpeed / (1 - turnRatio * finalVelocityGain);
  const overshoot = Math.min(overshootBound, freeOvershoot);
  const finalSpeed = finalBaseSpeed + finalVelocityGain * overshoot;
  const finalNet = -(decay * finalSpeed + overshoot) / velocityGain;
  const peakTail = positionPeak(damping, period, finalSpeed, finalNet)
    - startWeight * finalSpeed + endWeight * overshoot;
  const width = oldWidth + (derivative - endWeight) * overshoot + 2 * peakTail;
  const speedLimit = reversal + overshoot;
  const positionLimit = width / 2 - peakTail;
  const firstPosition = positionJump - positionLimit;

  // Follow the orbit under the disturbance that impedes braking.
  const vertices = [];
  let position = firstPosition;
  let speed = speedLimit;
  for (let step = 0; step < holds; step++) {
    const next = step < holds - 1 ? decay * speed - margin * velocityGain : -overshoot;
    const action = (next - decay * speed) / velocityGain - disturbance;
    vertices.push({ position, speed, action });
    position += startWeight * speed + endWeight * next;
    speed = next;
  }
  assert.ok(Math.abs(position - positionLimit) < tolerance);
  vertices.push({ position: positionLimit, speed: -overshoot });
  vertices.push({ position: positionLimit, speed: -speedLimit });

  // Extract the affine constraints from the right-hand chain in decreasing speed.
  const edges = vertices.slice(1).map((to, index) => {
    const from = vertices[index];
    const slope = (to.position - from.position) / (from.speed - to.speed);
    return { slope, bound: from.position + slope * from.speed };
  });
  for (let index = 1; index < edges.length; index++) {
    assert.ok(edges[index - 1].slope >= edges[index].slope - tolerance);
  }
  assert.ok(edges.at(-1).slope >= -tolerance);

  for (const vertex of vertices.slice(-2)) {
    // Solve for the +D successor at the right-hand boundary by bisection.
    let lower = 0;
    let upper = reversal;
    for (let iteration = 0; iteration < 55; iteration++) {
      const next = (lower + upper) / 2;
      const nextPosition = positionLimit + startWeight * vertex.speed + endWeight * next;
      if (edges.every(({ slope, bound }) => nextPosition + slope * next <= bound)) lower = next;
      else upper = next;
    }
    vertex.action = (lower - decay * vertex.speed) / velocityGain - disturbance;
  }

  // By reflection it suffices to check both signs of the bounds at the right vertices.
  for (const vertex of vertices) {
    const { position: x, speed: v, action } = vertex;
    assert.ok(Math.abs(action) <= actuator + tolerance);
    const nextPosition = x + velocityGain * v + positionGain * action;
    const nextSpeed = decay * v + velocityGain * action;
    assert.ok(Math.abs(nextSpeed) + disturbance * velocityGain <= speedLimit + tolerance);
    for (const { slope, bound } of edges) {
      const support = disturbance * disturbanceSupport(damping, period, 1, slope);
      assert.ok(Math.abs(nextPosition + slope * nextSpeed) + support <= bound + tolerance);
    }
    const peak = x + positionPeak(damping, period, v, action + disturbance);
    const negativePeak = -x + positionPeak(damping, period, -v, -action + disturbance);
    assert.ok(Math.max(peak, negativePeak) <= width / 2 + tolerance);
  }
  assert.ok(width < oldWidth);
  const critical = overshoot > 1e-7 ? verifyCriticalKernel(model, {
    width, overshoot, positionLimit, speedLimit, firstPosition,
    turnSpeed: vertices[holds - 1].speed, edges, holds,
  }) : undefined;
  return { holds, overshoot, oldWidth, width, critical };
}

/** Exercise the saturation polygon over many damping levels and braking indices. */
function verifyMultiHoldCases() {
  const holdCounts = new Set();
  let cases = 0;
  for (const scale of [0.15, 0.5, 1, 1.5, 2, 3, 5, 8]) {
    for (const period of [0.25, 1, 2]) {
      for (const disturbance of [0.4, 2]) {
        for (const factor of [0.00001, 0.001, 0.01, 0.08, 0.25, 0.5, 0.75, 0.97, 0.999]) {
          const model = {
            damping: scale / period,
            period,
            disturbance,
            actuator: disturbance * (1 + 2 * factor * Math.exp(-scale)),
          };
          const solution = solveMultiHold(model);
          if (!solution) continue;
          holdCounts.add(solution.holds);
          cases++;
        }
      }
    }
  }

  // This case has a longer braking index outside the actual reversal sequence.
  const damping = 2;
  const { decay, velocityGain } = hold(damping, 1);
  const lower = 2 * decay ** 2 / (1 + decay);
  const upper = 2 * decay ** 2 / (1 + decay - decay ** 2);
  const margin = (lower + upper) / 2;
  const switchCase = solveMultiHold({ damping, period: 1, disturbance: 1, actuator: 1 + margin });
  const fromCap = 2 * velocityGain + margin * velocityGain;
  assert.ok(decay ** 2 * fromCap - margin * velocityGain * (1 + decay) > 0);
  assert.equal(switchCase.holds, 2);
  return { cases: cases + 1, holdCounts: Array.from(holdCounts).sort((a, b) => a - b) };
}

/** Compute the endpoints of the proven wall-velocity parameter interval. */
function wallActuatorInterval({ damping, period, disturbance }) {
  const { decay, velocityGain, positionGain } = hold(damping, period);
  const startWeight = period - positionGain / velocityGain;
  const freeStart = 2 * disturbance * decay;
  const atMargin = margin => solve({ damping, period, disturbance, actuator: disturbance + margin });
  const base = atMargin(freeStart);
  const freeOvershoot = base.unconstrained;
  const freeMargin = (decay * (2 * disturbance * velocityGain + freeOvershoot)
    + freeOvershoot) / velocityGain;
  const plateauWidth = atMargin(freeMargin).width;
  const entry = increasingZero(
    margin => startWeight * margin * velocityGain / decay - atMargin(margin).width,
    freeStart, freeMargin + base.oldWidth * decay / (startWeight * velocityGain),
  );
  const exitDifference = margin => brakingDistance(
    damping, margin, (margin * velocityGain - freeOvershoot) / decay,
  ) - plateauWidth;
  let exitUpper = 2 * Math.max(freeMargin, entry);
  while (exitDifference(exitUpper) < 0) exitUpper *= 2;
  const exit = increasingZero(exitDifference, freeMargin, exitUpper);
  assert.ok(entry < exit);
  return { lower: disturbance + entry, upper: disturbance + exit };
}

/** Verify the wall optimum and a transverse position using the braking distance inverse. */
function wallSpeedExample(model, position, allowExpansion = false) {
  const solution = solve(model);
  const critical = verifyPolygon(model, solution);
  const end = hold(model.damping, model.period);
  const margin = model.actuator - model.disturbance;
  const x = position ?? critical.wall;
  const speed = increasingZero(
    value => brakingDistance(model.damping, margin, value) - critical.wall - x,
    0, margin * end.velocityGain / end.decay,
  );
  const geometry = { wall: critical.wall, nearCorner: solution.nearCorner, speedLimit: solution.speed };
  const returnSpeed = allowExpansion ? critical.inwardSpeed : solution.speed;
  return { x, ...verifyBrakingArc(model, geometry, x, speed, returnSpeed) };
}

/** Stress the nonempty parameter interval across different damping regimes. */
function verifyWallSpeedIntervals() {
  const scales = [0.05, 0.3, 1, 2, 3, 5, 8, 10];
  for (const damping of scales) {
    const model = { damping, period: 1, disturbance: 1 };
    const { lower, upper } = wallActuatorInterval(model);
    wallSpeedExample({ ...model, actuator: (lower + upper) / 2 });
  }
  return scales.length;
}

/** Run the independent regression checks when invoked as a script. */
function main() {
  const model = { damping: 2, period: 1, disturbance: 1, actuator: 2.5 };
  const solution = solve(model);
  assert.ok(Math.abs(solution.width - 0.8562851067008731) < 1e-10);
  const oneHoldCritical = verifyPolygon(model, solution);
  // Bound the fastest inward wall start by combining the sharp support with the opposite disturbance.
  const wallBoundTime = 0.9241;
  const atWallBound = hold(model.damping, wallBoundTime);
  const atSample = hold(model.damping, model.period);
  const supportInput = atSample.positionGain + oneHoldCritical.eta * atSample.velocityGain;
  const supportVelocity = atSample.velocityGain + oneHoldCritical.eta * atSample.decay;
  const wallSpeedUpper = (2 * oneHoldCritical.wall + atWallBound.positionGain
    * ((oneHoldCritical.criticalSupport - oneHoldCritical.wall) / supportInput - 2 * model.disturbance))
    / (atWallBound.velocityGain - atWallBound.positionGain * supportVelocity / supportInput);
  assert.ok(oneHoldCritical.inwardSpeed >= 2.59377 && wallSpeedUpper <= 2.61678);
  assert.ok(oneHoldCritical.inwardSpeed < wallSpeedUpper);
  const wallInterval = wallActuatorInterval(model);
  assert.ok(Math.abs(wallInterval.lower - 1.780382011439315) < tolerance);
  assert.ok(Math.abs(wallInterval.upper - 1.9557003564913924) < tolerance);
  const certifiedModel = { ...model, actuator: 1.85 };
  const exactWallSpeed = wallSpeedExample(certifiedModel);
  const exactInteriorSpeed = wallSpeedExample(certifiedModel, 0.36);
  const exactExpandedSpeed = wallSpeedExample({ ...model, actuator: 1.97 }, undefined, true);
  assert.ok(Math.abs(exactWallSpeed.speed - 2.537841545717905) < tolerance);
  assert.ok(Math.abs(exactInteriorSpeed.speed - 2.3779841687623824) < tolerance);
  const outerBelowWidth = 0.85615;
  const outerAboveWidth = 0.85630;
  const outerBelow = outerPredecessor(model, outerBelowWidth, 240, 64);
  const outerAbove = outerPredecessor(model, outerAboveWidth, 96, 64);
  assert.equal(outerBelow.vertices, 0);
  assert.ok(outerAbove.vertices >= 3);
  const twoHoldModel = { ...model, actuator: 1.1 };
  const twoHoldExample = solveMultiHold(twoHoldModel);
  assert.equal(twoHoldExample.holds, 2);
  assert.ok(Math.abs(twoHoldExample.width - 0.9382504869048752) < tolerance);
  const twoHoldBelowWidth = 0.93810;
  const twoHoldAboveWidth = 0.93830;
  const twoHoldBelow = outerPredecessor(twoHoldModel, twoHoldBelowWidth, 240, 64);
  const twoHoldAbove = outerPredecessor(twoHoldModel, twoHoldAboveWidth, 48, 64);
  assert.equal(twoHoldBelow.vertices, 0);
  assert.ok(twoHoldAbove.vertices >= 3);

  console.log(JSON.stringify({
    verifiedOneHoldCases: verifyParametricCases(),
    verifiedMultiHold: verifyMultiHoldCases(),
    wallSpeed: {
      verifiedIntervals: verifyWallSpeedIntervals(),
      actuatorInterval: wallInterval,
      exactWallSpeed,
      exactInteriorSpeed,
      exactExpandedSpeed,
    },
    example: {
      ...model,
      oldWidth: solution.oldWidth,
      exactWidth: solution.width,
      overshoot: solution.overshoot,
      actualActuator: solution.actualActuator,
      critical: oneHoldCritical,
      wallSpeedUpper,
    },
    outerComparison: {
      timeSteps: 64,
      below: { width: outerBelowWidth, ...outerBelow },
      above: { width: outerAboveWidth, ...outerAbove },
    },
    twoHoldExample: {
      ...twoHoldExample,
      below: { width: twoHoldBelowWidth, ...twoHoldBelow },
      above: { width: twoHoldAboveWidth, ...twoHoldAbove },
    },
  }, null, 2));
}

export { hold, positionPeak, solve as solveOneHold, solveMultiHold, wallSpeedExample, verifyPolygon };

if (process.argv[1] && pathToFileURL(process.argv[1]).href === import.meta.url) main();
