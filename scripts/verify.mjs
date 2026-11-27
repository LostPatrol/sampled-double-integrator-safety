// Numerically audit the boundary policies and check the undamped width formula exactly.
import assert from "node:assert/strict";

/** Use a doubled integer position scale to check every test without rounding. */
function verifyUndamped() {
  let widthChecks = 0;
  let endpointChecks = 0;
  let peakChecks = 0;
  // Set h=D=1 and sample actuator margins on rational grids.
  for (let denominator = 1; denominator <= 30; denominator++) {
    for (let numerator = 1; numerator <= 4 * denominator; numerator++) {
      const scale = 2 * denominator;
      const step = 2 * numerator;
      const reversal = 2 * scale;
      const remainder = reversal % step;

      /** Return F at the scaled speed, in units of 1/(2*scale). */
      function stoppingDistance(speed) {
        let distance = speed;
        for (let cutoff = step; cutoff < speed; cutoff += step) {
          distance += 2 * (speed - cutoff);
        }
        return distance;
      }

      assert.equal(
        stoppingDistance(reversal) * step,
        reversal ** 2 + remainder * (step - remainder),
        "undamped closed-form critical width",
      );
      widthChecks++;

      for (const slack of [0, 1, scale, 4 * scale]) {
        const width = 2 * scale + stoppingDistance(reversal) + slack;
        for (let speed = 0; stoppingDistance(speed) <= width; speed++) {
          const position = width - stoppingDistance(speed);
          const alignedSpeed = Math.max(speed - step, 0);
          for (const nextSpeed of [alignedSpeed, alignedSpeed - reversal]) {
            const acceleration = nextSpeed - speed;
            const nextPosition = position + 2 * speed + acceleration;
            assert.ok(nextPosition >= stoppingDistance(Math.max(0, -nextSpeed)));
            assert.ok(nextPosition <= width - stoppingDistance(Math.max(0, nextSpeed)));
            endpointChecks++;

            // At a strict interior stop the maximum is rational, so cross-multiply.
            if (acceleration < -speed && speed > 0) {
              assert.ok(position * (-acceleration) + speed ** 2 <= width * (-acceleration));
              peakChecks++;
            }
          }
        }
      }
    }
  }
  return { widthChecks, endpointChecks, peakChecks };
}

/** Return the hold coefficients for a viscously damped axis. */
function holdCoefficients(damping, duration) {
  const decay = Math.exp(-damping * duration);
  const velocityGain = -Math.expm1(-damping * duration) / damping;
  const positionGain = (duration - velocityGain) / damping;
  return { decay, velocityGain, positionGain };
}

/** Bracket the inverse of a strictly increasing stopping distance. */
function maxBoundarySpeed(distance, width, speedBound) {
  let lower = 0;
  let upper = speedBound;
  for (let step = 0; step < 55; step++) {
    const middle = (lower + upper) / 2;
    if (distance(middle) <= width) {
      lower = middle;
    } else {
      upper = middle;
    }
  }
  return lower;
}

/** Check damped boundary successors and exact first-hold extrema, with h=D=1. */
function verifyDamped() {
  const tolerance = 1e-8;
  let endpointChecks = 0;
  let peakChecks = 0;
  let preservationChecks = 0;
  let reversalChecks = 0;

  for (const damping of [0.00001, 0.01, 0.3, 1, 2, 5, 12]) {
    const { decay, velocityGain, positionGain } = holdCoefficients(damping, 1);
    const endWeight = positionGain / velocityGain;
    const startWeight = 1 - endWeight;
    const reversal = 2 * velocityGain;

    for (const margin of [0.025, 0.11, 0.29, 0.9, 1.4, 1.99, 2, 3, 5]) {
      /** Evaluate the finite positive part of the damped stopping sum. */
      function stoppingDistance(speed) {
        if (speed <= 0) return 0;
        let distance = startWeight * speed;
        for (let next = decay * speed - margin * velocityGain; next > 0;) {
          distance += next;
          next = decay * next - margin * velocityGain;
        }
        return distance;
      }

      /** Evaluate continuous braking distance with a stable near-zero expansion. */
      function continuousDistance(speed) {
        if (speed <= 0) return 0;
        const ratio = damping * speed / margin;
        const difference = ratio < 1e-3
          ? ratio ** 2 * (1 / 2 - ratio / 3 + ratio ** 2 / 4 - ratio ** 3 / 5)
          : ratio - Math.log1p(ratio);
        return margin * difference / damping ** 2;
      }

      const criticalWidth = 2 * positionGain + stoppingDistance(reversal);
      for (const slack of [0, 0.001, 0.1, 1]) {
        const width = criticalWidth + slack;
        const maxSpeed = maxBoundarySpeed(stoppingDistance, width, width / startWeight);
        for (let index = 0; index <= 200; index++) {
          const speed = maxSpeed * index / 200;
          const position = width - stoppingDistance(speed);
          const alignedSpeed = Math.max(0, decay * speed - margin * velocityGain);
          for (const nextSpeed of [alignedSpeed, alignedSpeed - reversal]) {
            const nextPosition = position + startWeight * speed + endWeight * nextSpeed;
            assert.ok(nextPosition >= stoppingDistance(-nextSpeed) - tolerance);
            assert.ok(nextPosition <= width - stoppingDistance(nextSpeed) + tolerance);
            endpointChecks++;

            if (speed > 0 && nextSpeed < 0) {
              const net = (nextSpeed - decay * speed) / velocityGain;
              const stop = Math.log1p(-damping * speed / net) / damping;
              const peak = holdCoefficients(damping, stop);
              const peakPosition = position + peak.velocityGain * speed + peak.positionGain * net;
              assert.ok(peakPosition <= width + tolerance);
              peakChecks++;
            }
          }
        }
      }

      const strongBrake = margin + 2;
      const preserveWidth = strongBrake * positionGain
        + continuousDistance(strongBrake * velocityGain);
      const upperSpeed = Math.sqrt(2 * margin * preserveWidth) + damping * preserveWidth;
      const continuousMax = maxBoundarySpeed(continuousDistance, preserveWidth, upperSpeed);
      for (let index = 0; index <= 50; index++) {
        const speed = continuousMax * index / 50;
        const position = preserveWidth - continuousDistance(speed);
        for (const duration of [0, 0.1, 0.5, 0.9, 1]) {
          const hold = holdCoefficients(damping, duration);
          for (const net of [-margin, -strongBrake]) {
            const nextSpeed = hold.decay * speed + hold.velocityGain * net;
            const nextPosition = position + hold.velocityGain * speed + hold.positionGain * net;
            assert.ok(nextPosition >= continuousDistance(-nextSpeed) - tolerance);
            assert.ok(nextPosition <= preserveWidth - continuousDistance(nextSpeed) + tolerance);
            preservationChecks++;
          }
        }
      }

      // Launch from zero with three admissible braking magnitudes to check the tail bound.
      for (const fraction of [0.25, 0.5, 1]) {
        const netBrake = margin * fraction;
        const endSpeed = velocityGain * netBrake;
        const ratio = damping * endSpeed / margin;
        const difference = ratio < 1e-3
          ? ratio ** 2 * (1 / 2 + ratio / 3 + ratio ** 2 / 4 + ratio ** 3 / 5)
          : -Math.log1p(-ratio) - ratio;
        const tail = margin * difference / damping ** 2;
        assert.ok(positionGain * netBrake >= tail - tolerance);
        assert.ok(tail >= endSpeed ** 2 / (2 * margin) - tolerance);
        reversalChecks++;
      }
    }
  }

  return { endpointChecks, peakChecks, preservationChecks, reversalChecks };
}

// Report coverage counts so later changes can be reproduced from the command line.
console.log(JSON.stringify({ undamped: verifyUndamped(), damped: verifyDamped() }, null, 2));
