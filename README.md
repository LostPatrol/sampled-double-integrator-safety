# Robust Safety of Sampled Double Integrators

Research by LostPatrol. This release contains a research overview and reproducible checks.

This project studies robust safety for a one-dimensional double integrator with optional linear damping. Position must stay between two walls throughout every sampling interval. The controller reads position and velocity at fixed times and holds a bounded input between samples. The disturbance is any bounded measurable signal entering the acceleration channel.

## Results represented here

- In the undamped model, the largest sampling period that preserves the entire continuous-time safe set is $h_* = \sqrt{L(U-D)/(U(U+D))}$. Here $L$ is the travel width, $U$ is the input bound, and $D$ is the disturbance bound, with $0<D<U$. A second, generally larger threshold determines whether any robustly safe initial state exists.
- The damped analysis characterizes the minimum travel needed for nonempty safety at a fixed sampling period. At that width, the research derives a maximal safe-set representation and finite inner and outer certificates for the speed boundary.
- The scripts cover undamped integer checks, damped constructions, and selected outward-rounded speed bounds. The analytic derivations and the near-critical sensitivity analysis are covered by the research commitment below.

## Reproduce the checks

The expanded snapshot includes a [research synopsis](RESULTS.md) and five additional reproduction scripts covering the affine-word outer bounds, local capture, wall speed, and quantitative certificates.

Use Node.js 24. The scripts depend only on built-in modules.

```powershell
node scripts/verify.mjs
node scripts/damped-threshold.mjs
node scripts/global-capture-certificates.mjs --auto --actuator=1.35 --epsilon=0.002
```

The first command checks the undamped width formula on an integer grid and audits damped cases numerically. The second performs floating-point cross-checks. The last command computes an outward-rounded certificate in normalized units with sampling period and disturbance bound set to one. It reached `tolerance-met` with a gap of about 0.00189009 in the release check.

## Cite this research artifact

Use the versioned GitHub release and [CITATION.cff](CITATION.cff) to identify the exact snapshot. The released files are available under the [MIT License](LICENSE).

## Research commitment

[`research-commitment.sha256`](research-commitment.sha256) contains the SHA-256 digest of a retained private manifest for selected research documents. The manifest records each original file's SHA-256 and relative path, with two spaces as the delimiter and one LF-terminated entry per line. It is encoded in UTF-8 without a byte-order mark. To verify a later disclosure, hash the supplied manifest and compare it to this release, then hash each supplied file and compare it to its manifest entry. A match links the supplied bytes to the digest published with this snapshot. Authorship, validity of proofs and scientific priority require additional evidence.
