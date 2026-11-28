# Exact travel limits and critical safety kernels

The model has state $(p,v)$, velocity dynamics $\dot v=-\gamma v+u+w$, fixed sample period $h$, zero-order-held control, and a position interval enforced throughout each sample. The controller bound is $U$ and the measurable matched disturbance bound is $D$, with $0<D<U$.

The manuscript derives the exact critical travel width. In the undamped case it is a piecewise closed form. For positive damping it reduces to a scalar minimization determined by a finite braking and reversal cycle. At critical width, affine pullbacks and the requirement of a shared action for the two extreme disturbance branches characterize the maximal safe set.

At critical width with positive reversal amplitude, the reversal cycle exposes a unique support point in the specified supporting direction. The two return-map eigenvalues determine the logarithmic depth of fixed-seed certificates. A curved portion of the true boundary gives a matching lower bound on the number of segments in a piecewise-linear certificate. Above critical travel, the free last hold, zero-multiplier saturation, and positive-multiplier saturation have different sensitivity orders.

This snapshot adds the following reproduction commands. The finite outputs illustrate the analysis and record the script-specific accuracy bounds.

```powershell
node scripts/affine-word-kernel.mjs
node scripts/capture-extensions.mjs
node scripts/wall-speed-extremum.mjs
node scripts/quantitative-screening.mjs
node scripts/bounded-outer-oracle.mjs
```

The retained manuscript and its rendered PDF are represented by this release's [research commitment](research-commitment.sha256). The research remains subject to external proof review.
