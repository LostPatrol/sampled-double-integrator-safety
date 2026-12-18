# Robust safety limits for sampled double integrators

A controller samples position and velocity, then holds a bounded input while disturbances act continuously. The paper finds the minimum travel needed to stay between two walls.

- [Paper PDF](manuscript/paper.pdf) and [TeX source](manuscript/paper.tex)

## Reproduce the checks

Run from the repository root with Node.js 24. The scripts use only built-in modules.

```sh
node scripts/verify.mjs
node scripts/damped-threshold.mjs
node scripts/kernel-certificates.mjs 256 4
```

The scripts check the hold dynamics, evaluate the damped threshold and construct inner and outer bounds on the critical safe set. In the last command, 256 sets the grid size and 4 sets the iteration count. This fixed grid gives 1,185 tail witnesses and a reported velocity gap of 0.000203795.

## Build the paper

Use TeX Live with pdfLaTeX.

In [manuscript](manuscript) run

```sh
pdflatex paper.tex
pdflatex paper.tex
pdflatex paper.tex
```
