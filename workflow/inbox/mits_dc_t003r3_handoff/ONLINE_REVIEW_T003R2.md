# ONLINE_REVIEW_T003R2

## Decision

`MITS_DC_T003R2` successfully identified spectral-variable dependencies and passed its reserved **discrete spectral-point** coefficient test, but failed badly on the first continuous full-Hamiltonian transfer.

Selected dependencies:

\[
C_+=C_+(\xi_+),\qquad
C_-=C_-(\xi_-),\qquad
C_g=C_g(\xi_+,\xi_-).
\]

Validation errors were:

- \(C_+\): 0.1384%
- \(C_-\): 0.02843%
- \(C_g\): 0.9187%

Reserved spectral-point errors were:

- \(C_+\): 0.04776%
- \(C_-\): 0.01696%
- \(C_g\): 0.3698%

These are good.

However M7/M8 global response transfer failed:

- 9 of 10 blocks exceeded 1%;
- equal-block RMS relative L2 = 57.7075%;
- worst block = 113.1992%.

M7/M8 are now permanently exposed.

Archive SHA-256:

`cc875e91abfe0880840f5428268298c49bbc1f405d048a820ec67482993127f9`

All 130 manifested files hash-check correctly.

## Main diagnosis

The coefficient functions were validated only on the original **discrete spectral node set**. That did not test continuous interpolation or tail behavior needed by a real Bloch Hamiltonian.

Most importantly, the C_plus learner declared a domain extending to

\[
\xi_+=7.2,
\]

but all train, validation, and reserved spectral coefficient measurements ended at

\[
\xi_+=5.0.
\]

The global M7/M8 Hamiltonians reach

\[
\xi_+\simeq 7.16.
\]

So the model performed unconstrained spline extrapolation inside a nominally declared domain that was not actually covered by coefficient tomography.

Post-freeze/source-aware diagnosis confirms this is the dominant failure. For example at \(\xi_+=7.16\),

\[
C_+^{\rm exact}\approx 3.98\times10^{-6},
\]

while the frozen spline gives approximately

\[
C_+^{\rm spline}\approx -1.14\times10^{-1}.
\]

That tiny-tail extrapolation contaminates otherwise very small insulating responses.

Using the exact spectral coefficients with the same M7/M8 structures reproduces the raw matrix Kubo labels at approximately \(10^{-15}\) relative error. Therefore the structural decomposition itself is not the problem.

A post-failure diagnostic using only the exposed tomography values also shows that learning positive coefficients in log-magnitude is much better behaved in the tails than an unconstrained absolute-value cubic spline.

## Methodological lesson

A coefficient-function learner needs three separate guarantees:

1. **dependency identifiability** — already achieved;
2. **continuous spectral-domain coverage** — missing in T003R2;
3. **dynamic-range-aware interpolation** — missing in T003R2.

A declared prediction domain must never extend beyond the actually supported coefficient-training domain unless extrapolation is explicitly requested and tested.

The next revision therefore keeps the discovered dependency structure, generates continuous coefficient tomography covering the full declared domain including boundaries, and lets validation choose between ordinary and positive-log spline targets.

No paper-derived energy function is supplied.
