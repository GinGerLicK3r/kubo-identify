# Online review — MITS_DC_T003

## Decision

`MITS_DC_T003` did **not** establish smooth functional recovery. The implementation is numerically healthy, but the fixed model class failed the validation gate by a very large margin.

Best all-channel smoothness fit:

\[
R_{\rm val,aggregate}=3.35783925583
\]

or 335.7839%.

Worst M4 block:

\[
R=7.23747948364
\]

or 723.7479%.

No final model was frozen. M7/M8 response/features were never evaluated and remain valid reserved tests.

## What passed

- raw matrix Kubo labels;
- spectral-projector/interband/analytic metric agreement (~1e-15);
- gauge checks;
- deterministic spline and group-sparse solver tests;
- synthetic smooth-function recovery;
- KKT residuals;
- cache/provenance rules;
- reserved-test gate.

All 147 manifested return files were independently hash-checked with zero mismatches.

Archive SHA-256:

`b9716d961e1bf91d7570c20fcabf5be069009e11b70d92679fb914a2c588f49e`

## Main diagnosis

The failure is not evidence that a smooth coefficient representation is wrong.

At fixed \(T,\Gamma\), the exact two-band DC Kubo decomposition is indeed representable by coefficient functions of the two band energies relative to the chemical potential. The problem is the numerical parameterization used in T003:

\[
(\bar\xi,\Delta),\qquad
\bar\xi=\frac{E_++E_-}{2}-\mu.
\]

The physical spectral features sharpen when either individual band energy approaches the Fermi level,

\[
\xi_+ = E_+-\mu = \bar\xi+\Delta/2 \approx 0,
\qquad
\xi_- = E_--\mu = \bar\xi-\Delta/2 \approx 0.
\]

These are diagonal ridges in the \((\bar\xi,\Delta)\) plane. A uniform 16 x 10 tensor-product spline is poorly aligned with them.

A post-hoc online diagnostic, performed only after the failed local result and using the already-known exact coefficient functions as an oracle, confirms this. The exact decomposition reproduces the saved M4 Kubo labels at about \(10^{-15}\) relative error, while fitting those exact coefficient functions with the same 16 x 10 \((\bar\xi,\Delta)\) spline basis still gives about 4.43 relative validation response error. Thus the present spline basis itself cannot resolve the required spectral structure.

A second issue remains: response-only fitting on M1-M3 does not deliberately decorrelate the structural channels. A flexible function learner can therefore fit non-identifiable coefficient surfaces even if its response error is small.

## Revision

Use coefficient tomography first.

At fixed raw spectral coordinates \((\xi_+,\xi_-)\), generate several independent local two-band Hamiltonian/current jets with the same two energies but different diagonal velocities and interband geometry. From the raw Kubo labels solve directly for the numerical coefficient values multiplying

\[
v_{+,x}^2,\qquad v_{-,x}^2,\qquad g_{xx}.
\]

Only after those coefficient values are measured should the spline learn their dependence on the raw band energies.

This separates:

1. structural identifiability;
2. functional approximation;
3. global Hamiltonian generalization.

No candidate energy powers or paper-derived spectral weights are supplied.
