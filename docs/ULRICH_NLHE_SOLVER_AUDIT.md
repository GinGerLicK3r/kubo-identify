# ULRICH_NLHE_T007R solver audit

This data-only diagnostic compares two solvers at the same TRAIN-selected
degrees as the saved T007 models. It does not infer a physical identity, change
zero classifications, assemble responses, or open reserved spectra.

The permitted numerical reference is Jeffrey M. Hokanson,
[Multivariate Rational Approximation Using a Stabilized Sanathanan–Koerner Iteration,
arXiv:2009.10803v1](https://arxiv.org/pdf/2009.10803v1), sections 1–2.
Algorithm 1.1 motivates rebuilding weighted bases, a homogeneous norm gauge,
the weight update, and selection by the smallest true sample residual.
Algorithms 2.1–2.2 motivate stored multivariate recurrences and off-sample
evaluation. The iteration need not reach a global optimum and may cycle.

Implementation mapping:

- `discovery/rational_reconstruction.py`: opt-in `retain_best=True` keeps the
  earliest minimum finite TRAIN residual. Default iteration count, normalization,
  rank cutoff, denominator reweighting, and legacy behavior are preserved.
- `discovery/stabilized_rational.py`: `weighted_basis` builds the exact requested
  total-degree space. Each parent is the earliest preceding multi-index with
  one exponent increased by one. The square recurrence matrix accumulates both
  orthogonalization passes into the current column; it does not copy a parent
  column. `evaluate_basis` multiplies the saved parent column at new coordinates.
- `fit_stabilized`: a prefix of the maximum-degree basis supplies each polynomial
  space. SVD solves the homogeneous norm-constrained system. Its expected near-null
  direction is not rejected by a full-rank requirement. Spectral gaps and multiple
  null directions remain diagnostic. Updating `weight / weighted_denominator`
  removes the previous weight correctly; an RMS rescaling changes only the gauge.
- `tests/test_stabilized_rational.py`: independent monomial-space projection,
  orthogonality, recurrence, distinct-point polynomial evaluation, serialization,
  arbitrary names and TRAIN affine checks; no extra rational fitting.
- `benchmarks/ulrich_nlhe/solver_audit_run.py`: only allowlisted measured points,
  six prescribed controls, fixed shortlist, post-selection DEVELOPMENT metrics.

Numerical policy is frozen before fitting: 20 steps, neutral initial weights,
1e-14 relative basis breakdown/denominator rejection, 1e-12 diagnostic rank
cutoff, 1e-10 basis invariant limit and pole screen. Original accuracy gates
remain 1e-8 relative L2 and 1e-6 maximum stabilized relative error. No safeguard
is changed after observing results. The pole screen uses each saved representation's
absolute term sum; its conditioning scale is basis dependent and not an analytic proof.

Monomial cross-multiplied residual uses the legacy `||P-zQ||/||z||` anchor gauge.
Stabilized residual uses `||P-zQ||/||zQ||`, with the weighted homogeneous residual
reported separately. These residuals are not interchangeable with true function error.
Iterate selection uses only true TRAIN error. No denominator factors, constant
recognition, rational rounding, symbolic factoring or response-derived features enter.

See the T007R outbox report for the actual outcome, executed commands, resource
accounting, all failures and the review boundary.
