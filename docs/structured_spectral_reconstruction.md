# Construction-informed spectral reconstruction

This opt-in backend accepts an ordered raw response graph, a justified basis-map
certificate, and an exposed coefficient table. It does not derive geometric
coefficients analytically. Existing discovery and physical-observable defaults
are unchanged. The older weighted-recurrence backend remains experimental.

`SpectralGraph` declares resolvents, vertices, ordered products and sums, traces,
adjoints, energy derivatives and an explicitly justified zero-temperature
evaluation. It supports simple resolvent derivatives and rejects thermal
integrals and occupation nodes. It is not a parser for arbitrary Python.

`compile_spectral_factors(raw_graph, basis_map)` accepts no target array or data
loader. It expands operator words for band-index bookkeeping, keeps vertex
ordering, and takes conservative LCM bounds. Conjugate pole counts become real
squared-modulus factors. A separate affine certificate accounts for any poles
introduced by the coefficient map; raw poles alone are insufficient.

`denominator_schedule` enumerates the complete divisor family before target
access. An oversized family is rejected. The current bounded fitter accepts two
raw variables. For a fixed denominator it fits a directly evaluated total-degree
Chebyshev numerator by SVD least squares. Coordinate scaling, row weights,
coefficient scale and column RMS scaling all use TRAIN data only. Evaluation
preserves the factored denominator and floating-point numerator coefficients.

`fit_factored` reports full-parameter rank and condition, and rejects deficient
designs. `raw_expression` converts a selected fitted numerator to raw variables;
the caller must test this separate representation before using it. There is no
rounding or recognition of unknown constants. Synthetic tests are in
`tests/test_spectral_ir.py` and `tests/test_factored_reconstruction.py`; the
accounted task adapter runs them sequentially and stops at the first failure.

To adapt another response, supply its raw graph, variables, settings, domain,
basis-map certificate and coefficient data with explicit exposure roles. The
compiler can decline unsupported graphs or unproved coefficient inheritance.
AAA, finite-field methods, nontrivial energy integration and exact physical
identity proofs are future work, not implemented capabilities.

The T007S return report records which implementation paths were actually
executed. A successful fit on previously exposed data is not prospective
validation, and numerical controls do not prove a physical identity.
