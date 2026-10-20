# Repository, existing APIs, cache and provenance

Inspected from the actual `ULRICH_NLHE_T003_return.zip` source snapshot. Check the live local checkout first; it is the authoritative working state.

## Reuse, do not rewrite

- `src/qgeom/benchmarks/ulrich_nlhe/models.py`: `PeriodicControl`, `controls(config)`, `momentum_grid(n)`; analytic \(H\), \(\partial_i H\), \(\partial_{ij}H\).
- `src/qgeom/benchmarks/ulrich_nlhe/observable.py`: existing source-defined Kubo observable configuration; not called in T004.
- `src/qgeom/observables/nonlinear_dc.py`: accepted raw Green-function evaluator; no edits, no calls.
- `src/qgeom/observables/tensor_projection.py`: `project_quadratic_tensor` accepts a real array with trailing `(d,d,d)`; apply it to each **complete** tensor template before extracting `hall[...,1,0,0]`.
- `src/qgeom/core/bands.py`: `diagonalize_state`, `BandState` and spectral projectors.
- `src/qgeom/geometry/projectors.py`: `spectral_projector_derivative`, `quantum_metric_from_projector_derivatives`, `berry_curvature_from_projector_derivatives`, and `quantum_metric_from_interband_matrix_elements`.
- `src/qgeom/geometry/structures.py`: `StructuralChannel` registry.
- `src/qgeom/discovery/grammar.py`: `StructureGrammar`, a bounded manual registry that stacks real columns. No auto symbolic grammar is currently provided.
- `src/qgeom/discovery/tomography.py`: generic `coefficient_tomography()` takes `(spectral_points, probes, structures)` and labels `(spectral_points,probes)`, but **must not be called yet**, because fixed-energy Hall labels are not authorized in T004.
- `src/qgeom/validation/bz_convergence.py`: `SquareMesh`, periodic grid and scalar summary.
- `src/qgeom/validation/freeze.py` and `provenance.py`: existing hashes and immutable freeze utilities.

## T003 data layout

T003 returned `arrays/<model>_mu<value>_N<N>_s0.0/arrays.npz` with keys `yxx`, `xxy`, `hall`, and adjacent `result.json`. For example:

```text
arrays/U1_mu-2.9_N64_s0.0/arrays.npz
arrays/U1_mu-2.9_N96_s0.0/arrays.npz
```

All arrays are float64 square `N×N`, endpoint excluded. Four chemical-potential/model cases and two unshifted resolutions form **8 cached label datasets**. Geometry needs only **4 separate model/grid builds**, since µ does not change H.

Use repository cache by provenance when present. If not, inspect the locally saved `ULRICH_NLHE_T003_return.zip`. Verify per-file checksums, case params, gamma, mu, grid, and T003 source hash. Do not infer a path from this document alone; do not regenerate missing raw arrays.

## Permitted new modules

- `src/qgeom/geometry/tensor_primitives.py` (generic gauge-invariant rank-three tensor components, optional, only if existing primitives insufficient);
- `src/qgeom/validation/structural_identifiability.py` (generic rank, near-duplicate, nullspace diagnostics);
- `src/qgeom/validation/ibp_equivalence.py` (generic periodic divergence and product-rule checks);
- `src/qgeom/benchmarks/ulrich_nlhe/identifiability_run.py` (paper adapter, fixed candidate list and cached labels);
- `tests/test_structural_identifiability.py` and related scoped tests;
- `configs/ULRICH_NLHE_T004.json`.

If current repo layout differs, adapt import paths rather than duplicate the discovery engine. Any edit to accepted Kubo code or projector algebra requires **prior online review**, not a repair within this ticket.

## Non-use boundaries

No call to `coefficient_tomography()` or `fit_smooth_coefficients()` in this ticket, and no symbolic regression. This audit only determines **whether a future coefficient solve is identifiable** and whether integrated expressions are comparable only modulo BZ divergences.
