# T007 — Actual code and data reuse map

Verified against the supplied T006 executed snapshot. The user's live checkout may contain later work: inspect it and preserve legitimate newer state. Do not overwrite it with this snapshot.

## Existing generic modules

- `src/qgeom/discovery/rational_reconstruction.py`: total-degree monomials, bounded degree schedule, scaled linear rational reconstruction, two optional denominator reweightings, direct polynomial prediction, raw-coordinate conversion, rational-constant proposals, exact cancellation of fitted ASTs.
- `src/qgeom/discovery/expression_trees.py`: generic arithmetic AST, evaluation/serialization and bounded tree search. Reuse AST, but no new expensive tree-search campaign in T007.
- `src/qgeom/discovery/symbolic.py`: `SymbolicCandidate`, `SymbolicExpressionSearch`; current defaults include a rectangular pole-screen mesh and conversion of each candidate. T007 needs domain-aware probes and delayed simplification, not a replacement solver.
- `src/qgeom/validation/symbolic_validation.py`: coefficient metrics, pole screens and frontier helpers. Preserve the distinction between a sampled screen and a proof.
- `src/qgeom/validation/freeze.py`, `provenance.py`: immutable content-hashed records.
- `src/qgeom/core/affine.py`: structural affine scaling; do not alter.
- `src/qgeom/benchmarks/ulrich_nlhe/spectral_table_run.py`: T006 measurement adapter. Do not invoke `prepare`, `measure`, `fit` or `raw` in this data-only task.

The frozen source files contain an old `UnimplementedSymbolicDistiller` alongside an implemented rational engine. Do not mistake the placeholder interface for absence of the actual tested backend.

## Data files

T006 outbox root:
- `coefficient_table.csv`: 128 rows, 11 beta columns, physical units.
- `spectral_parameters.csv`: 160 parameter rows, including 32 reserved parameter-only rows.
- `T006_SPECTRAL_DESIGN_FREEZE.json`: exact role and input identities.
- `base_features.npz`: primary, fine and coarse arrays, each `(64,11,2,2,2)`.
- `feature_reconstruction.json`: canonical names and structural degrees.
- `groups/000` through `groups/127`: coefficients, subset estimates, calibration-only scales, raw/Hall/Ohmic tensors and freezes.

Primary coefficient file: `groups/NNN/richardson_from_T004_coefficients.npz`. Keys: `beta (11,)`, `theta (11,)`, `subset_beta (2,11)`, `subset_theta (2,11)`, differences, `d (11,)`, `b ()`.

Raw file: `groups/NNN/calibration_raw.npz` or `validation_raw.npz`. Keys: `raw`, `hall`, `ohmic`, each `(32,2,2,2)`, plus `local_indices`. Axes: output a, inputs b,c; x=0,y=1.

For row s, let lambda=gap/3.5 and degrees=[0,0,1,1,1,1,0,1,1,2,2]. Reconstruct full candidate tensor:

```python
phi_s = base_primary * lambda ** degrees[None, :, None, None, None]
yxx_pred = phi_s[:, :, 1, 0, 0] @ beta_symbolic_s
xyy_pred = phi_s[:, :, 0, 1, 1] @ beta_symbolic_s
```

Concatenate calibration/validation raw Hall arrays in their saved indices to compare. No new Kubo evaluation is required.

A proposed thin adapter is `benchmarks/ulrich_nlhe/symbolic_coeff_run.py`; exact naming can follow the live repository. Any command mentioning it is IMPLEMENT FIRST, not a claimed existing executable.
