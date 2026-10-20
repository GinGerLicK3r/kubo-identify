# Actual repository / input map

Inspect the live checkout before editing; paths below are verified against the returned source snapshot, not a claim about uncommitted newer work.

- `src/qgeom/discovery/rational_reconstruction.py`: existing monomial rational fitter, training-only affine conditioning, polynomial evaluator and optional constant-recognition conversion. Existing fit accepts `refinements`; preserve its defaults.
- `src/qgeom/discovery/symbolic.py`: opt-in `TieredRationalSearch`, candidate serialization and established optical path. T007R must not replace old defaults.
- `src/qgeom/validation/symbolic_validation.py`: coefficient metrics, linear-inequality domain guard and numerical pole screens.
- `src/qgeom/validation/freeze.py`: immutable design/input freeze records.
- `src/qgeom/benchmarks/ulrich_nlhe/symbolic_coeff_run.py`: existing T007 data-only adapter and exposure guards.
- `tests/test_ulrich_symbolic_coeff.py`: T007 and repair-specific tests.
- `workflow/outbox/ULRICH_NLHE_T007/exposed_table.npz`: 128 raw-coordinate/coefficient rows, with `point_ids`, `x`, `beta`, `subset_beta`, `d`, `b`.
- Same outbox `channels/NN/pair_p*_q*.json` or compressed equivalents: original numerical fits and TRAIN/DEVELOPMENT errors.
- Same outbox `T006_reference/coefficient_table.csv`, or original T006 outbox: immutable upstream table.

Do not assume that adding iterations or replacing a polynomial basis makes all rational expressions exactly identifiable. Keep model, solver, data and domain assumptions separate in the report.
