# Implementation map — reuse existing source rather than rebuilding optical discovery

## Existing, verified APIs

The `OPTICAL_T002_return.zip` executed source snapshot contains the relevant scientific modules (spelling and paths verified from that return):

```
qgeom.observables.optical
qgeom.benchmarks.optical_tensor.observable
qgeom.benchmarks.optical_tensor.structures
qgeom.benchmarks.optical_tensor.models
qgeom.benchmarks.optical_tensor.final_models
qgeom.benchmarks.optical_tensor.functional_learning
qgeom.discovery.pipeline.build_discovery_dataset
qgeom.discovery.tomography.tomograph_coefficients
qgeom.discovery.coordinate_charts.AffineMonotoneChart
qgeom.discovery.smooth_coeff.fit_coefficient_function
qgeom.discovery.smooth_coeff.ContinuousCoefficientFunction
qgeom.discovery.smooth_coeff.ContinuousCoefficientModel
qgeom.discovery.coefficient_table.SmoothCoefficientTableModel
qgeom.validation.metrics.continuous_metrics
qgeom.validation.coverage.CoverageGuard
qgeom.validation.freeze.freeze_record
qgeom.validation.freeze.require_frozen_record
```

`fit_coefficient_function` provides `candidates`, `parameters`, `selected`, and `specification`. Its current selection rule uses only coefficient relative L2/q95. The revision may expose a generic way to rerank the **existing candidate specifications** with a frozen response-level metric; do not copy the B-spline solver or optical tensor generator.

## Proposed code locations (adapt to actual repository)

```
src/qgeom/validation/response_gates.py
    Generic grouped per-response worst/RMS and near-zero fallback.

src/qgeom/discovery/smooth_coeff.py
    Optional candidate validation/reranking hook; preserve all legacy callers.

src/qgeom/benchmarks/optical_tensor/robust_functional_learning.py
    T002R-specific configuration, frozen new samples, stage orchestration,
    generic evaluator wiring, artifacts and safety gates only.

configs/OPTICAL_T002R.json
    Fixed settings copied from local handoff config.

tests/test_optical_robust_functions.py
    Generic regression tests + stage permission tests.

docs/OPTICAL_FUNCTION_DISCOVERY.md
    Add a clearly separated historical FAILED T002 and proposed T002R section.
```

## Interface illustration, not an invented runnable command

```python
# Shapes per spectral setting:
# G: (16, 6) raw structural design
# yL, yH: (16,) raw Kubo labels
# cL, cH: (6,) predictions from generic saved coefficient functions
# R: scalar per target/spectrum; near-zero fallback is explicit

metric = grouped_response_metrics(
    y_reference=yL,
    y_prediction=G @ cL,
    train_reference_floor=eps_L,
)

# Generic candidate selector consumes all candidate serialized specifications;
# it cannot access a final-test set or the paper's analytical result.
```

## Important non-reuse trap

Do not use T002's failed `OPTICAL_FUNCTION_SELECTION_FREEZE.json` as the new model freeze or pretend it was successful. Do not erase or edit its `STOP.json` or reset `QGEOM_TASK_ID`. Register T002R independently and give it its own fresh data/freeze and accounted commands.

The original finite-q Q1 and Mitscherling pipelines need not be rerun. Small existing tests and fixtures are sufficient to check regression compatibility.
