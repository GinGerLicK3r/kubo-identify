# Existing APIs to reuse and file responsibilities

Source basis: the accepted `ULRICH_NLHE_T002_return.zip` local return. Its archived code contains the following actual modules; use the current local checkout as authoritative if newer.

| File | Role in T003 |
|---|---|
| `src/qgeom/observables/nonlinear_dc.py` | **No changes permitted to its physics.** `NonlinearDCGreenFunction.evaluate_pointwise()` evaluates a specified quadratic response tensor component including `Hbc` and both current source orderings. |
| `src/qgeom/observables/tensor_projection.py` | **Reuse unchanged.** `project_quadratic_tensor()` confirms six-component full tensor / Hall projection at fixed sample points. |
| `src/qgeom/benchmarks/ulrich_nlhe/models.py` | **Reuse unchanged.** `controls(config)` constructs U1/U2/UI; `momentum_grid(N)` constructs endpoint-excluded \([-\pi,\pi)^2\) uniform grids. |
| `src/qgeom/benchmarks/ulrich_nlhe/run.py` | Historical T001 baseline; do not overwrite it. |
| `src/qgeom/core/model.py` | Reuse `PointState` for observable evaluation. |
| `src/qgeom/validation/bz_convergence.py` (new if absent) | Generic numerical integration diagnostics and convergence classification; no Ulrich/geometric imports. |
| `src/qgeom/benchmarks/ulrich_nlhe/bz_convergence_run.py` (new) | Thin Ulrich-specific runner and artifact writer. |
| `tests/test_bz_convergence.py` (new) | Analytic periodic-function examples, shifts, cancellation cases, sign classification, serialization. |
| `tests/test_ulrich_bz_convergence.py` (new) | Minimal fixed-k raw component/Hall projection control; no full BZ sweep as part of ordinary unit tests. |

## API contract suggestion

```python
obs_yxx = NonlinearDCGreenFunction(output_axis='y', input_axes=('x','x'),
                                 temperature=0.0, gamma=0.18, chemical_potential=mu)
obs_xxy = NonlinearDCGreenFunction(output_axis='x', input_axes=('x','y'),
                                 temperature=0.0, gamma=0.18, chemical_potential=mu)
point_state = PointState(k_grid, {}, model_id, 'exposed_calibration')
y_yxx = obs_yxx.evaluate_pointwise(model, point_state, {})
y_xxy = obs_xxy.evaluate_pointwise(model, point_state, {})
hall = (2/3) * (y_yxx - y_xxy)
I = float(hall.mean())
```

The above is illustrative use of confirmed interfaces, **not an assertion about an implemented CLI**. Adapt interface details to current code; report the actual successfully executed command.

A generic BZ-convergence utility should accept arrays and mesh metadata, return **mean/RMS/extrema/errors/gates**, and reject inconsistent shapes or nonfinite inputs. It must not compute source-specific tensor physics or import benchmark modules.

## Performance and accounting

Vectorized `2x2` matrix inversions are already supported by the accepted raw solver. If needed, chunk k points in fixed-size blocks, reduce with float64, and record accumulation order. Cache by frozen model/mu/gamma/T/grid/shift/source hash. Include cache provenance in the return.
