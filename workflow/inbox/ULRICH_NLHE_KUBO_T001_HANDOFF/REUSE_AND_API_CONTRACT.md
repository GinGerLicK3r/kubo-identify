# Repository API/reuse contract — verified against the reorganization return

## Existing public building blocks

The reorganized repository contains (subject to live repo reconciliation):

- `qgeom.core.model.HamiltonianModel` protocol (`hamiltonian`, first `derivative`, `metadata`);
- `qgeom.core.model.PointState` for momenta and parameters;
- `qgeom.observables.base.RawObservable` protocol (`evaluate_pointwise`, `tensor_metadata`);
- `qgeom.core.quadrature.EnergyQuadrature`;
- `qgeom.observables.kubo` (linear symmetric DC trace, **do not repurpose as nonlinear result**);
- `qgeom.discovery.pipeline.build_discovery_dataset`;
- `qgeom.discovery.tomography.tomograph_coefficients`;
- `qgeom.discovery.dependency.select_dependencies`;
- `qgeom.discovery.smooth_coeff.fit_coefficient_function`;
- `qgeom.validation.freeze.VerificationFreeze` and provenance.

## Minimal change set

Suggested files (rename to existing repo style if necessary):

```text
src/qgeom/observables/nonlinear_dc.py
    Generic quadratic DC Green-function raw-label kernel.
    Independent of geometry/discovery/benchmarks.

src/qgeom/core/derivatives.py
    Add an optional Hessian/second_derivative capability ONLY if needed.
    Do not break existing first-derivative models.

src/qgeom/benchmarks/ulrich_nlhe/models.py
    Periodic 2D Hamiltonians and analytic first/second derivatives.

src/qgeom/benchmarks/ulrich_nlhe/observable.py
    Concrete RawObservable configuration, tensor conventions.

src/qgeom/benchmarks/ulrich_nlhe/run.py
    Small prescribed pilot; no discovery model training.

tests/test_nonlinear_dc_raw.py
    Operator order, b<->c, derivative checks, covariance, source normalization.

tests/test_ulrich_nlhe_pilot.py
    Inversion null check, finite-Gamma matrix comparison, BZ diagnostics.
```

Generic code cannot import `benchmarks/ulrich_nlhe`. The nonlinear raw observable cannot import any geometry or fit modules.

## Expected interface shape

```python
obs = NonlinearDCGreenFunction(
    output_axis='y', input_axes=('x','x'),
    temperature=0.0, chemical_potential=-2.90,
    gamma=0.18, spectral_normalization='unit_integral',
)
Y = obs.evaluate_pointwise(model, state, config)  # same leading shape as k-grid
meta = obs.tensor_metadata()
```

Use explicit or optional `second_derivative` rather than silently differencing an eigenbasis-dependent object.

Use spectral diagonalization/projectors only in an **independently coded resolvent diagnostic**. The production kernel must be a raw orbital-matrix trace and may not use `g`, `Omega`, or the paper's final decomposition.

## Later path, not T001

After T001 acceptance, add a **separate task** to define a bounded symmetry-compatible structural grammar, identify algebraic/BZ total-derivative redundancies, apply coefficient tomography where rank permits, and run the established symbolic coefficient search. No new paper-specific tomography solver, spline class, or rational reconstruction may be created for this one benchmark.

Potential issue: two-band algebra and inversion-by-parts can yield nonunique pointwise decompositions. The generic engine must report rank deficiency or equivalence classes rather than invent uniqueness.
