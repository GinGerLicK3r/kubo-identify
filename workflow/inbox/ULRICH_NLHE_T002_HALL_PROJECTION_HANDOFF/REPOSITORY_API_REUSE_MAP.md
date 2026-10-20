# Actual T001 implementation map — use the live repository

The accepted T001 return exposed these Python interfaces:

```python
from qgeom.observables.nonlinear_dc import (
    NonlinearDCGreenFunction,
    quadratic_dc_at_energy,
    retarded_green,
    spectral_density,
)
from qgeom.benchmarks.ulrich_nlhe.models import controls, momentum_grid
from qgeom.core.model import PointState
```

The production `NonlinearDCGreenFunction` already has:

```python
NonlinearDCGreenFunction(
    output_axis='y',
    input_axes=('x','x'),
    temperature=0.0,
    gamma=0.18,
    chemical_potential=-2.90,
    spectral_normalization='unit_integral',
    contact_vertex=True,
    backend='raw_orbital_matrix',
).evaluate_pointwise(model, state, config)
```

**Both output and input axes are configurable**. Use it for all independent components. `evaluate_pointwise` obtains analytic `H_a` and symmetric `H_bc` from the model and evaluates the complete raw source operator order.

The T001 benchmark exposes `PeriodicControl`, `controls(config)`, and `momentum_grid(N)`. Its model has

```python
hamiltonian(k, params)
derivative(k, axis, params)
second_derivative(k, axis_b, axis_c, params)
```

so no additional Hamiltonian derivative primitives should be necessary.

## New code responsibilities

**Generic, paper-independent** (`observables/tensor_projection.py` or an existing equivalent):

- `project_quadratic_tensor(sigma, ...)`, where trailing axes `(a,b,c)` all have equal dimension.
- Pure algebra, no Kubo or geometry imports.
- Deterministic shape, b/c symmetry, and nonfinite checks.
- Structured return containing Ohmic and Hall tensors.
- Optional generic pointwise `E dot j` contraction validator.

**Benchmark-specific** (`benchmarks/ulrich_nlhe/`):

- Tensor-component collection from `NonlinearDCGreenFunction`.
- Frozen T001 U1/U2/UI pilot models, grids and thermodynamic conditions.
- Numerical physics controls, CSV/NPZ output, data provenance.
- No discovery algorithm or geometric formula.

**Tests** (`tests/`):

- Standalone abstract tensor projector tests for dimensions 2,3,4.
- Raw source `x;xy` vs independently constructed eigenbasis scalar sum, with the contact vertex.
- Full tensor, projection, orbital-covariance and inversion controls.
- Import-boundary tests.

## Strict dependency boundary

```text
raw nonlinear_dc.py --------------------------> numerical tensor data
                                                           |
                                                   generic tensor_projector
                                                           |
                                                   projected raw labels

NO geometrical formula, tomography, or learned coefficient enters this path.
```

Existing metric/curvature/tomography/symbolic code is **not changed** in T002. The Hall tensor projector can be used by many nonlinear response constructions later, including density-matrix and semiclassical constructions.

## Preserve T001 fixes and limits

- T001 `unit_integral` S8 spectral normalization is the only validated convention; do not silently relabel it as main Eq.2's printed convention.
- T001 finite-T quadrature at GL96/128 failed by ~66%; keep primary `T=0`.
- T001 U1 integrated mean was sensitive to N12 vs N20; do not present N20 as converged.
- T001 `y;xx` eigenbasis comparison already passed. New `x;xy` checks must independently pass before promotion.
- Avoid re-running old full T001 numerical pilot; reuse accepted code and caches.
