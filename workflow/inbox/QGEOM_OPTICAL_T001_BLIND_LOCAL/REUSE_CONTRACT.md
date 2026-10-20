# Reuse contract for BLIND OPTICAL_T001

## What should change

- Add `src/qgeom/observables/optical.py` or an equivalent already-existing generic optical current-current backend.
- Add a small adapter `src/qgeom/benchmarks/optical_tensor/{models,observable,structures,calibration}.py`.
- Add focused tests under the repository's current test convention.

## What must be reused

- `qgeom.observables.base.RawObservable` (or the current exact equivalent).
- `qgeom.discovery.pipeline.build_discovery_dataset`.
- `qgeom.discovery.grammar.StructureGrammar`.
- `qgeom.discovery.tomography.tomograph_coefficients`.
- `qgeom.geometry.projectors` for spectral metric and curvature primitives.
- `qgeom.validation.*` for model splits, provenance, and freeze logic.

## API sketch (illustrative, inspect actual repository first)

```python
raw = OpticalTensorObservable(
    omega=omega, eta=eta, target='absorptive_hall_xy',
    occupation='filled_lower',
)
geometry = StructureGrammar([...])
data = build_discovery_dataset(model, raw, geometry, states, config)
coeff = tomograph_coefficients(
    raw_labels=y_grouped,
    structure_matrix=G_grouped,
    spectral_coordinates=raw_spectral,
    group_ids=groups,
    conditioning_policy=policy,
)
```

The code must not implement a second solver or special fit path because the microscopic observable changed. Add general capability without paper-specific branching.

## Scope

T001 is a microscopic backend + tomography calibration, not smooth functional training. The following stages require a new ticket: fresh spectral sampling; dependency selection; continuous coefficient learning; fresh full-Hamiltonian tests; symbolic distillation; publisher answer comparison.
