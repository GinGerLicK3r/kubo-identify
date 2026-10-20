# Repo API contract and proposed code-file responsibilities

Actual recent code snapshot, supplied for orientation:

- `src/qgeom/observables/base.py`: `RawObservable` protocol, `evaluate_pointwise(model,state,config)` and `tensor_metadata()`.
- `src/qgeom/discovery/pipeline.py`: `build_discovery_dataset`, where raw labels and geometric structures first meet.
- `src/qgeom/discovery/grammar.py`: bounded `StructureGrammar`, currently a manual registry.
- `src/qgeom/geometry/structures.py`: `StructuralChannel` with `name`, `tensor_signature`, `derivative_order`, and evaluator.
- `src/qgeom/geometry/projectors.py`: spectral-projector metric/Berry curvature methods, with gauge-safe definitions.
- `src/qgeom/discovery/tomography.py`: `tomograph_coefficients` (shape `(n_spectra,n_measurements,n_channels)` and labels `(n_spectra,n_measurements)`).
- `src/qgeom/discovery/symbolic.py`: generic symbolic stage from the accepted optical experiment; do not use in this T001 feasibility/calibration task.
- `src/qgeom/observables/liouville.py`: generic Liouville solver already added; do not conflate it with semiclassical orbit/kinetic modeling.

Inspect the current checkout and adapt this map to actual git HEAD. Do not assume this snapshot is definitive.

## New generic package modules (preferred)

```text
src/qgeom/constructions/__init__.py
src/qgeom/constructions/base.py                # ResponseConstruction, response metadata, source definition
src/qgeom/constructions/semiclassical/__init__.py
src/qgeom/constructions/semiclassical/boltzmann.py   # generic RTA field-order occupancy
src/qgeom/constructions/semiclassical/wavepacket.py # field-dressed packet/center/moment operator or clearly gated interface
src/qgeom/constructions/semiclassical/response.py   # combine physical factors, extract perturbation order
src/qgeom/observables/construction_adapter.py      # delegate to construction, satisfy existing RawObservable
```

*Do not create `wavepacket.py` with a fake direct metric-derivative formula.* A validated operator method, with limitations and tested source mapping, is required before returning a scientific value.

## New benchmark-only modules

```text
src/qgeom/benchmarks/qcnm_semiclassical/__init__.py
src/qgeom/benchmarks/qcnm_semiclassical/models.py       # 2-band periodic controls
src/qgeom/benchmarks/qcnm_semiclassical/construction.py # paper's specific physical preparation
src/qgeom/benchmarks/qcnm_semiclassical/observable.py   # M_z E_x^2 target and metadata
src/qgeom/benchmarks/qcnm_semiclassical/structures.py   # 4 primitive families, contractions
src/qgeom/benchmarks/qcnm_semiclassical/run_t001.py     # bounded calibration only
configs/QCNM_SEMI_T001.json
```

Benchmark adapter may import generic modules; never the reverse. No QCNM-specific conditionals in `qgeom.discovery`, `qgeom.validation`, `qgeom.results`, or the symbolic engine. Maintain one authoritative implementation per generic function and keep legacy entry points via compatibility adapters only if necessary.

## Suggested user-facing abstraction

```python
construction = SemiclassicalConstruction(
    equations_of_motion=..., collision_model=..., wavepacket_moment=...,
    field_order=2, approximation=...,
)
observable = ConstructionBackedObservable(
    construction=construction, target="M_z", field_component=("x","x"),
)
structures = StructureGrammar(primitives=..., max_derivative_order=1, symmetry_constraints=...)
dataset = build_discovery_dataset(model, observable, structures, states, config, band_state_builder=...)
# EXACTLY the same generic tomography/discovery machinery as for Kubo when inputs are identifiable.
```

This is illustrative, not an assertion that these classes already exist.

## Generic smoke tests

1. Existing Kubo and Liouville tests still pass, without recomputing large datasets.
2. Same `build_discovery_dataset` called once using Kubo and once using semiclassical `RawObservable` on tiny fixtures.
3. Semiclassical raw modules have **no import** from `qgeom.geometry` or `qgeom.discovery`; only the benchmark orchestration imports both paths.
4. `RawResponse` serialization includes construction parameters, perturbative order, tensor character, current/moment definitions and source traceability.
5. A *synthetic* nonlinear response whose exact geometry coefficients are not taken from the QCNM paper passes the generic tomography shape and serialization checks.
6. A missing field-corrected moment implementation raises an explicit exception and cannot return zeros or a geometry-derived default.
