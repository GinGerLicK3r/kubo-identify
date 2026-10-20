# Reorganization return: grounded status and API map

## Checked archive

Source: uploaded `QGEOM_FRAMEWORK_REORG_return.zip`.

- Archive SHA-256: `020cf0b932d732471f4fd6f09dde8d5754dc9bb50c5964d6b82a10c469f219cc`.
- `QGEOM_FRAMEWORK_REORG/MANIFEST.json`: **263 listed files checked with no hash mismatch**.
- `report.md`: 51 module relocations; aliases; independent raw/geometry paths; symbolic stage remains a raising stub.
- `test_logs/final-regression/test_output.txt`: **18 tests passed**, executed in **3.488 seconds**. Three example invocations separately reported passing.
- Project cumulative numerical/test time: **579.430639400 / 600 seconds**, leaving **20.569360600 seconds** at archive time.
- Source branch mentioned by local return: `feature/two-band-workflow`; archive's `git_status_after.txt` is a packaging-time **precommit** snapshot. The actual remote post-publication commit is not verified from this archive. Inspect live `git status`, HEAD and upstream first.
- The return status is `READY_FOR_REVIEW`, not automatic scientific acceptance. Existing Q1/Mitscherling numerical evidence is historical and preserved.

## Actual reusable code and interfaces

| Current module | Implemented contract | What Xiang should do |
|---|---|---|
| `qgeom.core.model` | `HamiltonianModel` (`metadata`, `hamiltonian(k,params)`, `derivative(k,axis,params)`), `PointState`, `MatrixJetModel` | Reuse for periodic controls and 2x2 current jets |
| `qgeom.core.bands` | `diagonalize_state(model,state,config)` → `BandState(energies,vectors,derivatives,context)` | Reuse for structure-side band data |
| `qgeom.observables.base` | `RawObservable.evaluate_pointwise(model,state,config)` and `tensor_metadata()` | Write Xiang adapter implementing this protocol |
| `qgeom.observables.kubo` | Existing **DC-specific** matrix-resolvent kernel, not a finite-frequency general Kubo object | Preserve as is; do not force Xiang into it |
| `qgeom.observables.dc_conductivity` | DC symmetric `xx` adapter, raw label independent of geometry | Regression test and example only |
| `qgeom.geometry.projectors` | `spectral_projector_derivative`, `quantum_metric_from_projector_derivatives`, `quantum_metric_from_interband_matrix_elements` | Reuse independent structure-side metric |
| `qgeom.geometry.structures` | `StructuralChannel(name,tensor_signature,derivative_order,evaluator)` | Declare Xiang structure channels with no energy weights |
| `qgeom.discovery.grammar` | `StructureGrammar(primitives,max_derivative_order,symmetry_constraints=())`; `.evaluate(...)` requires **real** channels | Reuse; no new structural learner |
| `qgeom.discovery.pipeline` | `build_discovery_dataset(model,observable,grammar,states,config,band_state_builder=...)` | Reuse to build periodic calibration samples and provenance |
| `qgeom.discovery.tomography` | `tomograph_coefficients(raw_labels,structure_matrix,spectral_coordinates,group_ids,conditioning_policy)` | Reuse with explicit grouped arrays |
| `qgeom.validation.audits` | `import_graph`, `boundary_violations`; transitive checks for generic→benchmarks and raw→geometry/discovery | Extend covered Xiang adapter names if needed |
| `qgeom.results.formula` | Numerical `FormulaResult` requires **fitted** smooth functions, supports only `functional_learned` | **Do not create a FormulaResult** at this calibration-only checkpoint |
| `qgeom.validation.freeze` | `VerificationFreeze` for reserved final-model exposure | No new fresh final tests authorized for Xiang T001 |
| `qgeom.discovery.dependency`, `qgeom.discovery.smooth_coeff` | dependency selection / continuous splines | Preserve, do not train in T001 |
| `qgeom.discovery.symbolic` | unimplemented raising stub | Leave alone |

### Important array contract

`tomograph_coefficients` is not a per-jet streaming solver and does **not** discover isospectral groups for you. It expects:

```
raw_labels       : (n_spectral_points, n_jets)
structure_matrix : (n_spectral_points, n_jets, n_channels)
spectral_coordinates : dict[str, (n_spectral_points,) array]
group_ids        : n_spectral_points unique IDs
conditioning_policy : {subsets: [listA, listB], max_condition,
                      max_residual, max_subset_discrepancy, ...}
```

For each fixed tuple `(E_minus, E_plus, omega)`, the adapter must group all local jets into one row. Predeclare disjoint jet subsets, each large enough to identify **all** channels. If scaling the physical columns for conditioning, preserve and record the transformations and restore physical coefficients afterwards.

`build_discovery_dataset` accepts `PointState` values and a configurable band-state builder. Supply raw spectral coordinates explicitly in `PointState.spectral_coordinates` or in the band-state context; the base `diagonalize_state` does not invent frequency or the chemical potential.

## Missing, legitimately reusable capabilities

The inspected return has **no** generic `HarmonicQuadrature` class, no `LinearDensityMatrixResponse` implementation, and no `BenchmarkSpec` or `run_formula_discovery_calibration` API. Do not cite those imaginary entry points as implemented.

Implement the smallest generic helpers required by the present physical observable; other generic discoveries remain unchanged.
