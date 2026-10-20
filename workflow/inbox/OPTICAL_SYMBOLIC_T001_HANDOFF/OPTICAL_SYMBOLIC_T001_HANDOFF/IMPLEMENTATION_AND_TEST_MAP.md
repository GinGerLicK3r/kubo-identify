# Local implementation/reuse map

## Existing code — inspect, reuse, do not duplicate

- `src/qgeom/discovery/symbolic.py`: currently contains `SymbolicDistiller` protocol and `UnimplementedSymbolicDistiller` placeholder.
- `src/qgeom/discovery/tomography.py`: generic full-rank local coefficient extraction; no recomputation required for exposed data.
- `src/qgeom/discovery/rational_coeff.py`: *T003 failed* approximation implementations, may reuse generic math/serialization but not its warped-coordinate candidate family.
- `src/qgeom/validation/response_gates.py`: train-derived near-zero and per-spectrum response metrics.
- `src/qgeom/validation/freeze.py`, `provenance.py`: immutable freeze and hashes.
- `src/qgeom/benchmarks/optical_tensor/method_dev.py`: prior exposed-data and access-allowlist patterns, but do not edit/rerun STOP stages.
- `src/qgeom/benchmarks/optical_tensor/final_models.py`: frozen OPT_F1/F2 models, only conditional final gate.
- `src/qgeom/observables/optical.py`: independent microscopic reference, accessed only for prospective evaluation after freeze.

## New generic modules (preferred names)

```text
src/qgeom/discovery/expression_trees.py
src/qgeom/discovery/rational_reconstruction.py
src/qgeom/validation/symbolic_validation.py
```

Implement a concrete `SymbolicDistiller` under discovery code while preserving existing public import compatibility. No optical, physics, geometry, or Kubo imports in these modules.

## New optical adapter

```text
src/qgeom/benchmarks/optical_tensor/symbolic_distillation.py
configs/OPTICAL_SYMBOLIC_T001.json
```

This adapter may load/validate hashes; extract C_L/C_H arrays; send independent coefficient tables to the same generic search object; reconstruct the two existing raw-label tensors from the six-column structure matrices; and enforce the staged access gate.

## Reusable tests

```text
tests/test_symbolic_expression_trees.py
tests/test_symbolic_rational_reconstruction.py
tests/test_symbolic_search_selection.py
tests/test_optical_symbolic_adapter.py
```

The generic tests must use synthetic functions unrelated to the optical paper. Assert operation count, algebraic simplification, finite domain, rational recovery, false-interpolant rejection, serialization, stage exposure, and source-import isolation.

## Expected direct user-facing API

```python
candidate = SymbolicExpressionSearch(...).fit(
    raw_coordinates={"s1": ...,"s2": ...},
    coefficient_values=...,
    development_coordinates={...},
    development_values=...,
)
print(candidate.expression_text)
print(candidate.latex)
print(candidate.metrics)
```

No reimplementation for different Hamiltonians or response types. A new benchmark should only supply its own raw spectral variables and coefficient tables.
