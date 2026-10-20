# Code-file responsibilities for the revised Xiang implementation

**Present code** — reuse, don't rewrite:

```
src/qgeom/core/model.py                HamiltonianModel, PointState, MatrixJetModel
src/qgeom/core/bands.py                band eigensystems
src/qgeom/geometry/projectors.py      dP/dk and metric spectral/interband checks
src/qgeom/geometry/structures.py      StructuralChannel protocol and wrapper
src/qgeom/discovery/grammar.py        bounded manual StructureGrammar
src/qgeom/discovery/pipeline.py       build_discovery_dataset
src/qgeom/discovery/tomography.py     tomograph_coefficients; expects grouped arrays
src/qgeom/validation/audits.py        transitive import graph boundary tests
src/qgeom/validation/provenance.py    canonical content hashes
scripts/run_framework_checks.py      cumulative scientific/test ledger runner
```

**Permitted small generic additions** (not in reorg archive):

```
src/qgeom/observables/liouville.py
    raw first-order density-matrix response solver for an arbitrary finite Hermitian matrix,
    bare drive/source operator, bare measurement/current, complex signed frequency.
    No metric, Berry curvature, benchmark module, regression or final formula imports.

src/qgeom/observables/harmonics.py
    generic complex-amplitude -> cosine/sine coefficients and safe normalized quadratures;
    includes explicit e^{-iwt} convention and ω ≠ 0 checks.
```

**Xiang-only adapter code** (benchmark-specific model and source):

```
src/qgeom/benchmarks/xiang_2024_ff/models.py
    fixed periodic two-band Fourier-Pauli Hamiltonian, analytic Jx/Jy,
    optional MatrixJetModel construction.

src/qgeom/benchmarks/xiang_2024_ff/observable.py
    Xiang first-order electric field source, filled-band occupations, L1 band formula,
    L2 generic Liouvillian call, RawObservable protocol, component selection.

src/qgeom/benchmarks/xiang_2024_ff/structures.py
    coefficient-free gauge-invariant XX/SXY structural grammars using existing projectors;
    optional band-state builder supplying ω/energy coordinates.

src/qgeom/benchmarks/xiang_2024_ff/calibration.py
    pre-frozen periodic conditions and current-jet bank construction;
    existing generic dataset builder and tomography packing/invocation.
```

**Tests**:

```
tests/test_xiang_raw_frequency.py       L1 vs L2, phase, gauge, gap, finite frequency
 tests/test_xiang_tomography.py          8 x 12 design, coefficient independence, subset checks
 tests/test_xiang_api_boundaries.py      generic runner and transitive import restrictions
```

Do not mechanically create files if current repository already contains the same generic functionality under another tested name. Document actual names/moves. Do not create a separate spline, LASSO, dependency, `BenchmarkSpec` wrapper, new result format, or new budget runner.

If `build_discovery_dataset` cannot directly represent packed isospectral groups, reshape in the Xiang adapter; the generic `tomograph_coefficients` still owns all numerical linear-algebra checks. A *generic* packing helper is permissible only with a synthetic test proving it works for at least two observables, not as a hidden Xiang-specific patch.

`FormulaResult` cannot represent tomography-only output without fitted smooth functions, so serialize a `TomographyResult` instead.
