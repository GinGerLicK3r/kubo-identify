# TASK_REORGANIZE_QGEOM_FRAMEWORK

Version: 1.0  
Status: PROPOSED — execute only when Wen forwards this file to the local Codex/verifier.  
Task type: repository reorganization / API refactor only.

## 1. Goal

Refactor the existing repository so that the successful scientific workflow is represented as a **generic formula-discovery framework**, while all paper/model-specific logic lives in benchmark adapters.

The target scientific abstraction is:

\[
\boxed{
H
+
\text{raw observable}
+
\text{structural grammar}
\longrightarrow
\text{coefficient tomography}
\longrightarrow
\text{spectral dependency selection}
\longrightarrow
\text{smooth functional learning}
\longrightarrow
\text{symbolic candidate}
\longrightarrow
\text{fresh raw-observable verification}
}
\]

This task is **not** to invent a new physics result. It is to reorganize the code so future observables can reuse the validated machinery.

## 2. Scientific scope of the framework

The first supported class is:

> Noninteracting band-theory observables whose pointwise microscopic response can be represented as a finite linear combination of local gauge-invariant structural/geometric channels with smooth spectral coefficient functions.

Do not advertise the framework as solving arbitrary interacting observables or arbitrary symbolic physics.

The core API should be generic enough to support future:
- longitudinal conductivity;
- Hall conductivity;
- finite-\(q\) response;
- optical response;
- nonlinear band-theory response;

provided the user supplies an appropriate raw observable backend and structural grammar.

## 3. Non-negotiable scientific separation

The refactor must preserve a hard dependency separation:

### Raw-label path

\[
H
\rightarrow
\text{microscopic/Kubo observable}
\rightarrow
Y_{\rm raw}.
\]

The raw observable module must not import:
- quantum metric;
- Berry curvature;
- target geometric structures;
- coefficient learners;
- paper final formulas.

### Structural path

\[
H
\rightarrow
\text{bands/projectors/derivatives}
\rightarrow
G_a.
\]

The structural path must not use the raw observable to manufacture geometric features.

The two paths may meet only in tomography/discovery modules.

Add import-boundary tests where practical.

## 4. Existing scientific capabilities that must be preserved

The repository already contains validated or partially validated implementations for:

- Bloch Hamiltonians and derivatives;
- band diagonalization and projectors;
- spectral-projector/interband quantum metric;
- raw matrix-resolvent DC Kubo labels;
- first-order-\(q\) two-band Kubo labels;
- sparse/LASSO baseline;
- smooth spline coefficient learning;
- coefficient tomography;
- spectral dependency selection;
- continuous-domain coverage checks;
- positive-log target transforms;
- train/validation/final freeze chronology;
- budget/provenance/hash ledgers;
- benchmark-specific scripts for Phu/Q1 and Mitscherling.

Do not delete working implementations merely because their location changes.

Preserve old LASSO code as a baseline method.

## 5. Target package architecture

Adapt names to existing repository conventions, but aim for a structure equivalent to:

```text
src/qgeom/
├── core/
│   ├── model.py
│   ├── domain.py
│   ├── bands.py
│   ├── derivatives.py
│   └── types.py
│
├── observables/
│   ├── base.py
│   ├── kubo.py
│   ├── dc_conductivity.py
│   └── finite_q.py
│
├── geometry/
│   ├── projectors.py
│   ├── metric.py
│   ├── curvature.py
│   └── structures.py
│
├── discovery/
│   ├── grammar.py
│   ├── tomography.py
│   ├── dependency.py
│   ├── smooth_coeff.py
│   ├── sparse_baseline.py
│   ├── symbolic.py          # interface/stub only if no validated implementation yet
│   └── pipeline.py
│
├── validation/
│   ├── splits.py
│   ├── freeze.py
│   ├── metrics.py
│   ├── coverage.py
│   ├── provenance.py
│   └── audits.py
│
├── results/
│   ├── formula.py
│   └── serialization.py
│
└── benchmarks/
    ├── q1_two_band/
    │   ├── models.py
    │   ├── observable.py
    │   ├── structures.py
    │   └── run.py
    │
    └── mitscherling_dc/
        ├── models.py
        ├── observable.py
        ├── structures.py
        ├── tomography_design.py
        └── run.py
```

If the repository already has a good layout, preserve it and implement the same conceptual separation rather than mechanically reproducing this tree.

## 6. Generic interfaces

### 6.1 Hamiltonian model

Provide a reusable interface conceptually like:

```python
class HamiltonianModel(Protocol):
    def hamiltonian(self, k, params): ...
    def derivative(self, k, axis, params): ...
```

Optional higher derivatives may be supported without making them mandatory.

The model object should carry:
- dimensionality;
- parameter metadata;
- domain/BZ definition;
- band-count expectations;
- optional occupation/chemical-potential metadata.

Do not bake two-band assumptions into the core model abstraction.

### 6.2 Raw observable

Provide a generic interface equivalent to:

```python
class RawObservable(Protocol):
    def evaluate_pointwise(self, model, state, config) -> np.ndarray: ...
    def tensor_metadata(self) -> ...:
        ...
```

The observable defines:
- microscopic kernel;
- frequency/momentum limits;
- tensor component;
- symmetrization/antisymmetrization;
- occupations;
- broadening/temperature conventions;
- any target-extraction operation.

Benchmark adapters should construct concrete observables.

### 6.3 Structural channel

A structural channel should be a named callable/object:

```python
class Structure(Protocol):
    name: str
    tensor_signature: ...
    derivative_order: int

    def evaluate(self, band_state, config) -> np.ndarray: ...
```

Examples:
- band velocity;
- quantum metric component;
- Berry curvature component;
- metric derivative;
- products/contractions.

Do not encode energy coefficient functions inside a structure.

### 6.4 Structural grammar

Implement or prepare a generic registry:

```python
grammar = StructureGrammar(
    primitives=[...],
    max_derivative_order=...,
    symmetry_constraints=...,
)
```

For this refactor it is acceptable for the user/benchmark to manually list structures.

Do **not** implement an uncontrolled automatic combinatorial generator unless one already exists and is tested.

The important API is that future automation can generate structural candidates without changing downstream tomography.

### 6.5 Coefficient tomography

Extract current tomography linear algebra into a generic module.

Conceptual API:

```python
result = tomograph_coefficients(
    raw_labels=y,
    structure_matrix=G,
    spectral_coordinates=s,
    group_ids=...,
    conditioning_policy=...,
)
```

It should return:
- coefficient estimates;
- rank;
- condition number;
- residual;
- subset-stability diagnostics;
- provenance.

No Mitscherling variable names inside the generic tomography solver.

### 6.6 Spectral dependency selection

Generic API:

```python
dependency_result = select_dependencies(
    coordinates={...},
    coefficients={...},
    candidate_subsets=[...],
    validation_split=...,
    learner_factory=...,
)
```

For \(p\) spectral variables, allow an explicit bounded list of candidate subsets.

Do not automatically search all \(2^p\) subsets without a configured cap.

### 6.7 Smooth coefficient learner

Make the successful T003R3 logic generic:

- tensor-product B-splines;
- optional monotonic coordinate warp;
- `IDENTITY` target;
- `LOG_POSITIVE` target;
- second-difference smoothness;
- train-only scaling;
- continuous-domain coverage guard;
- continuous validation metrics;
- serialization.

Conceptual API:

```python
model = SmoothCoefficientFunction.fit(
    coordinates=...,
    values=...,
    dependency=("xi_plus",),
    config=...
)
```

The generic module must know nothing about Mitscherling.

### 6.8 Formula/result object

Provide a result object that can express:

```python
result.structures
result.coefficient_functions
result.dependencies
result.predict(...)
result.validation_metrics
result.test_metrics
result.provenance
result.status
```

Recommended statuses:

```text
coefficient_measured
functional_learned
symbolic_candidate
continuum_validated
analytically_verified
```

Do not label a numerical spline as an exact formula.

## 7. Benchmark adapters

Move all paper-specific physics out of the generic core.

### Q1 / Phu benchmark

Paper-specific code may define:
- Hamiltonian families;
- q-linear observable;
- structural channels \(g_{xy},g_{xx},\partial_xg_{xy},...\);
- split configurations;
- reference/source comparison.

### Mitscherling benchmark

Paper-specific code may define:
- raw DC matrix-resolvent observable;
- local jet tomography design;
- raw spectral coordinates;
- structures \(v_+^2,v_-^2,g_{xx}\);
- fixed T/Gamma configurations;
- benchmark final-test models.

No `mitscherling` import should appear inside generic discovery modules.

## 8. Reorganization rules

1. Inspect the repository before moving files.
2. Prefer extracting/reusing current validated functions over rewriting them.
3. Preserve git history when practical using moves/renames rather than delete-and-recreate.
4. Keep public scientific behavior unchanged.
5. Keep old benchmark return/evidence directories immutable.
6. Do not rewrite historical result files to match the new layout.
7. Do not change numerical tolerances or scientific thresholds in this task.
8. Do not rerun expensive scientific experiments unless required by a bounded regression test.
9. Do not push to GitHub automatically unless Wen separately authorizes it.

## 9. Compatibility layer

If existing scripts import old module paths, either:

- update them systematically; or
- provide temporary compatibility imports with deprecation comments.

Do not leave duplicated scientific implementations active in two locations.

There should be one authoritative implementation per scientific primitive.

## 10. Tests required

The refactor is accepted only if tests demonstrate behavioral preservation.

At minimum:

### Core numerical tests

- Hamiltonian Hermiticity;
- band/projector reconstruction;
- spectral-projector metric identities;
- gauge invariance;
- existing Q1 tests;
- existing Mitscherling raw-Kubo tests;
- existing T003R3 coefficient-learning synthetic tests.

### Boundary tests

Verify that:
- raw observable modules do not import geometry/discovery modules;
- generic tomography does not import benchmark modules;
- generic smooth learner does not import paper-specific modules;
- benchmark modules may import generic modules, never the reverse.

A static import-graph test is sufficient.

### Serialization tests

Round-trip:
- coefficient tomography result;
- dependency-selection result;
- smooth coefficient function;
- final formula/discovery result.

### End-to-end smoke tests

Provide small/cheap smoke tests, not full research reruns:

1. tiny Q1 benchmark reproduces the same structural pipeline;
2. tiny Mitscherling local-jet tomography recovers a stable coefficient table;
3. synthetic coefficient-function task passes through dependency selection and spline learning.

Use coarse/synthetic settings where possible.

## 11. Documentation

Create/update:

```text
README.md
docs/architecture.md
docs/discovery_workflow.md
docs/adding_an_observable.md
docs/adding_structures.md
```

### README

Explain the project as:

> A physics-informed framework for identifying quantum-geometric response formulas from independently generated microscopic/Kubo data.

Do not claim fully autonomous arbitrary-physics discovery.

### docs/architecture.md

Explain the dependency graph:

```text
model
  ├── raw observable -> labels
  └── band geometry -> structures
                  \   /
                 tomography
                    |
             dependency selection
                    |
            smooth coefficient model
                    |
             symbolic distillation
                    |
                verification
```

### docs/adding_an_observable.md

Show the minimum user-facing workflow:

```python
model = ...
observable = ...
structures = [...]

dataset = build_discovery_dataset(...)
coeffs = tomograph_coefficients(...)
deps = select_dependencies(...)
functions = fit_smooth_coefficients(...)
result = verify_on_new_models(...)
```

### docs/adding_structures.md

Explain how to add a new gauge-invariant structural primitive without touching the Kubo backend.

## 12. Public examples

Provide simple runnable examples:

```text
examples/q1_two_band.py
examples/mitscherling_dc.py
examples/synthetic_function_discovery.py
```

Examples should be small enough for a normal laptop.

The full historical research runs may remain under benchmark/evidence directories.

## 13. Scientific provenance

Every final result object should preserve:
- model/config hash;
- observable definition/hash;
- structure list/hash;
- spectral coordinates;
- split IDs;
- coefficient/tomography hashes;
- dependency selection;
- function learner config;
- final test exposure status.

Preserve the existing freeze chronology.

## 14. Symbolic stage

The target architecture should expose an interface for symbolic distillation, but do not fabricate a validated implementation if none exists.

Acceptable:

```python
class SymbolicDistiller(Protocol):
    def fit(self, coefficient_function, domain, config): ...
```

and a placeholder implementation that clearly raises `NotImplementedError`.

Do not silently use SymPy curve fitting and call it autonomous symbolic discovery unless a separate validated task exists.

## 15. Resource / execution policy

This is primarily a refactor.

Do not spend the remaining scientific research budget on full-grid reruns.

Allowed:
- unit tests;
- synthetic tests;
- tiny smoke tests;
- loading existing cached evidence;
- code-format/type/test tools already installed.

If any existing test requires a large numerical run, mark it as slow and use a smaller scientifically equivalent smoke fixture for this task.

No dependency installation without Wen's permission.

## 16. Required return

Return one archive:

```text
QGEOM_FRAMEWORK_REORG_return.zip
```

containing:

- `report.md`;
- repository diff or changed files;
- final tree summary;
- `docs/architecture.md`;
- `docs/discovery_workflow.md`;
- `docs/adding_an_observable.md`;
- `docs/adding_structures.md`;
- updated `README.md`;
- test logs;
- exact commands;
- before/after import graph;
- list of compatibility shims;
- list of moved/renamed modules;
- list of intentionally untouched legacy/evidence files;
- git status before/after;
- dependency versions;
- remaining technical debt.

Return status:

```text
READY_FOR_REVIEW
FAILED
BLOCKED
```

Do not start a new physics benchmark after the reorganization.
