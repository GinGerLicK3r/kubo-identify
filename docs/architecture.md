# Architecture

The generic library provides numerical and physical interfaces; benchmark adapters specify paper conventions, Hamiltonian families and experimental policy.

```mermaid
flowchart TD
    H[HamiltonianModel] --> O[RawObservable]
    H --> B[Bands and projectors]
    O --> Y[Independent labels]
    B --> G[StructureGrammar]
    Y --> T[Tomography]
    G --> T
    T --> D[Bounded dependency selection]
    D --> S[Smooth coefficient functions]
    S --> F[Freeze and independent verification]
    T --> X[Bounded symbolic distillation]
    X --> F
```

`core.model.HamiltonianModel` supplies `hamiltonian(k, params)`, `derivative(k, axis, params)` and `ModelMetadata`. Band count is optional; the reconstruction/metric test uses three bands. `core.two_band.matrix` is a helper, not a protocol restriction. Q1 additionally requires benchmark-specific second derivatives.

`observables.base.RawObservable` evaluates microscopic labels and declares kernel, limits, tensor/occupation conventions, broadening, temperature and extraction metadata. Raw modules cannot import geometry or learners. The DC path uses matrix inverses without diagonalization. Q1 uses its preserved reduced interband matrix kernel. Structural adapters independently diagonalize and evaluate coefficient-free channels.

`geometry.structures.StructuralChannel` binds a name, tensor signature, derivative order and callable. `discovery.grammar.StructureGrammar` validates a bounded manual registry and optional allowed signatures. It does not invent combinations or energy factors.

`discovery.tomography.tomograph_coefficients` accepts `(spectra, measurements, channels)` designs, labels, coordinates/group IDs and explicit conditioning policy. Results retain full/subset coefficients, ranks, condition numbers, residuals, stability, hashes and failures. Two disjoint measurement subsets are mandatory. Significant imaginary labels cannot be silently discarded.

`discovery.dependency.select_dependencies` searches only an explicit capped list and never passes final targets to fitting. Constant/spline classes retain all candidates and rejection reasons. More than two coordinates require explicitly configured basis counts. No automatic 2^p search occurs.

`discovery.smooth_coeff` reuses T003R3's B-splines, train-only scaling, second differences, IDENTITY/LOG_POSITIVE transforms and physical validation metrics. Asinh remains the default coordinate warp; identity is explicitly available. Coverage enforces raw bounds, actual training min/max and supplied linear inequalities. Nearest-neighbor distances are diagnostics without inferred thresholds; they are not a convex-hull guarantee.

`results.formula.FormulaResult` stores ordered structures, coefficient functions, dependencies, metrics and mandatory provenance. Prediction receives structures separately. This concrete numerical type permits `functional_learned` only. `TomographyResult` represents measured tables; symbolic/continuum/analytical status names are reserved for separate evidence and result types. No fit promotes scientific acceptance.

`validation.freeze.VerificationFreeze` binds result content to reserved IDs. `verify_on_new_models` calls a required durable exposure callback before evaluating labels. Failed calls remain exposed. Callers supply the complete historical exposure list and persistent storage; the in-memory API does not replace immutable project freeze records.

## Migration

The [module map](framework_module_moves.json) lists 51 relocations. Flat compatibility aliases retain module identity/private attributes and resolve to one implementation. The old `geometry`, `observables`, `discovery` namespaces became packages retaining public exports. LASSO solvers moved out of the Q1 benchmark; matrix/difference helpers no longer require cross-benchmark imports.

Historical executors moved into benchmark packages and resolve their deeper repository paths. Their frozen source lists remain historical. A new shim is not byte-identical executed source; completed tickets cannot be replayed against the refactored checkout. Their exact source snapshots remain available for separately authorized forensic reproduction. No old evidence was rewritten.

`validation.audits` checks transitive imports including literal compatibility aliases and package exports. Generic layers cannot import benchmarks; raw labels cannot reach geometry/discovery; structural paths cannot reach raw implementations. Dynamic plugins are outside the supported API.

`observables.tensor_projection` is pure, dimension-independent tensor algebra.
It validates a real input-symmetric quadratic tensor and separates its fully
symmetric Ohmic part from the complementary Hall part. The Ulrich adapter
assembles all six independent 2D components through the existing matrix
observable and applies this projector pointwise. It does not remove selected
microscopic terms or import a geometric answer. See the
[T002 calibration](ULRICH_NLHE_HALL_PROJECTION.md) for the conditional T=0 result.

## Technical debt and scope

The Q1/DC evidence is preserved. Separately authorized Xiang and optical adapters
have their own numerical evidence and source conventions. Nonlinear/interacting
extensions still require separate authorization. Neural implementations remain
historical benchmark experiments. `SymbolicExpressionSearch` now supplies a generic
arithmetic-AST and raw-polynomial rational backend; the old
`UnimplementedSymbolicDistiller` remains as a compatibility placeholder.
`SymbolicCandidate` serializes its AST, named variables, domain restrictions,
constants, numerical diagnostics and validity status without executable strings.
It is a separate result type from the unchanged smooth `FormulaResult`.
See [the symbolic pilot](OPTICAL_SYMBOLIC_DISCOVERY.md) for the bounded search,
prospective tests and limitations. Historical executors remain stage-gated.

## Consolidated baseline and finite samples

The [benchmark registry](status/validated_benchmarks.md) distinguishes actual
numerical evidence, attributed online review and outstanding limitations.
Ulrich now has a factored spectral candidate verified on the reserved spectra
and two new geometry families; the earlier stabilized-solver failure remains.
This does not promote fitted constants to exact mathematics.

The [orbital-moment research branch](research/nonlinear_orbital_magnetization_scope.md)
uses physical positions in a finite open Hilbert space. Its representation
is finite_sample_total, separate from RawObservable.evaluate_pointwise.
No finite-site label is passed through the pointwise discovery stack.
