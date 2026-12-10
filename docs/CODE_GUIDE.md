# Code guide

The main operation is to express a measured response as
`response[i] = sum_j geometry[i,j] * coefficient_j(spectrum[i])`.
The geometry is supplied and independently evaluated. What is learned depends on
the selected workflow: constants in a supplied library, smooth coefficient
functions, or a bounded rational function of raw coordinates.

## Follow one example

Start with `python -m qgeom demo function` and
[`function_discovery`](../src/qgeom/demos.py). It performs four steps:

1. Build a small synthetic response table. At a fixed spectrum, several different
   structural measurements determine a coefficient independently of its shape.
2. Call `tomograph_coefficients`. Two disjoint subsets must agree, the design must
   be identifiable, and the reconstructed response must pass the supplied limits.
3. Call `select_dependencies`. Compare an explicit list of coordinate choices on
   validation data. In the example, the coefficient depends on `x`, not `y`.
4. Call `fit_smooth_coefficients`, create a `FormulaResult`, and use `predict`.
   The example also serializes the result and checks that predictions are preserved.

The other examples use the same command interface:

| Example | Main call | Success check |
|---|---|---|
| `q1` | `build_discovery_dataset` | 64 finite labels aligned with four structural columns |
| `dc` | `tomograph_coefficients` | Two spectra pass reconstruction and subset consistency |
| `sparse` | `discover_formula` | Recover `2 + 0.5*x - 0.75*y` with zero weights on two extra terms |
| `function` | `select_dependencies`, `fit_smooth_coefficients` | Select only `x`; predict and serialize correctly |
| `rational` | `fit_rational`, `predict_rational` | Recover a synthetic degree-(2,2) ratio at distinct points |

These five numerical demos are implemented in [`demos.py`](../src/qgeom/demos.py).
Their files under [`examples/`](../examples/) are small compatibility entry points,
not copies of the algorithms. `qgeom.__main__` parses commands and delegates to
these functions. The two separate saved-evidence readers are
`examples/finite_orbital_moment.py` and `examples/mitscherling_dc_metric/run.py`;
they read published records and never launch historical experiments.

## Core functions and array shapes

| Function / type | Input and output |
|---|---|
| [`build_discovery_dataset`](../src/qgeom/discovery/pipeline.py) | Model + observable + structural grammar + states → `DiscoveryDataset` |
| `DiscoveryDataset` | Labels `(N,)`, structural matrix `(N,J)`, named spectral arrays `(N,)`, and one group/split ID per row |
| [`tomograph_coefficients`](../src/qgeom/discovery/tomography.py) | Grouped labels `(S,M)` and designs `(S,M,J)` → coefficients `(S,J)` plus ranks, conditioning, residuals and subset diagnostics |
| [`discover_formula`](../src/qgeom/discovery/sparse_baseline.py) | Named TRAIN/validation blocks with `X` and `y`, candidate names and explicit LASSO settings → support selection and OLS refit |
| [`select_dependencies`](../src/qgeom/discovery/dependency.py) | Named coefficient columns, capped coordinate subsets and split IDs → selected dependencies plus every candidate's diagnostics |
| [`fit_smooth_coefficients`](../src/qgeom/discovery/pipeline.py) | Coordinates, coefficient columns, chosen dependencies, split IDs and learner settings → model or `None`, with diagnostics |
| [`fit_rational`](../src/qgeom/discovery/rational_reconstruction.py) | Named coordinate arrays, one scalar target, numerator/denominator degrees → normalized numerical model and solver history |
| [`FormulaResult.predict`](../src/qgeom/results/formula.py) | Named spectral arrays and independently evaluated structures `(N,J)` → response `(N,)` |
| [`verify_on_new_models`](../src/qgeom/discovery/pipeline.py) | Frozen result, reserved IDs, independent dataset factory and durable exposure callback → recorded prediction errors |

The dataset boundary rejects missing, misaligned or nonfinite arrays. Smooth
fitting checks column shapes and configuration completeness before solving.
Final coefficient targets may remain unavailable: fitting slices TRAIN and
validation explicitly and does not require final target values to be finite.

## Choose the right learning path

**Sparse baseline:** you supply candidate terms, including their energy dependence.
LASSO chooses support; OLS estimates the selected coefficients. This is the
preserved Q1_2B result, not a neural model.

**Smooth functions:** you supply raw spectral coordinates and geometric channels.
Tomography measures coefficient tables; finite dependency selection and splines
learn their coordinate dependence. The method needs sufficient independent
geometry at each spectrum. It returns a numerical function, not an exact formula.

**Rational fitting:** you specify maximum numerator/denominator degrees and provide
scalar samples. The generic monomial backend estimates polynomial coefficients.
Scaling is computed on TRAIN; prediction restores physical units. Evaluate on
distinct coordinates and screen denominators before interpreting the result.
The `rational` example exercises this supported numerical path without constant
recognition, a physical answer, or the experimental stabilized solver.

## Boundaries that must remain visible

Raw observables and geometry are separate until the orchestration layer combines
their arrays. Generic modules do not know paper-specific formulas. A failed rank,
coverage or validation check is an output to inspect, not permission to relax a
threshold. A numerical fit does not automatically become an analytical identity.

The T007R stabilized solver remains experimental and failed its S2 recurrence
check. Its files and archived result are unchanged by this cleanup. There is no
fallback that silently substitutes it into successful examples.

## Finite-sample quantum response

Finite open systems use physical site positions and full matrices, separately
from the pointwise Bloch-model discovery interface. The reusable sequence is:

| Module under `src/qgeom/` | Operation |
|---|---|
| `core/embedded_lattice.py` | Represent positions and construct an open lattice |
| `observables/magnetic_source.py` | Differentiate a full Peierls source and independently assemble the current moment |
| `observables/liouville.py` | Solve nonzero-frequency matrix commutators with explicit spectral guards |
| `observables/perturbative_density.py` | Construct the occupied projector and static second-order density with fixed preparation |
| `validation/floquet_reference.py` | Check finite-field response independently through Sambe states and occupied-state tracking |

`benchmarks/nonlinear_orbital_magnetization/` supplies the particular models,
drives, symmetry checks and fixed schedules. These modules do not invent a bulk
geometric decomposition. The original T001 nonzero-signal check failed; the
subsequent T001R signed-scalar models passed their prescribed calibration. Both
results remain visible in [the research reports](research/nlom/REVISION_RESULT.md).

The saved orbital-moment example deliberately displays the original zero-signal
record. It verifies the freeze and prediction hash from files included in Git,
so a clean checkout needs no local `workflow/work` directory. An integrity pass
does not change the scientific outcome or open a new Floquet calculation.

## Research execution and extension

The [hybrid-method guide](HYBRID_METHODS.md) explains the attributed analytic-jet
backend and `separate_candidate_library` bridge. It connects generated prescribed
products to the same pure-geometry arrays used by tomography and smooth learning.
The existing public demos and four principal observable studies remain intact.

`workflow/outbox/` contains immutable scientific evidence. `workflow/work/` holds
ignored local working files. Benchmark executors and ticket test files preserve
the original experiments and their access/budget guards. Use
[`scripts/check_core.py`](../scripts/check_core.py) for the explicit supported
software suite; do not run unrestricted historical test discovery.

For adding a new observable or structure, continue with
[the observable guide](adding_an_observable.md),
[the structure guide](adding_structures.md), and
[the detailed workflow](discovery_workflow.md).
