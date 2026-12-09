# Kubo identify · qgeom

Discover coefficient functions that connect independent microscopic responses to
supplied quantum-geometric structures:

```text
Hamiltonian → independent response labels ─┐
            → projector geometry ─────────┤
                                          ↓
                     tomography → coefficient learning → frozen verification
```

The canonical project is the two-band Q1_2B Kubo-to-geometry workflow. Its sparse
baseline uses a fixed 12-term candidate library, LASSO selection and an OLS refit.
The framework also supports local coefficient tomography, smooth functions and
bounded rational fitting. Users supply the observable, structures, coordinates
and data splits; the software does not invent an arbitrary physical theory.

## Four method stages and four observables

The research progresses through **LASSO/OLS**, **smooth/neural coefficient
learning**, **bounded symbolic/rational identification**, and
**construction-informed spectral fitting**. The four principal observable
benchmarks are **Q1 reduced static interband**, **Mitscherling longitudinal DC**,
**absorptive optical response**, and **Ulrich nonlinear DC Hall**.

Read [the four-stage/four-observable guide](../docs/FOUR_STAGES_AND_OBSERVABLES.md)
for the implementation map, measured improvements and remaining limitations.
The [midway report](../output/pdf/qgeom_midway_report_neurips_2026_10_22.pdf)
describes this progression with figures. These are four scientific benchmarks;
the five small software demos below exercise reusable parts of the framework.

The [hybrid-method comparison](../docs/HYBRID_METHODS.md) connects analytic projector
derivatives and generated candidate libraries to the existing coefficient
learners. A bounded Q1 comparison recovered the supplied-library baseline and
learned raw-coordinate coefficient functions with 0.04651% worst test response
error. The report distinguishes interpolation flexibility from extrapolation.

## Start here

Python 3.10+ is required. From a checkout:

```sh
python -m pip install -e ".[functional]"
python -m qgeom demo all
```

The command runs five small, deterministic software examples. Each prints `PASS`
only after checking its result and exits nonzero on failure.

| Command | What it demonstrates |
|---|---|
| `python -m qgeom demo q1` | Independent Q1 labels and four structural channels on an 8×8 grid |
| `python -m qgeom demo dc` | Local tomography of three coefficients from sixteen DC samples |
| `python -m qgeom demo sparse` | LASSO selects three of five synthetic terms; OLS recovers their coefficients |
| `python -m qgeom demo function` | Tomography → input selection → smooth function → serialized prediction |
| `python -m qgeom demo rational` | A scalar rational fit from samples, checked at distinct coordinates |

Implementation: [qgeom/demos.py](../src/qgeom/demos.py). The short scripts in
[examples/](../examples/) use these same implementations. The examples are software
checks, not repetitions of the archived experiments or fresh scientific tests.

For the budget-managed research checkout, run checks through the authorized
[accounted runner](../docs/discovery_workflow.md#accounted-maintenance-checks).

## Understand and use the code

Read the [code guide](../docs/CODE_GUIDE.md) for the main functions, array shapes,
learning choices and a map from each example to its implementation.

| Directory | Responsibility |
|---|---|
| `src/qgeom/core/` | Hamiltonian interface, bands and numerical helpers |
| `src/qgeom/observables/` | Independent microscopic response labels |
| `src/qgeom/geometry/` | Projector derivatives and coefficient-free structures |
| `src/qgeom/discovery/` | Tomography, sparse selection, smooth and rational fitting |
| `src/qgeom/validation/` | Errors, domains, splits, provenance and freeze/exposure rules |
| `src/qgeom/results/` | Serializable numerical formula results |
| `src/qgeom/benchmarks/` | Q1, DC, Xiang, optical, Ulrich and finite-sample orbital-moment adapters |

Generic code does not import a benchmark. Raw labels do not import geometry or
learners. Historical flat import paths remain compatibility aliases to one
implementation. See [architecture](../docs/architecture.md) for the detailed boundaries.

The generic layers and compatibility imports are already established. Adding an
observable means implementing its microscopic evaluator and supplying structures
and a bounded experiment configuration; it does not require another framework
refactor. Finite open-sample moments have a separate matrix interface described
in the [code guide](../docs/CODE_GUIDE.md#finite-sample-quantum-response).

Two additional scripts inspect published evidence without generating labels:

```sh
python examples/finite_orbital_moment.py
python examples/mitscherling_dc_metric/run.py
```

The first verifies the saved **original T001 zero-signal** prediction record;
its `PASS` means evidence integrity, not a successful nonzero calibration.
The second prints the archived DC library fit. Both work without local working
caches. The separate [T001R report](../docs/research/nlom/REVISION_RESULT.md) records
the later nonzero finite-sample calibration, still awaiting scientific review.

## Verify supported behavior

```sh
python scripts/check_core.py
python -m qgeom summary
python -m qgeom verify
```

The explicit core suite covers the five examples, saved Q1 evidence, model
serialization, invalid inputs, geometry checks and exposure ordering. It does not
discover or run historical ticket test files. Evidence commands require the
repository's saved Q1 packets; examples do not require the experiment archives.

The cleanup's recorded local run passed **28 tests and all five examples**.
See [the check report](../workflow/outbox/QGEOM_CODE_CLEANUP/report.md).

## Scientific status and limitations

- The preserved Q1 sparse model uses support `[0,3,7]`; frozen H7/H8 response errors
  were 0.0800653% and 0.100702%. These Hamiltonians are already exposed.
- Successful software examples do not establish an exact physical identity or
  authorize new experiments. The earlier neural, optical and DC outcomes retain
  their original scope and failures.
- The experimental stabilized rational solver is **not a supported example
  backend**. T007R remains `NUMERICAL_IMPLEMENTATION_INCONCLUSIVE`; its failed
  recurrence check, subsequent extra control and untested fail-fast repair are
  preserved. This cleanup does not repair or rerun it.

The [research history](../docs/RESEARCH_STATUS_HISTORY.md) links the individual studies.
[Live state](../workflow/state.json) and the append-only [budget ledger](../workflow/budget_ledger.csv)
are authoritative. [Artifact index](../workflow/ARTIFACT_INDEX.json) records return
archive hashes; compact reports are published, while large duplicate ZIPs remain local.

This verified publication snapshot is on `feature/framework-examples-2026-10-21`.
It preserves the earlier framework generalization and local research history;
`main` is unchanged. The [publication check report](../workflow/outbox/QGEOM_EXAMPLES_PUBLICATION_20261021/report.md)
records the current clean-checkout example results and cumulative accounting.
