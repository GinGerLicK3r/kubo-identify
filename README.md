# Kubo identify · qgeom

A physics-informed framework for identifying quantum-geometric response formulas from independently generated microscopic/Kubo data.

This is the same `GinGerLicK3r/kubo-identify` repository and Q1_2B project. Its Nguyen–Kozii reduced static interband Kubo/LASSO baseline is preserved. The Mitscherling DC studies supply a second benchmark and reusable coefficient-learning machinery. The retired susceptibility and optical-absorption demos are not this program.

The supported class is noninteracting band-theory observables admitting a finite linear combination of supplied local gauge-invariant structures with smooth spectral coefficients. Users still specify the Hamiltonian, microscopic observable, structures, spectral coordinates and experimental splits. This is not an autonomous solver for arbitrary physics.

```text
Hamiltonian -> raw microscopic observable -> labels ---------+
           -> bands/projectors -> structures ----------------+
                                                            v
             tomography -> dependency selection -> smooth functions
                                                            v
                    freeze -> independent new-model verification
```

Symbolic distillation is an explicit, unimplemented extension point. A fitted spline is numerical evidence, not an exact identity or analytical proof.

## Getting started

Python 3.10+ and NumPy are required; functional APIs additionally use SciPy. The implementation used Python 3.13.1, NumPy 2.2.2 and SciPy 1.15.3. No dependency was installed for this refactor. Torch is confined to historical neural pilots.

From the repository root with dependencies already available:

```powershell
$env:PYTHONPATH = "$PWD/src"
python -B examples/q1_two_band.py
python -B examples/mitscherling_dc.py
python -B examples/synthetic_function_discovery.py
python -B -m unittest discover -s tests -p test_framework.py -v
python -B -m qgeom verify
```

These examples use an 8×8 Q1 grid, sixteen local DC labels, and a small synthetic task. In the budget-managed Windows working checkout, use the accounted commands in [discovery_workflow.md](docs/discovery_workflow.md). Avoid unrestricted test discovery: historical `test_q1*.py` and `test_mits_dc*.py` files are stage-gated research executors.

## Package

| Layer under `src/qgeom/` | Responsibility |
|---|---|
| `core/` | General model protocol, domains, bands and derivative helpers |
| `observables/` | Independent raw microscopic labels |
| `geometry/` | Projector derivatives, metrics and coefficient-free structures |
| `discovery/` | Bounded grammar, tomography, dependency selection, splines, sparse baseline |
| `validation/` | Coverage, metrics, splits, freeze/exposure, provenance and import audits |
| `results/` | Versioned JSON and numerical formula objects |
| `benchmarks/q1_two_band/` | Q1 models, q-linear kernel, structures and historical executors |
| `benchmarks/mitscherling_dc/` | DC models, local jets, structures and historical executors |

Old public paths remain deprecated compatibility imports to one authoritative implementation. Read the [architecture](docs/architecture.md), [module map](docs/framework_module_moves.json), [adding an observable](docs/adding_an_observable.md), and [adding structures](docs/adding_structures.md).

## Preserved scientific evidence

| Study | Saved outcome; no research rerun in this refactor |
|---|---|
| [Q1 sparse baseline](docs/paper/README.md) | Twelve candidates, LASSO support `[0,3,7]`, OLS refit; frozen H7/H8 errors 0.0800653% / 0.100702% |
| [NN001](docs/NEURAL_PILOT.md) | Neural pilot failed its 1% response goal; reliable coefficient recovery not established |
| [NN002](docs/FUNCTION_COMPARISON.md) | Controlled spline/MultKAN comparison; neural recovery depended on seed |
| [Identifiability](docs/ISOSPECTRAL_IDENTIFIABILITY.md) | Matched spectra and different geometry improve tomography |
| [DC T003](docs/SMOOTH_COEFFICIENT_DISCOVERY.md) | Response-level smooth discovery failed validation |
| [DC T003R](docs/COEFFICIENT_TOMOGRAPHY.md) | Tomography passed; one coefficient validation gate failed |
| [DC T003R2](docs/SPECTRAL_DEPENDENCY_SELECTION.md) | Discrete coefficient tests passed; global transfer failed |
| [DC T003R3](docs/CONTINUOUS_COEFFICIENT_FUNCTIONS.md) | Continuous/log-positive functions passed fixed tests: 0.205864% equal-block RMS, 0.384592% worst global error |

T003R3 remains **READY_FOR_REVIEW**, not scientifically accepted. All previously used final models and targets remain exposed. Reorganization creates no new scientific acceptance or test reservation. Frozen packets under `workflow/outbox/` retain original bytes, failures, source snapshots and chronology. The append-only [budget ledger](workflow/budget_ledger.csv) and [live state](workflow/state.json) remain authoritative.

The [physics supplement](output/pdf/two_band_kubo_geometry_supplement.pdf) documents the sparse baseline. The [archived README](docs/HISTORICAL_README_2026_10_17.md) preserves the earlier narrative. The API/refactor return is [QGEOM_FRAMEWORK_REORG](workflow/outbox/QGEOM_FRAMEWORK_REORG/report.md).
