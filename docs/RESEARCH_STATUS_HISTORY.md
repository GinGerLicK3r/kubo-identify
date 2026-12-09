# Kubo identify 路 qgeom

A physics-informed framework for identifying quantum-geometric response formulas from independently generated microscopic/Kubo data.

This is the same `GinGerLicK3r/kubo-identify` repository and Q1_2B project. Its Nguyen鈥揔ozii reduced static interband Kubo/LASSO baseline is preserved. The Mitscherling DC studies supply a second benchmark and reusable coefficient-learning machinery. The retired susceptibility and optical-absorption demos are not this program.

The supported class is noninteracting band-theory observables admitting a finite linear combination of supplied local gauge-invariant structures with smooth spectral coefficients. Users still specify the Hamiltonian, microscopic observable, structures, spectral coordinates and experimental splits. This is not an autonomous solver for arbitrary physics.

```text
Hamiltonian -> raw microscopic observable -> labels ---------+
           -> bands/projectors -> structures ----------------+
                                                            v
             tomography -> dependency selection -> smooth functions
                                                            v
                    freeze -> independent new-model verification
```

Bounded symbolic distillation is implemented through generic arithmetic trees
and raw-variable rational reconstruction. Its first [optical symbolic pilot](OPTICAL_SYMBOLIC_DISCOVERY.md)
recovered two independent coefficient formulas and passed prospective numerical
tests at fixed broadening. Neither a fitted function nor a symbolic candidate
constitutes an exact identity or analytical proof.

The separately authorized [Xiang finite-frequency calibration](XIANG_FINITE_FREQUENCY.md)
adds two independent microscopic response paths and a bounded coefficient-table
calibration. Consult live state and its return report for status; it does not
train a spectral function or replace the preserved Q1/DC results.

The [source-restricted optical tensor calibration](OPTICAL_TENSOR_CALIBRATION.md)
adds the supplied complex interband current-current observable and retains all
six structural hypotheses in both absorptive targets. It is a fixed calibration
only; see live state and its return report for measured results.

The separately authorized [optical functional checkpoint](OPTICAL_FUNCTION_DISCOVERY.md)
extends that calibration through the common charted spline learner with reserved
spectral and Hamiltonian gates. It passed the coefficient checks but failed one
fresh-jet response at 1.04724% against a strict 1% limit. The experiment stopped
before opening the periodic Hamiltonians. Its frozen numerical surfaces and
failure evidence are preserved in the OPTICAL_T002 return.

The subsequent OPTICAL_T002R revision reused permitted training data and tested
all 36 prescribed spline candidates against fresh worst-case response gates.
It stopped at validation: the best Hall maximum error was 2.13496%, exceeding
the strict 0.8% limit. New reserved spectra and both periodic families remain
sealed. Its code, complete candidate path and negative result are preserved in
`workflow/outbox/OPTICAL_T002R_return.zip`.

OPTICAL_T003_METHOD_DEV subsequently compared eight generic positive-denominator
rational surfaces and six positive-weight Shepard models using exposed arrays
only. None passed the development targets; the best new maximum Hall response
error was 8.0293%, worse than the unchanged spline baseline. The full negative
comparison is in `workflow/outbox/OPTICAL_T003_METHOD_DEV_return.zip`; no new
Kubo labels or reserved tests were evaluated.

OPTICAL_SYMBOLIC_T001 subsequently reused the measured tables, searched both
coefficients independently and froze the selected rational expressions. All 96
reserved spectra, 24 independent-jet cases and 20 periodic response blocks passed;
the worst periodic relative error was 7.80818e-10. These tests and OPT_F1/OPT_F2
are now exposed. The complete result, including rejected expressions, is in
`workflow/outbox/OPTICAL_SYMBOLIC_T001_return.zip`. No new task is authorized.

The [Ulrich nonlinear DC Hall checkpoint](ULRICH_NLHE_HALL_PROJECTION.md)
adds a generic Ohmic/Hall tensor projector on the unchanged T=0 raw matrix
backend. Its frozen calibration checks passed under provisional S8 normalization;
the integrated Hall means remain strongly mesh sensitive. Work from the
"Review course schedule and files" chat is reconciled here, with all prior
QCNM/Ulrich evidence preserved. See the T002 return for the complete tensors,
test-quality repair, logs and accounting. No next experiment is authorized.

The subsequent [Ulrich BZ convergence checkpoint](ULRICH_NLHE_BZ_CONVERGENCE.md)
passed both fixed quadrature gates for all four cases. All four remain
cancellation dominated under the prescribed signal floor, so T003 is
**INCONCLUSIVE_INTEGRATED_SIGNAL**. No geometric-discovery step was opened.

The [Ulrich identifiability audit](ULRICH_NLHE_IDENTIFIABILITY.md) is
**UNDERDETERMINED_BASIS**: eight tensor identities reduce 19 channels to
a stable 11-dimensional span. Geometry and IBP checks passed; Kubo response
coverage remains untested and no coefficients were fitted.

The [Ulrich fixed-spectrum response-span test](ULRICH_NLHE_RESPONSE_SPAN.md)
is **RESPONSE_SPAN_SUPPORTED** at its three prescribed spectra. Frozen
coefficients predict response-withheld jets and the second Hall component;
spectral-function learning remains unperformed.

The [Ulrich spectral coefficient table](ULRICH_NLHE_SPECTRAL_TABLE.md)
is **COEFFICIENT_TABLE_READY**: 128 measured spectra pass the primary gates;
32 reserved spectra remain unevaluated. Energy-function discovery has not
been performed.

The [Ulrich symbolic search](ULRICH_NLHE_SYMBOLIC_SEARCH.md) returned
**PARTIAL_CANDIDATES**: three numerical-zero candidates, no validated
nonzero expressions within the fixed search. Reserved spectra stay closed.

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

These examples use an 8脳8 Q1 grid, sixteen local DC labels, and a small synthetic task. In the budget-managed Windows working checkout, use the accounted commands in [discovery_workflow.md](discovery_workflow.md). Avoid unrestricted test discovery: historical `test_q1*.py` and `test_mits_dc*.py` files are stage-gated research executors.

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
| `benchmarks/xiang_2024_ff/` | Microscopic finite-frequency response and fixed calibration |
| `benchmarks/optical_tensor/` | Source-restricted optical tensor and six-channel calibration |

Old public paths remain deprecated compatibility imports to one authoritative implementation. Read the [architecture](architecture.md), [module map](framework_module_moves.json), [adding an observable](adding_an_observable.md), and [adding structures](adding_structures.md).

## Preserved scientific evidence

| Study | Saved outcome; no research rerun in this refactor |
|---|---|
| [Q1 sparse baseline](../deliverables/q1_two_band/README.md) | Twelve candidates, LASSO support `[0,3,7]`, OLS refit; frozen H7/H8 errors 0.0800653% / 0.100702% |
| [NN001](NEURAL_PILOT.md) | Neural pilot failed its 1% response goal; reliable coefficient recovery not established |
| [NN002](FUNCTION_COMPARISON.md) | Controlled spline/MultKAN comparison; neural recovery depended on seed |
| [Identifiability](ISOSPECTRAL_IDENTIFIABILITY.md) | Matched spectra and different geometry improve tomography |
| [DC T003](SMOOTH_COEFFICIENT_DISCOVERY.md) | Response-level smooth discovery failed validation |
| [DC T003R](COEFFICIENT_TOMOGRAPHY.md) | Tomography passed; one coefficient validation gate failed |
| [DC T003R2](SPECTRAL_DEPENDENCY_SELECTION.md) | Discrete coefficient tests passed; global transfer failed |
| [DC T003R3](CONTINUOUS_COEFFICIENT_FUNCTIONS.md) | Continuous/log-positive functions passed fixed tests: 0.205864% equal-block RMS, 0.384592% worst global error |

T003R3 remains **READY_FOR_REVIEW**, not scientifically accepted. All previously used final models and targets remain exposed. Reorganization creates no new scientific acceptance or test reservation. Frozen packets under `workflow/outbox/` retain original bytes, failures, source snapshots and chronology. The append-only [budget ledger](../workflow/budget_ledger.csv) and [live state](../workflow/state.json) remain authoritative.

The [two-band code and evidence guide](../deliverables/q1_two_band/README.md) documents the sparse baseline. The [archived README](HISTORICAL_README_2026_10_17.md) preserves the earlier narrative. The API/refactor return is [QGEOM_FRAMEWORK_REORG](../workflow/outbox/QGEOM_FRAMEWORK_REORG/report.md).

The [T007R solver audit](ULRICH_NLHE_SOLVER_AUDIT.md) stopped at a failed
synthetic recurrence check before any physical-table comparison. Its outcome is
`NUMERICAL_IMPLEMENTATION_INCONCLUSIVE`; all earlier T007 evidence is preserved.
