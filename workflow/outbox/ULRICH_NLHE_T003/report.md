# ULRICH_NLHE_T003 v1.0 — BZ convergence return

**Status: INCONCLUSIVE_INTEGRATED_SIGNAL.** All four exposed cases pass both prescribed quadrature
gates. None passes the separately frozen resolved-integrated-signal criterion;
all four are **CONVERGED_CANCELLATION_DOMINATED**. The checkpoint's requirement
of at least one resolved case is unmet. This is not a claim that the integrals
are zero. Execution and tests passed, while scientific checkpoint acceptance
remains false. No geometric-discovery task was started.

## Scope and unchanged source

The exact T001/T002 U1/U2 models and four chemical potentials were retained at
T=0, Gamma=0.18, q=0, e=hbar=kB=1. The accepted `NonlinearDCGreenFunction`
evaluated y;xx and x;xy including both source orderings and their Hxx/Hxy contact.
No physics in that evaluator, the models or the full tensor projector changed.
The pointwise Hall label is (2/3)*(yxx-xxy), evaluated before its arithmetic BZ
mean on [-pi,pi)^2. No extra (2pi)^2 or equal-input 1/2 factor is applied.

The **provisional S8 unit-integral spectral normalization** remains conditional:
the apparent main-text/S1 pi^2 discrepancy is unresolved. Constant phenomenological
broadening, no vertex corrections and T=0 are the retained regime. No final
geometric Hall expression was read, implemented or used as a reference.

T003 had no prior attempt. The complete T002 return manifest and unchanged
source/config/cache identities were verified first. Its eight N12/N20 means
are included verbatim; no old Kubo grid was rerun. Optional UI N64 was omitted
prospectively. No new Hamiltonian family or final holdout was opened.

## Frozen design and implemented code

`T003_DESIGN_FREEZE.json` contains exact configurations, model parameters,
mesh schedule/offsets, four local N64 index pairs, code/input identities,
resource counters, thresholds, reduction order and exposure roles. It was saved
before the first new physical sample. File SHA256:
`1071491189cfcb113d8ab94ddc5f058257aa6e8a3527282441f12f12aadea37c`.

The generic `qgeom.validation.bz_convergence` module accepts precomputed real
scalar arrays and square-mesh metadata. It validates shapes/finiteness, reports
mean/RMS/extrema, signed contributions and cancellation, and separates numerical
agreement from resolved signal. It imports only NumPy and dataclasses; it has
no benchmark, geometry, Hall or regression dependency. Its periodic mesh helper
implements fractional-cell offsets.

`qgeom.benchmarks.ulrich_nlhe.bz_convergence_run` is the thin adapter. It uses
the unchanged raw component evaluator, model grid and full-tensor projector.
Fixed C-order blocks of at most 4096 points are atomically saved with source/
design/config/model/mu/gamma/T/N/shift/index-bound identities. Completed chunks
are concatenated in order; full scalar grids use deterministic NumPy float64
reductions. There was no interruption or successful-chunk rerun. Each of 24 new
grid cases has saved yxx/xxy/Hall arrays. All 52 chunk metadata records are
included; their redundant chunk arrays remain in the local work directory.

## Complete signed Hall-mean sequence

| Mesh | U1, mu=-2.90 | U1, mu=-3.35 | U2, mu=-3.05 | U2, mu=-3.50 |
|---|---:|---:|---:|---:|
| N12 (reused) | +0.000797256598114 | +0.0260709427656 | +0.0452202530797 | -0.0458450998258 |
| N20 (reused) | -0.0257428602745 | -0.00362510860132 | -0.0302667949137 | +0.00126136406088 |
| N32 | -0.00662006844209 | -0.00980138398791 | -0.00333577239482 | +0.00180187230724 |
| N48 | -0.00482051991404 | -0.00391149918776 | +0.000244010706282 | +0.00296601796436 |
| N64 | -0.00471478999853 | -0.00381574582386 | +2.0677459202e-05 | +0.00301430848437 |
| N96 | -0.00471424437735 | -0.00379350945933 | +3.05260182731e-05 | +0.00301099726853 |
| N128 | -0.00471424705502 | -0.00379363112592 | +3.05055895888e-05 | +0.00301099932363 |
| N96 shifted | -0.00471424518375 | -0.00379375151061 | +3.05244507129e-05 | +0.00301099725245 |

All four historical N12/N20 sequences changed sign. In the new sequence,
U2 at mu=-3.05 also changes from negative at N32 to positive at N48. All four
N64/N96/N128 sequences have a consistent sign. Coarse sign changes are retained
and are not treated as new physics or as a failure by themselves.

## Frozen numerical and signal gates

epsilon = max(0.01*abs(I128), 0.001*R128, 1e-10). Both abs(I128-I96) and the
separately reported shifted/unshifted N96 difference must be <= epsilon. A
resolved nonzero value additionally requires abs(I128)>5*epsilon and stable
N64/N96/N128 sign. No shifted/unshifted average was formed.

| Case | I128 | R128 | epsilon | abs(I128-I96) | shifted N96 drift | abs(I128)/(5 epsilon) |
|---|---:|---:|---:|---:|---:|---:|
| U1, -2.9 | -0.004714247055 | 1.33952935 | 0.00133952935 | 2.67766e-09 | 8.06391e-10 | 0.703866 |
| U1, -3.35 | -0.003793631126 | 2.36922651 | 0.00236922651 | 1.21667e-07 | 2.42051e-07 | 0.320242 |
| U2, -3.05 | +3.050558959e-05 | 2.481515 | 0.002481515 | 2.04287e-08 | 1.56756e-09 | 0.00245863 |
| U2, -3.5 | +0.003010999324 | 1.8072074 | 0.0018072074 | 2.0551e-09 | 1.60736e-11 | 0.333221 |

All eight quadrature inequalities pass; the RMS term determines epsilon in
every case. Every final-column ratio is <=1, so all four classifications are
CONVERGED_CANCELLATION_DOMINATED. **Zero of the required minimum one resolved
cases** means checkpoint acceptance fails its signal requirement. Small measured
grid differences do not override the ticket's conservative signal floor. The
gate and thresholds were not revised after seeing these data.

The signed contributions use all N^2 points as the common denominator:

| Case at N128 | Positive contribution | Negative contribution | Cancellation index |
|---|---:|---:|---:|
| U1, -2.9 | +0.2152955395 | -0.2200097866 | 92.3382506 |
| U1, -3.35 | +0.3280161281 | -0.3318097593 | 173.929901 |
| U2, -3.05 | +0.3234782471 | -0.3234477415 | 21206.8017 |
| U2, -3.5 | +0.3124106388 | -0.3093996394 | 206.512925 |

The cancellation index is mean(abs(Hall))/max(abs(mean(Hall)),1e-15). Large
cancellation is a numerical sensitivity diagnostic; no new microscopic
mechanism or exact vanishing theorem is inferred. Adjacent changes and their
ratios are saved in `bz_grid_gate.csv`; no Richardson extrapolation or assumed
convergence order was used.

## Independent controls, tests and resolution context

Seven focused tests passed: analytic periodic means/RMS, half-cell shifts and
aliasing, signed cancellation, invalid-input guards, classifications/sign rules,
serialization/import boundary, and the predeclared local tensor control.
The frozen N64 U1 mu=-2.9 indices were (7,11), (17,29), (33,41), (53,59).
Four two-component/full-projector comparisons, four Hxy/Hyx comparisons and
eight direct raw xy/yx exchange comparisons passed. Their maximum absolute
residual is 8.67361738e-19 and maximum
relative residual is 1.84794066e-16.
The previously accepted constant-unitary/common-energy-shift evidence was
hash-verified and reused, not rerun.

All 178 pipeline checks passed. Every new
saved scalar array has finite fraction 1. Reopened saved arrays satisfy the
pointwise two-component identity exactly; the largest integrated linearity
residual is 3.56051993e-16, below 1e-11.
The saved N64 grid agrees with the separately full-projected spot tensor to
8.67361738e-19 absolute. Minimum sampled direct gap is 2.88,
above 1. No independent physics/vertex check failed, and no repair was needed.

`resolution_diagnostics.csv` records Delta k=2pi/N, the maximum band-gradient
magnitude and max|grad E|*Delta k/Gamma for every case/mesh. The gradient is the
diagonal expectation of the model's accepted analytic dH/dk in its eigenbasis,
using the existing diagonalization API. No geometric feature is constructed.
This diagnostic ranges from
0.352934654 to
1.58553545 over
the new meshes. It is not an additional gate or convergence proof.

## Limits and checkpoint decision

The prescribed quadrature-credibility criteria pass on these four fixed
exposed cases. The signal-interpretability gate does not. This return does not
establish a resolved nonzero integrated Hall coefficient under that rule, a
universal continuum result, a clean-limit expansion or a geometric formula.
BZ integration also does not select a unique local geometric integrand among
integration-by-parts equivalents.

T001's finite-T GL96/GL128 check remains failed (relative error 0.6620693642,
absolute error 26.71978180); no finite-T calculation or repair occurred here.
No model, chemical potential, broadening, grid schedule or acceptance threshold
was changed to improve the outcome. Geometry, tomography, regression, neural
training, symbolic search, new holdouts and source-answer comparison were not
performed. `CHECKPOINT_DECISION.json` records the unmet signal gate explicitly.

## State, provenance and accounting

Top-level active_task_id was prospectively reconciled from MITS_DC_T003R3 to
ULRICH_NLHE_T003. latest_return_path first moved from the stale Mitscherling
report to the latest completed T002 report, then to this completed return.
scientific_status now reflects this inconclusive result. Exact before/after
values are logged in the pointer records and live workflow_pointer_history.
All previous per-task records and old state snapshots remain intact.

All 4191 prior output files and
170 preexisting qgeom source files are
hash-preserved. All 178 frozen execution sources/config/plan files
match. The old 107227 ledger bytes remain an unchanged prefix; all STARTED
events have terminal records. All eight subprocesses returned success; their
process status is distinct from the inconclusive scientific checkpoint result.

Task consumption: **6.420454000006/125 scientific/test seconds** in eight
commands, maximum 1.340614199988
seconds per command against a 35-second cap, zero repair cycles. Project
cumulative consumption: **721.286230000244/900 seconds**; remaining
**178.713769999756 seconds**. CPU only, two numerical thread limits, one worker.
Python 3.13.1, NumPy 2.2.2 and SciPy 1.15.3 were already available. No dependency
install, subagent, paid API, GPU, commit, push or merge occurred. Filesystem
packaging/static inspection is outside the defined numerical subprocess ledger.

The return contains the report, all required CSVs, full grid arrays, machine
metrics/decision, immutable freeze, code/diff, successful test output, exact
executed commands, versions, Git state, cache/source provenance, exposure
registry, pointer reconciliation, updated state and ledger, and SHA256 manifest.
Completed-source guards intentionally block automatic replay of this checkpoint.

## One proposed next task — not executed

Seek review of a separately bounded cancellation and absolute-error audit,
starting from these saved arrays, to determine what evidence would justify
interpreting a nonzero integrated coefficient. Any new signal criterion must
be independently justified and authorized prospectively; T003 remains
inconclusive under its original rule. No geometric tomography is authorized.
