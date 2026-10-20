# OPTICAL_T002 v1.0 — return report

**Status: FAILED.** The implementation and bounded execution are complete.
The fixed fresh-jet transfer gate failed after validation and reserved coefficient
checks passed. One longitudinal response has relative L2
**0.010472441653418518 (1.047244165%)**, above the strict
0.01 limit. The experiment stopped; OPT_F1/OPT_F2 remain unopened. This is a
scientific negative result, not an implementation exception to repair or permission
to change the experiment. No continuous-function acceptance is claimed.

## SOURCE — authorization and boundaries

Wen requested implementation of OPTICAL_T002_BLIND_FUNCTIONAL_HANDOFF.zip and
the matching standalone task, explicitly granting 300 more calculation seconds.
The two task copies are byte-identical. The original handoff, standalone copy,
hashes, preflight, applicable AGENTS.md and actual prior state/ledger are included.
The user's request authorizes only this checkpoint; the handoff's scientific
limits define its execution. The added project allocation raises the previous
600-second ceiling to 900, while retaining the tighter 75-second task cap,
25-second command cap, two threads, one worker and at most one repair.
All previous consumption (588.0948704001331
seconds) is retained. No repair was used.

No T002 attempt existed at preflight. The T001 jet bank, microscopic kernel,
geometry, common dataset builder, tomography and valid fixtures were reused.
The zero-center controls reuse earlier T001 coefficient tables. No historical
full task was rerun. No optical source-answer lookup, imported optical weight,
symbolic coefficient, neural training, new observable, nonlinear calculation,
dependency installation or GitHub publication occurred. Related identities and
earlier calibration are present in the historical context; PLAN.json explicitly
records this awareness. This is adherence to a restricted input protocol, not
a claim that the agent had no prior physics knowledge.

The unchanged starting kernel is the supplied interband q=0 optical tensor,
with both ordered pairs, +i prefactor, exp(-i omega t), eta=0.12, e=hbar=a=1,
mu=T=0 and filled lower/empty upper band. Targets are Re sigma_abs_xx and
Im sigma_abs_xy, with sigma_abs=(sigma+sigma dagger)/2. No contact, diamagnetic,
Drude or intraband contribution was added. Curvature keeps
A=i<u|du>, Omega_xy=i Tr(P[dPx,dPy]). This is not full conductivity.

## DERIVED — implementation and frozen design

The existing raw optical API, OpticalTensorObservable, grammar, band_state,
local_model, build_discovery_dataset and tomograph_coefficients are used directly.
Every target is solved with all six original columns: g_xx, g_yy, g_xy, Omega_xy,
v_lower_x_sq, v_upper_x_sq. There is no duplicate tomography solver or spline
learner. All coefficient values, including decoys and subset solutions, are saved.

The common continuous-function implementation now supports a generic serialized
invertible affine/asinh coordinate chart and LOG_FIXED_SIGN. The chart maps raw
(Delta,omega) to (asinh(Delta),asinh((omega-Delta)/0.12)); the spline applies
identity warp, so asinh is applied once. Raw domains are Delta=[1.8,8.2] and
omega=[0.35,7.4]. The supplied eta is checked against 0.12. Knots span the
declared chart image, not observed validation/final extrema. Charted coverage
uses declared domains plus the independent raw-rectangle guard; the legacy
observed-box policy remains the default. Signed-log eligibility, sign, scale
C0=exp(mean(log(abs(C)))), RMS and noise floor use TRAIN only. Serialization
preserves the sign and scale; old saved models load without migration.

The deterministic split contains 416 TRAIN (256 uniform, 128 focused, 32 edge
anchors), 96 VALIDATION (64+32), and 96 SPECTRAL_FINAL (64+32) points. Splits are
by spectrum, never by jet row. Scrambled Sobol streams use the six prescribed
seeds. Coordinate-only rejection/duplicate handling retains the first rounded
14-decimal pair and advances the same stream; every rejection is recorded.
The design, all point lists, two disjoint eight-jet subsets, original 16-jet bank,
and independent 16-jet bank with seed 20261031 were frozen before new labels.
Final-family analytic gap bounds were checked without eigenvalue/feature/label
exposure. No probe reselection, data-dependent sampling or changed threshold ran.

The tensor-product spline uses cubic degree, 12x20 basis functions, second
differences, the five prescribed penalties and two transforms. Training activity
uses contribution RMS > max(100*subset-noise RMS,1e-8*largest contribution RMS).
Its frozen inactive-test bound is max(100*TRAIN noise RMS,1e-7*largest TRAIN active
contribution RMS). The log floor is 100 times TRAIN coefficient half-bank
disagreement RMS per channel. The fixed q95/L2/larger-penalty/IDENTITY ordering
selects passing candidates on validation only. A later transfer failure does
not permit choosing a different saved candidate.

## MEASURED — integrity, tomography and function fits

All **10 generic test methods** passed: chart inverse/serialization/bounds and
single warp; signed-log positive/negative/sign-changing cases and restored scale;
inactive broadcasting; validation-independent fitted parameters and knots;
legacy model compatibility; missing-freeze and tampered-hash rejection;
transitive import audit with negative controls; and tiny saved Q1/DC/Xiang/T001
fixtures. Their original stdout/stderr is in the prepare-command directory.
This is a bounded suite, not unrestricted historical experiment discovery.

Of 1404 recorded numerical/provenance checks,
1403 passed and one aggregate fresh-jet gate failed.
All 1228 target/spectrum tomography cases (614 spectra including
six shifted-center controls) have full and both half ranks six. Maximum scaled
full/half condition is 11.4902690553,
below 100. Maximum physical label reconstruction relative L2 is
1.50965009488e-14 (limit 1e-10), and
maximum physical subset coefficient relative disagreement is
9.76016445774e-14 (limit 1e-8).
All 108 center-invariance entries passed; maximum tested error is
0. Significant coefficients
use relative error and numerical-zero coefficients absolute error; center=0
entries are explicitly marked as reused T001 measurements.

TRAIN activity selected g_xx for the longitudinal target and Omega_xy for the
Hall target. Ten other target/channel pairs are numerical zeros in predictions,
with their measured coefficients, activity/noise statistics and reserved
contribution checks retained. Activity was frozen before validation labels.
Both active functions selected LOG_FIXED_SIGN; no nonzero channel was supplied
by hand. The full path contains 20 fitted candidates:
15 are rejected, including
1 nonfinite candidate. The zero-penalty designs
have retained rank 217/240 and condition approximately 1.18e12; the rejected Hall
zero-penalty log candidate has nonfinite predictions. These outcomes are retained
with the original exclusion flags, not removed from the report or replaced.

| Target / coefficient | Transform | Penalty | Validation L2 | Validation q95 | Reserved L2 | Reserved q95 |
|---|---|---:|---:|---:|---:|---:|
| real_absorptive_xx / g_xx | LOG_FIXED_SIGN | 1e-09 | 0.461799% | 0.189257% | 0.135715% | 0.142827% |
| imag_absorptive_xy / Omega_xy | LOG_FIXED_SIGN | 1e-07 | 0.356019% | 3.975979% | 0.152129% | 3.717211% |

Validation limits are L2 <1%, q95 <5%, retained condition <=1e5 and finite,
sign-consistent log predictions. Reserved limits are L2 <1.5%, q95 <7.5%.
All active coefficient gates and all ten inactive contribution bounds passed.
The stabilized q95 denominator uses the frozen 1e-6 times TRAIN coefficient RMS.
The Hall reserved maximum pointwise error is
7.322224%; q95 is a percentile gate, not a
maximum-error guarantee. Surface samples are the 21x21 predeclared raw-domain
grid of predictions; they are not new response labels or evidence of acceptance.

## MEASURED — failed independent-jet transfer and chronology

The independent bank tested the first eight spectral-final points in frozen
lexicographic order. It used only the selected coefficients and independently
generated raw labels; no fresh-bank coefficient fit or tomography was performed.
Fifteen of sixteen target/spectrum blocks passed. The failure is:

- target: real_absorptive_xx; spectrum: spectral_final_073
- Delta=2.3749337181448937, omega=2.2711314004659653, eta=0.12
- response relative L2=0.010472441653418518; required strictly <0.01
- absolute pointwise RMS=0.015385728009307723
- raw reference norm=5.8766536089643857, well above the 1e-12 fallback

The Hall response at the same point has relative L2 0.009564967259009932 and
passes. All sixteen rows and both raw/structure/predicted-coefficient arrays are
saved. The longitudinal reserved coefficient maximum error at this point is
0.010472441653419028, consistent with the failed response. Passing aggregate
coefficient L2/q95 gates does not bound the error at every individual spectrum.
No hypothesis about a revised method was tested after this failure.

Freeze/event UTC order:

- spectral design: 2026-10-18T15:56:32.249747+00:00
- first new label batch (center control): 2026-10-18T15:56:56.413403+00:00
- activity freeze: 2026-10-18T15:56:59.835887+00:00
- validation labels: 2026-10-18T15:59:20.913567+00:00
- function-selection freeze: 2026-10-18T15:59:23.214946+00:00
- reserved spectral labels: 2026-10-18T15:59:49.614543+00:00
- independent-bank labels: 2026-10-18T15:59:50.998701+00:00

Selection hashes and payload hashes verify against events.jsonl. The selection
freeze includes the model parameters, raw kernel/channel/source hashes, all
point/split hashes, activity decisions, chart/knots, training/validation dataset
hashes, versions and accounting snapshot. The snapshot explicitly excludes its
then-running command and records its reserved timeout; final accounting is in
the ledger. No parameters or scientific source changed after freezing/execution.

There is **no OPTICAL_CONTINUOUS_FUNCTION_FREEZE.json** and no periodic response
table. OPT_F1/OPT_F2 were never evaluated for eigenvalues, features or labels.
Their periodic implementation is included but its numerical stage is unexecuted.
All 96 spectral-final points and eight independent-jet probes are now exposed
and cannot be reused as untouched evidence after tuning. Selection-frozen
functions remain inspectable through the raw-input API in MODEL_API_AND_RESULT.md;
they are not accepted as functional_learned or analytically_verified.

## MEASURED — accounting, code and preservation

| Actually executed stage | Status | Accounted wall seconds |
|---|---|---:|
| prepare | PASSED | 18.700778900 |
| train | PASSED | 11.911800500 |
| fit | PASSED | 9.137326300 |
| spectral_final | FAILED | 8.478430300 |

Total new consumption is **48.2283360000001 seconds** including interpreter
startup, imports, tests and scientific I/O. The prepare unittest timer alone was
0.672 seconds; the ledger conservatively accounts the entire process interval.
All commands used a 24-second timeout, below 25; total use is below 75. Observed
maximum peak process memory was 120770560 bytes
(memory limit advisory). AI usage is unavailable and is not fabricated.
Project use is **636.3232064001332/900 seconds**;
remaining 263.6767935998668. Task allowance remaining
is 26.7716639999999, but the scientific STOP prohibits
using it for further work. The ledger gained eight append-only events, including
the failed command, and has no unreconciled runs.

All 2337 pre-existing outbox files are byte-identical. Previous task
consumption, branches, scientific acceptance, calibration state and exposures
are unchanged. Only smooth_coeff.py, coverage.py and freeze.py changed among
pre-existing scientific source modules; the source snapshots and actual task
diff show these generic extensions. The 157 execution-source hashes still match.
Final documentation/state/packaging changes do not alter executed code.

Git remains on feature/two-band-workflow at
edca66cc4f58d46df071b1d411eeab4a939c902a, with prior uncommitted Xiang and T001
work preserved. This task's changes are uncommitted; no push or merge occurred.
code_changes.diff uses the actual pre-task dirty checkout, while the separately
labeled HEAD diff includes older edits. git diff --check passed. Exact code,
focused tests, earlier fixtures, command logs, raw arrays with shape/dtype/hash
metadata, candidates, selected functions, immutable freezes, versions, current
state, cumulative ledger and pre/post Git status are included. REPRODUCTION.md
lists the four commands actually run. Packaging and archive readback verification
use only saved bytes and the standard library; no new scientific test was run.

## UNVERIFIED — limits and review

Generalization to the two periodic Hamiltonians is unverified because its
prerequisite failed. No complete functional-discovery success, exact optical
identity, arbitrary-eta behavior, arbitrary-Hamiltonian guarantee, continuum
convergence, unique integrand or paper-answer agreement is established. The
fixed chart, supplied structures and fixed filling/broadening remain explicit
priors. The data support coefficient recovery and useful numerical interpolation
on the sampled domain, with a documented local transfer failure.

The one proposed next action is advisor review of this frozen negative result,
especially the relation between percentile selection and per-spectrum transfer.
Any revision needs a new scoped ticket and fresh reserved evidence. No revision,
new task, symbolic distillation or additional calculation is authorized here.
Stop after this packet.
