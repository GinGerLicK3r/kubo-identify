# OPTICAL_T002R v1.0 — robust functional revision

**Status: FAILED at fresh validation.** All 36 prescribed candidates were fitted
and evaluated. Six of 18 longitudinal candidates passed; **none of 18 Hall
candidates passed**. The best Hall maximum response error is
**2.134957533%**, exceeding the strict **0.8%** limit.
Its equal-spectrum RMS is 0.306149505% (limit <0.4%).
The implementation is complete through the authorized stop. No selection freeze,
reserved spectral response, independent-jet response or periodic response exists.
The 96 new reserved spectra, 24 new-bank probes and OPT_F1/OPT_F2 remain sealed.

## SOURCE — task and evidence boundaries

Wen forwarded OPTICAL_T002R_ROBUST_HANDOFF.zip and requested implementation.
This authorizes the bounded v1.0 revision, not the handoff's broader scientific
ambitions or any next experiment. All input member hashes verified; the supplied
ticket/config are preserved. The live ledger exactly matched the reviewed
636.3232064001332/900 seconds, with no
unreconciled run, competing active task or existing T002R attempt. The independent
namespace, 120-second task ceiling, 35-second command limit, two threads, one
worker and one-repair ceiling were registered without resetting any consumption.

No published optical geometric answer, online-only review, rational/Lorentzian
coefficient candidate, symbolic coefficient, or old reserved coefficient/error
entered fitting or ranking. The historical T002 failure is known; this is an
algorithmically restricted prospective revision, not a pristine blind first
attempt. Related physics and previous calibration exist in the conversation.
The fixed source-side affine/asinh chart and supplied structures remain explicit
priors, not learned choices or optical energy-weight formulas.

The starting observable is exactly the preserved interband q=0 current-current
Kubo tensor, both ordered pairs, +i prefactor, exp(-i omega t), eta=0.12,
e=hbar=a=1, mu=T=0, occupied lower/empty upper band. Targets remain Re sigma_abs_xx
and Im sigma_abs_xy. There is no contact, Drude or intraband extension and no
claim about full optical conductivity. The label module still has no geometric
or learning import path. All six original columns remain in tomography:
g_xx, g_yy, g_xy, Omega_xy, v_lower_x_sq, v_upper_x_sq. The original projector
and curvature convention is unchanged.

## DERIVED — implementation and prospective design

The existing build_discovery_dataset, tomograph_coefficients, coordinate chart,
SmoothCoefficientTableModel and ContinuousCoefficientFunction are reused.
No spline or tomography solver was copied. A generic grouped-response evaluator
accepts arbitrary labels, structures, coefficient predictions and group IDs;
a generic post-fit callback reranks serialized candidates without mutating
legacy callers. The benchmark contains sampling/stage orchestration only.
The source map and generic API justification describe the boundaries.

TRAIN pools the old 416 TRAIN and 96 VALIDATION spectra, explicitly relabeled
previously exposed training evidence, with 224 new points: 96 uniform, 64 broad
detuning, 64 tight detuning. Original 32 boundary anchors are already in the
416 and were not duplicated. Fresh VALIDATION has 48/40/40 points; fresh
SPECTRAL_FINAL has 32/32/32, totaling 128 and 96. All nine Sobol seeds match the
ticket. Each stream pre-generates 2048 points, rejects only out-of-domain or
rounded-14-coordinate duplicates, and consumes the next same-seed point.
All old T001/T002 coordinates, including the old 96 reserved points, are excluded
from new samples. Rejections and consumed indices are saved. No point is selected
or replaced using an error. New-bank seed is 20261204; the first eight accepted
stream indices of each final stratum predetermine the 24 probes before labels.

The frozen raw rectangle is Delta=[1.8,8.2], omega=[0.35,7.4]. The unchanged chart
is (asinh(Delta),asinh((omega-Delta)/0.12)); the spline uses identity warp after
the chart. Fixed cubic basis counts are 12x20, 14x24 and 16x28. Each uses exactly
penalties [1e-9,1e-7,1e-5] and IDENTITY/LOG_FIXED_SIGN, totaling 18 per active
coefficient. All resolutions were completed; no failed or slow fit was omitted.
Knots span declared chart domains. Signed-log scale/sign/noise statistics,
normalization and activity use pooled TRAIN only.

Training activity is recomputed from all six channels with the original rule
A > max(100*N,1e-8*max A). Log noise floor is 100 times pooled TRAIN half-bank
coefficient-disagreement RMS. Inactive reserved bounds retain the original
max(100*TRAIN contribution noise,1e-7*largest TRAIN active contribution) rule.
Exactly one channel per target is permitted; an unexpected extra active channel
would stop before any combinatorial search. Measured activity again identifies
g_xx and Omega_xy, without a hard-coded support mask.

The target-specific response floor is 1e-10 times the median TRAIN response norm:
{"imag_absorptive_xy": 1.0052340743545683e-11, "real_absorptive_xx": 1.3932414348178154e-11}. Near-zero references
use an absolute norm gate against the stage fraction times this frozen floor;
their equal-group aggregation score is absolute error/floor, never division by
the tiny reference norm. That convention was declared in PLAN before data.
All actual validation groups are above their floor. KKT <1e-10 reuses the existing
generic dependency-selector tolerance; condition <=1e5, finiteness, log sign and
raw coverage remain required. Coefficient L2/q95 flags are retained diagnostics
and never filter the new response-selected path.

Candidates must satisfy every validation response error <0.008 and equal-spectrum
RMS <0.004. Ordering is smallest maximum error, smallest RMS, fewer parameters,
larger penalty, then lexical transform. All target paths are independently
evaluated against the complete six-channel response including inactive zeros.
The absence of a Hall candidate stops the complete model, despite longitudinal
success. The partial longitudinal entry in validation_selection.json is not a
model-selection freeze or permission to inspect final data.

## MEASURED — integrity and tomography

All **nine generic tests** passed in 0.320 seconds internally. They test hidden
pointwise failure despite aggregate coefficient success, the TRAIN-only floor,
absolute near-zero fallback, deterministic ordering/smaller-model ties/KKT reject,
serialized chart/spline predictions for every basis count, missing-stage access,
immutable original T002 STOP and separate registration, disjoint old/new splits,
transitive import negative controls, unchanged tiny Q1/DC/Xiang/T001 fixtures and
legacy model loading, plus the accepted small raw/projector gauge fixture.
These are bounded implementation checks, not reruns of historical experiments.

The two reused NPZ files passed byte hashes, spectral point-list hash, original
jet bank hash and every recorded raw/geometry/builder provenance hash. Pooled
row order was verified against the frozen manifest. No old training or validation
labels were recomputed. All 704 new target/spectrum tomography
cases (224 TRAIN +128 VALIDATION, two targets) passed full and both half ranks
six. Maximum scaled full/half condition is
11.4902690553; maximum physical
reconstruction relative L2 is 1.05476381377e-14;
maximum full-vs-half physical coefficient discrepancy is
3.49996904353e-14. Limits are
100, 1e-10 and 1e-8. Original half-vs-half checks are also retained. All six
coefficient values and scales are saved, including numerical decoys.

There are 753 saved numerical/provenance checks: 752
pass and the joint robust-selection check fails. All 36 candidate fits are
numerically eligible. Maximum KKT residual is
1.997470511e-15, and maximum retained condition is
24445.0022442. There were no nonfinite
fits, missing resolutions, repairs or silently discarded observations.

## MEASURED — complete fixed candidate comparison

The table reports per-spectrum physical response errors on the 128 new validation
spectra. All 4608 candidate/spectrum rows, absolute errors,
norms, fallback flags and coefficient diagnostics are in the machine-readable
tables. These errors are not periodic-model results.

| Target | Basis | Transform | Penalty | Maximum response error | Equal-spectrum RMS | Fixed gates |
|---|---|---|---:|---:|---:|---|
| real_absorptive_xx | 12x20 | IDENTITY | 1e-09 | 3.732964% | 0.896320% | FAIL |
| real_absorptive_xx | 12x20 | IDENTITY | 1e-07 | 3.560633% | 0.791073% | FAIL |
| real_absorptive_xx | 12x20 | IDENTITY | 1e-05 | 13.252650% | 2.052511% | FAIL |
| real_absorptive_xx | 12x20 | LOG_FIXED_SIGN | 1e-09 | 0.129664% | 0.041836% | PASS |
| real_absorptive_xx | 12x20 | LOG_FIXED_SIGN | 1e-07 | 0.480253% | 0.065580% | PASS |
| real_absorptive_xx | 12x20 | LOG_FIXED_SIGN | 1e-05 | 1.218736% | 0.240859% | FAIL |
| imag_absorptive_xy | 12x20 | IDENTITY | 1e-09 | 17.963298% | 2.206361% | FAIL |
| imag_absorptive_xy | 12x20 | IDENTITY | 1e-07 | 6.892721% | 1.334288% | FAIL |
| imag_absorptive_xy | 12x20 | IDENTITY | 1e-05 | 13.737446% | 2.394003% | FAIL |
| imag_absorptive_xy | 12x20 | LOG_FIXED_SIGN | 1e-09 | 9.243786% | 1.149315% | FAIL |
| imag_absorptive_xy | 12x20 | LOG_FIXED_SIGN | 1e-07 | 9.739934% | 1.358392% | FAIL |
| imag_absorptive_xy | 12x20 | LOG_FIXED_SIGN | 1e-05 | 8.621937% | 1.443157% | FAIL |
| real_absorptive_xx | 14x24 | IDENTITY | 1e-09 | 11.543146% | 1.142541% | FAIL |
| real_absorptive_xx | 14x24 | IDENTITY | 1e-07 | 2.306039% | 0.308295% | FAIL |
| real_absorptive_xx | 14x24 | IDENTITY | 1e-05 | 11.727373% | 1.430212% | FAIL |
| real_absorptive_xx | 14x24 | LOG_FIXED_SIGN | 1e-09 | 0.153167% | 0.032028% | PASS |
| real_absorptive_xx | 14x24 | LOG_FIXED_SIGN | 1e-07 | 0.259072% | 0.044534% | PASS |
| real_absorptive_xx | 14x24 | LOG_FIXED_SIGN | 1e-05 | 0.966769% | 0.187952% | FAIL |
| imag_absorptive_xy | 14x24 | IDENTITY | 1e-09 | 15.754722% | 1.638878% | FAIL |
| imag_absorptive_xy | 14x24 | IDENTITY | 1e-07 | 4.210000% | 0.491779% | FAIL |
| imag_absorptive_xy | 14x24 | IDENTITY | 1e-05 | 12.154246% | 1.545400% | FAIL |
| imag_absorptive_xy | 14x24 | LOG_FIXED_SIGN | 1e-09 | 7.381867% | 1.170063% | FAIL |
| imag_absorptive_xy | 14x24 | LOG_FIXED_SIGN | 1e-07 | 7.181476% | 1.141961% | FAIL |
| imag_absorptive_xy | 14x24 | LOG_FIXED_SIGN | 1e-05 | 6.649327% | 1.226171% | FAIL |
| real_absorptive_xx | 16x28 | IDENTITY | 1e-09 | 2.933861% | 0.314172% | FAIL |
| real_absorptive_xx | 16x28 | IDENTITY | 1e-07 | 2.120711% | 0.274977% | FAIL |
| real_absorptive_xx | 16x28 | IDENTITY | 1e-05 | 6.140977% | 1.024357% | FAIL |
| real_absorptive_xx | 16x28 | LOG_FIXED_SIGN | 1e-09 | 0.188430% | 0.024692% | PASS |
| real_absorptive_xx | 16x28 | LOG_FIXED_SIGN | 1e-07 | 0.251582% | 0.046995% | PASS |
| real_absorptive_xx | 16x28 | LOG_FIXED_SIGN | 1e-05 | 0.925288% | 0.173851% | FAIL |
| imag_absorptive_xy | 16x28 | IDENTITY | 1e-09 | 5.335043% | 0.510223% | FAIL |
| imag_absorptive_xy | 16x28 | IDENTITY | 1e-07 | 2.134958% | 0.306150% | FAIL |
| imag_absorptive_xy | 16x28 | IDENTITY | 1e-05 | 6.615020% | 1.108526% | FAIL |
| imag_absorptive_xy | 16x28 | LOG_FIXED_SIGN | 1e-09 | 5.720556% | 0.780153% | FAIL |
| imag_absorptive_xy | 16x28 | LOG_FIXED_SIGN | 1e-07 | 4.802683% | 0.778935% | FAIL |
| imag_absorptive_xy | 16x28 | LOG_FIXED_SIGN | 1e-05 | 5.720275% | 1.166068% | FAIL |

The selected longitudinal-only diagnostic is 12x20 LOG_FIXED_SIGN, lambda=1e-9,
maximum 0.129664356%, RMS 0.041836200%.
The best rejected Hall diagnostic is 16x28 IDENTITY, lambda=1e-7. Its coefficient
L2 is 0.178802287% and q95 0.571791990%,
but four response spectra exceed 0.8%:

| Spectrum ID | Delta | omega | Response error | Absolute norm error | Reference norm |
|---|---:|---:|---:|---:|---:|
| T002R_validation_uniform_005 | 8.13275347948 | 7.20535160606 | 2.134958% | 0.000815423627583 | 0.038193903866 |
| T002R_validation_uniform_017 | 5.14944944382 | 6.73289721739 | 1.038361% | 0.00021412289213 | 0.0206212291407 |
| T002R_validation_uniform_027 | 2.10548152328 | 6.98482846129 | 1.642611% | 6.35517102222e-05 | 0.00386894519351 |
| T002R_validation_tight_focus_020 | 6.67431768924 | 6.81339988664 | 1.015563% | 0.0122919392562 | 1.21035769727 |

These are validation diagnostics only; no alternative was selected after a
final-test exposure. The result demonstrates the distinction between aggregate
coefficient error and a uniform response requirement. It does not establish
which change would fix the Hall approximation; no extra candidate or adaptive
refinement was tried. Every rejected model and its original parameter vector
is retained. CANDIDATE_API.md illustrates raw-variable inspection without
presenting a rejected function as accepted.

## MEASURED — freeze chronology and sealed data

The spectral design was frozen at
2026-10-18T17:01:32.721714+00:00; new TRAIN label
exposure began at 2026-10-18T17:01:33.103343+00:00. The pooled-TRAIN activity/floor
freeze was written at 2026-10-18T17:01:34.601671+00:00; new
VALIDATION exposure began at 2026-10-18T17:01:41.138207+00:00. Both file and
payload hashes match the saved event log. The fixed model path was complete
before the failed selection command. No source or model settings changed after
execution began.

No OPTICAL_T002R_SELECTION_FREEZE.json or continuous-function freeze exists.
No new SPECTRAL_FINAL coefficients/responses, new independent-jet labels or
OPT_F1/OPT_F2 eigenvalues/features/responses were evaluated. Later-stage code is
present but unexecuted; its numerical behavior is not validated by this return.
Only analytic final-family bounds were checked, using unchanged sealed model
definitions. All 96 fresh final coordinates and 24 probe IDs remain reserved.
The 224 new TRAIN and 128 new VALIDATION points are now exposed. The old T002
96 final points and eight old-bank probes retain their historical exposure
status and were not used to fit, rank or stop T002R candidates.

## MEASURED — resource ledger and preservation

| Executed stage | Status | Accounted seconds |
|---|---|---:|
| prepare_train | PASSED | 4.127742400 |
| validation | PASSED | 2.285433100 |
| fit_12x20 | PASSED | 1.861090400 |
| fit_14x24 | PASSED | 1.992294300 |
| fit_16x28 | PASSED | 2.235095200 |
| select | FAILED | 1.581377000 |

Total scientific/test subprocess consumption is **14.0830324000563 seconds**,
including startup, imports and I/O, below the 120-second cap. All commands used
34-second timeouts, below the 35-second limit, and ran serially with two threads
and one worker. Peak recorded process memory was
123289600 bytes (advisory memory limit).
No dependency was installed. Python 3.13.1, NumPy 2.2.2 and SciPy 1.15.3 were
already available. AI usage is unavailable and is not fabricated.

The append-only cumulative ledger advanced from
636.3232064001332 to
**650.4062388001895/900 seconds**, leaving
**249.5937611998105 seconds**. The task has
105.9169675999437 nominal seconds left, but the scientific
STOP prohibits further calculations. Twelve new ledger events include all six
starts and outcomes, including the failure. There are no unreconciled runs.

All 2831 protected files across previous outboxes and the complete
T002 work directory are byte-identical. All historical task consumption,
scientific acceptance, branches, prior calibration records and exposures are
preserved. Among pre-existing scientific modules only smooth_coeff.py changed,
by adding the generic callback accessor; its old fit/predict implementation and
serialized models remain intact. All 163 executed-source hashes match.
Only documentation, state and packaging were finalized after execution.

Git HEAD remains edca66cc4f58d46df071b1d411eeab4a939c902a on
feature/two-band-workflow. Existing dirty Xiang/T001/T002 work is preserved;
new changes are uncommitted. code_changes.diff is relative to the actual
pre-task dirty checkout. The separately labeled HEAD diff includes older edits.
git diff --check passed. No GitHub push or merge occurred.

The packet contains actual source/diff, tests and original combined logs, six
executed commands, complete candidate specifications and metrics, arrays and
shape/dtype/hash metadata, old-cache provenance, immutable design/activity
records, exposure chronology, source mapping, generic API justification,
versions, pre/post Git status, current state and cumulative ledger. Packaging
uses standard-library saved-byte processing only. All archive members are
hash-verified on readback; this is archive integrity, not scientific acceptance.

## PROPOSED — review and unresolved limits

The one proposed next action is advisor review of the complete negative result
and its maximum-error diagnostics. No follow-up calculation is authorized.
The fixed trial does not prove whether another generic representation, training
design or loss would succeed. Periodic generalization, fresh final accuracy,
an exact symbolic identity, arbitrary eta, unrestricted geometry grammars,
arbitrary two-band Hamiltonians and full physical conductivity remain unverified.
A numerical coefficient fit and a successful implementation suite are not an
analytical proof. Any later redesign needs its own scoped ticket and unchanged
historical evidence; stop after this packet.
