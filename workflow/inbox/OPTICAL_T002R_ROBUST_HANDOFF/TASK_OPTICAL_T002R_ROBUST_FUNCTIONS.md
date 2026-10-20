# OPTICAL_T002R — Robust optical coefficient-function recovery

**Version:** 1.0  
**State:** PROPOSED. Execute only after Wen forwards this task to local Codex.  
**Checkpoint:** Revision of failed `OPTICAL_T002`; **not** a new optical observable.  
**Requested return:** `OPTICAL_T002R_return.zip`.

## 0. Scientific decision and question

Prior T002 identified the active structural channels and learned numerical coefficient functions, but failed the strict independent-jet transfer criterion: one longitudinal spectrum had 1.047244% relative response error against <1%. The old coefficient-validation criteria controlled aggregate relative L2 and q95, not worst-case response error. The two final periodic Hamiltonians were never opened.

**One scientific question:** Can a generic, source-blind, bounded-resolution smooth-coefficient learner pass *uniform per-spectrum response validation* on fresh spectral points, then a new independent-jet test, and finally the still-untouched periodic Hamiltonians — using the **same raw microscopic Kubo observable**, **same six geometric/velocity channels**, **same coefficient-tomography engine**, and **no candidate optical energy formulas**?

A negative result is valid. Do not relax criteria or add arbitrary fits after a failed gate.

## 1. Information and exposure boundary

### Allowed microscopic input

Use only the unchanged T001/T002 pointwise optical current-current kernel to construct:

\[
Y_L(k,\omega)=\operatorname{Re}\sigma_{xx}^{\mathrm{abs}}(k,\omega),\qquad
Y_H(k,\omega)=\operatorname{Im}\sigma_{xy}^{\mathrm{abs}}(k,\omega).
\]

Retain its stated conventions: two bands, lower occupied, upper empty, \(q=0\), \(e=\hbar=a=1\), \(T=\mu=0\), Lorentzian regulator \(\eta=0.12\); the object is the **specified absorptive interband tensor**, not a claim to the full retarded optical conductivity.

The label backend may use H, microscopic current matrix elements, occupations and the specified frequency kernel. It must **not import geometric features or learned coefficients**.

### Geometric input

Keep exactly the previously frozen six structural channels, in the previous order:

```
[g_xx, g_yy, g_xy, Omega_xy, v_lower_x_sq, v_upper_x_sq]
```

Use the accepted spectral-projector/interband geometry backend. Do not manually delete any decoy column from tomography or condition/rank diagnostics. The existing TRAIN-only activity rule may be **recomputed from the new pooled TRAIN set** and frozen before validation fitting; do not impose the previously observed channel answers as a hard-coded mask. Report activity thresholds and noise floors.

### No answer contamination

No published geometric optical expression, paper identity/answer document, online post-failure formula, hand-coded coefficient evaluator, Lorentzian optical spectral weight, rational candidate, or exact coefficient table may enter training, candidate ranking or stopping. Do **not** forward `OPTICAL_T002_ONLINE_REVIEW.md` or any online-only formula note to a source-blind local implementer. Raw Kubo denominator information may still be used to define the existing invertible input chart; it is not the target formula.

**Previously exposed:** all T001/T002 calibration data and all 96 old T002 `spectral_final` configurations, including the failed independent-jet sample. They must not count as fresh evidence. They may be inspected only as historical diagnostics; no candidate-selection rule in this ticket may depend on their measured errors.

**Still sealed:** `OPT_F1` and `OPT_F2` as specified in the original T002 frozen configuration. Do not rename, replace or pre-evaluate them.

This experiment is historically not blind to the earlier failed transfer; it is *algorithmically* source-blind and uses genuinely new reserved evidence.

## 2. Reuse existing repository code

Inspect the current Git checkout and task ledger before changes. Preserve all T002 work and STOP evidence unchanged. Make an independent `OPTICAL_T002R` work/outbox namespace, config and freeze files; never remove or bypass the T002 stop.

Reuse the already implemented components:

| Existing module | Role in revision |
|---|---|
| `qgeom.observables.optical` | Unchanged raw current-current Kubo label |
| `qgeom.benchmarks.optical_tensor.observable` | Existing optical adapter, no new kernel |
| `qgeom.benchmarks.optical_tensor.structures` | Exact existing six channel definitions |
| `qgeom.discovery.pipeline.build_discovery_dataset` | Generic sampling/data representation |
| `qgeom.discovery.tomography.tomograph_coefficients` | Generic full/half design coefficient solve |
| `qgeom.discovery.coordinate_charts.AffineMonotoneChart` | Existing source-side \((\Delta,\omega)\) chart |
| `qgeom.discovery.smooth_coeff.fit_coefficient_function`, `ContinuousCoefficientFunction`, `ContinuousCoefficientModel` | Generic spline fitting and serialization |
| `qgeom.validation.metrics`, `coverage`, `freeze`, `provenance` | Metric calculations, coverage, immutable gates and hashes |
| `qgeom.benchmarks.optical_tensor.final_models` | Already sealed OPT_F1/OPT_F2 definitions |

The existing fitter returns a candidate path and the candidate frozen specifications. Extend it **generically** (e.g. optional response-level validation callback / candidate-pool accessor), not by creating another optical-specific spline optimizer. Preserve existing callers and serialized T003R3/T002 models. An optical-specific orchestration/config module is allowed; a second tomography or coefficient-regression solver is not.

All changes under `qgeom/discovery` or `qgeom/validation` require `GENERIC_API_CHANGE_JUSTIFICATION.md` plus generic synthetic tests. Keep Q1, Mitscherling, Xiang and Optical T001 smoke tests passing.

## 3. Freeze a completely new spectral design before any new labels

Raw coordinate region and microscopic conditions **unchanged**:

```
Delta in [1.8, 8.2]
omega in [0.35, 7.4]
eta = 0.12
E_lower = -Delta/2, E_upper = +Delta/2
```

Use deterministic scrambled 2D Sobol sequences per stratum, a bounded pre-generated stream and coordinate-only duplicate rejection. The seed table and all point lists must be written, hashed and frozen **before observing any T002R raw labels**. Never change a seed or add a new point after inspecting an error.

**TRAIN:** reuse all 416 original T002 TRAIN coefficient-table rows and all 96 original T002 VALIDATION rows as *previously exposed training data*, after hash/provenance verification. Add **224 new TRAIN spectral points**:

- 96 uniform on the original full \((\Delta,\omega)\) rectangle, seed `20261121`;
- 64 resonance-focused with \(\Delta\in[2,6.8]\) and \(\delta=\omega-\Delta\in[-0.72,0.72]\), seed `20261122`;
- 64 tightly focused with the same gap interval and \(\delta\in[-0.24,0.24]\), seed `20261123`.

Total TRAIN = **736** spectral points (512 reused + 224 new), plus the pre-existing original training boundary anchors already included in the 416 count. Old reserved T002 spectral data are NOT added to training.

**Fresh VALIDATION:** 128 newly frozen points: 48 uniform (seed `20261124`), 40 broadly focused (seed `20261125`), 40 tightly focused (seed `20261126`). They must be distinct from all old and new TRAIN points and from every old exposed reserved point.

**Fresh SPECTRAL_FINAL:** 96 never-before-measured spectral points: 32 uniform (seed `20261127`), 32 broadly focused (seed `20261128`), 32 tightly focused (seed `20261129`). They remain unavailable until model-selection freeze. Predetermine **24** spectral-final points for a later independent-jet test: first eight deterministic stream indices within each of the three strata. Freeze that selection without reading any labels.

Reject outside-domain points by a deterministic coordinate-only rule and consume the next point of that stratum's frozen Sobol stream. Preserve every rejection and its reason. No data-dependent replacement/resampling.

Use the original T001 frozen 16-jet tomography design for all new TRAIN, VALIDATION and SPECTRAL_FINAL coefficient measurements. Keep its full-bank and disjoint half-bank tests. Use **a new independent 16-jet bank, seed `20261204`, frozen before labels**, only for the later fresh-jet transfer test. Its construction must not depend on the known optical answer.

## 4. Numerical calibration / tomography gates

For every newly measured spectrum and each target, require:

```
full design rank = 6
both disjoint half-design ranks = 6
maximum scaled full/half condition <= 100
raw-label reconstruction relative L2 <= 1e-10
full-vs-half coefficient discrepancy <= 1e-8
```

Use existing frozen near-zero absolute-error fallbacks. Fail/stop on any broken physical/linear-algebra gate; do not remove hard samples.

New TRAIN and VALIDATION tomography labels may be calculated before model fitting. SPECTRAL_FINAL labels and independent-jet labels must be inaccessible before selection freeze. Check phase/gauge, raw optical tensor and spectral-projector geometry using the already accepted small control fixtures; do not rerun old physics grids for convenience.

## 5. Generic smooth-function candidates — bounded, fixed path

Keep the original invertible source-side chart:

\[
x_1=\Delta/E_0,\quad x_2=(\omega-\Delta)/\eta,\quad
u_i=\operatorname{asinh}(x_i),\quad E_0=1.
\]

Use only raw \((\Delta,\omega)\) at the public API. No paper-derived spectral weights or explicit rational functions. Do not apply the warp twice. Preserve coverage on the whole declared raw rectangle and serialize chart/domains/knots exactly.

For each TRAIN-selected active structural coefficient, compare the **same generic cubic tensor-product B-spline** at these predeclared resolutions:

```
number of basis functions (u1,u2):
    (12, 20)   # previous resolution control
    (14, 24)
    (16, 28)
```

For each resolution compare the following exact, bounded smoothness path:

```
lambda_s = [1e-9, 1e-7, 1e-5]
```

For each pair compare the generic target transforms:

```
IDENTITY
LOG_FIXED_SIGN  # only if every TRAIN coefficient is one nonzero sign
```

Total maximum candidates per active coefficient = **18**. Fit independent coefficients using the existing generic solver, training-only scales/transform/noise floors, second-difference smoothness penalty, deterministic numerical linear algebra, and condition number <= `1e5`. Do not add more resolutions, change knots by hand, expand the lambda path, or tune the chart after inspecting validation/final failures.

When generic implementation allows chunked/cached candidate fits, cache each resolution's candidate path; splitting computation into accounted commands is preferable to exceeding the per-command limit. If the largest resolution cannot fit resource limits, preserve the failed attempt and report `BUDGET_STOP`/`BLOCKED` — do not silently omit it and still claim the original path was tested.

## 6. Fix the model-selection flaw: direct response-level worst-case validation

Keep the existing coefficient relative L2, absolute RMS, stabilized q95, and maximum errors as *reported diagnostics*, but do not select by q95 alone.

At each of the **128 new VALIDATION spectra**, use its original unscaled 16-jet six-channel structural matrix \(G_j\) and Kubo label vector \(y_{t,j}\) for target \(t\). Reconstruct the predicted response from the candidate coefficient vector (training-inactive channels represented by their predeclared numerical-zero model):

\[
\widehat y_{t,j}=G_j\widehat C_t(\Delta_j,\omega_j).
\]

Compute the **per-spectrum physical response error**

\[
R_{t,j}=\frac{\|\widehat y_{t,j}-y_{t,j}\|_2}{\|y_{t,j}\|_2},
\]

when \(\|y_{t,j}\|_2\ge\epsilon_t\). For near-zero response use absolute error \(\|\widehat y-y\|_2\) and compare to `0.008 * epsilon_t`, never divide by a nearly zero reference. The fixed floor is

\[
\epsilon_t=10^{-10}\times\operatorname{median}_{j\in\mathrm{TRAIN}}\|y_{t,j}\|_2.
\]

The floor is calculated strictly on TRAIN and frozen before using VALIDATION.

**Eligibility for a full candidate model requires:**

```
all 128 validation spectra x both targets satisfy R < 0.008
 (or corresponding absolute near-zero gate)
per-target equal-spectrum RMS(R) < 0.004
all source-independent tomography/coverage/sign/KKT/conditioning gates pass
no suppressed/removed validation failures
```

The candidate list is a Cartesian combination of per-coefficient spline candidates, but do **not** materialize an unbounded combinatorial search. Because activity is determined on TRAIN and only the two previously observed targets are fitted, evaluate the bounded per-target coefficient candidate paths independently against the complete corresponding response and inactive-channel reconstruction. If unexpected extra active channels appear, stop for advisor review rather than implicitly allowing an exponential product search.

Select among eligible candidates per target by: (i) smallest **maximum** validation \(R_{t,j}\); (ii) smallest equal-spectrum RMS; (iii) smaller total spline parameter count; (iv) larger smoothness \(\lambda_s\); (v) lexical transform name as a deterministic final tie. Freeze the entire function set before final exposure.

No candidate passing the fixed validation gates => preserve negative result and STOP. Do not change the 0.8% requirement to 1%, remove a resonance point, use the previous failed spectrum for tuning, or continue to SPECTRAL_FINAL.

## 7. Selection freeze and reserved spectral/jet transfer

Write immutable `OPTICAL_T002R_SELECTION_FREEZE.json` after VALIDATION selects the model. Record the full new spectral design, past-exposure registry, old/added TRAIN hashes, fresh VALIDATION hashes, raw kernel and structure hashes, activity/noise thresholds, chart/domains/knots, every tested candidate and metric, selected transforms/resolutions/penalties/coefficients/scales, code/dependency versions, accounting snapshot and absence of final exposure.

Only then evaluate the 96 genuinely fresh SPECTRAL_FINAL spectra using the original T001 16-jet bank, with no refitting. Require:

```
for each target: spectral coefficient relative L2 < 1.0%
for every new final spectrum & target: raw reconstructed response R < 1.0%
(training-defined near-zero absolute fallback applies)
inactive-channel contribution remains within original T002 training-only noise gate
```

The coefficient tests are on held-out values; the response test is computed on the same coefficient-tomography design. Record every case, including failures. Stop at the first failure without opening an independent-jet bank or periodic model.

Next, on the **24 predesignated SPECTRAL_FINAL spectra**, evaluate new raw-Kubo response labels from the **new 16-jet bank seed `20261204`**; do not tomograph/refit coefficients using this bank. Require:

```
for each of 24 x 2 target/response blocks: R < 1.0%
equal-block RMS < 0.5%
```

Keep absolute errors and reference norms. If failure, stop and preserve OPT_F1/F2 as untouched. All 96 final spectra are now exposed once this stage begins, regardless of result.

If all pass, write immutable `OPTICAL_T002R_CONTINUOUS_FUNCTION_FREEZE.json` with status `functional_learned`. Do not label it `analytically_verified`.

## 8. Final sealed periodic-model test

Only after successful function freeze, evaluate exactly the **same unopened OPT_F1 and OPT_F2** from T002's frozen config and source hashes. Do not alter their parameters, models, grid, observable, or frequency list.

```
models: OPT_F1, OPT_F2
N = 32 periodic Brillouin grid
omega = [1.35, 2.45, 3.7, 5.1, 6.6]
eta = 0.12
both optical targets L and H
```

Use the raw optical kernel to generate pointwise reference labels and the spectral-projector backend to evaluate all six structures; then use **frozen coefficient functions only**, with no correction from the final data. Check predictions are within the raw chart domain; do not clip or extrapolate.

Require:

```
all 20 model/frequency/target blocks relative L2 < 1.0%
equal-block RMS of all 20 errors < 0.5%
```

For nearly zero reference norms use the same training-defined absolute fallback and report it explicitly. No post-test fitting, frequency selection, model replacement, or tolerance adjustment. OPT_F1/F2 become exposed after first response/feature evaluation, even on failure.

## 9. Generic package and tests

Implement the generic **validation response-error evaluator / candidate-selection hook** in shared discovery/validation code. It must accept arbitrary labels, structural matrices, coefficient prediction arrays and grouped sample IDs; it must not import `optical_tensor` or encode an optical coefficient formula.

Benchmark adapter may define only new point generation, target names and the staged handoff configuration. Reuse `tomograph_coefficients`, `AffineMonotoneChart`, `SmoothCoefficientTableModel`, `ContinuousCoefficientFunction`, `CoverageGuard`, `freeze_record`, and existing optical kernels. Keep old LASSO functionality unchanged.

Add generic synthetic tests for:

1. a coefficient function with acceptable aggregate L2/q95 but **one large pointwise response error** is rejected by the max-response gate;
2. correct train-only near-zero norm fallback;
3. deterministic selection order and smaller-model tie-breaking;
4. chart/domain and spline round-trip across all candidate basis counts;
5. frozen design prevents fresh validation/holdout/final access at wrong stages;
6. T002 STOP remains immutable and does not prevent registering a *separate* T002R task;
7. old exposed `spectral_final` IDs never appear in a new reserved split;
8. benchmark-to-core import boundaries remain clean;
9. Q1/Mitscherling/Xiang/T001 small golden tests are unchanged.

## 10. Computational budget and stop policy

The last reviewed ledger shows:

```
current numerical cumulative = 636.3232064001332 s
current numerical project ceiling = 900 s
remaining under ceiling = 263.6767935998668 s
```

That extension to 900 s is recorded by the prior return. **Read and reconcile the local authoritative state and ledger first.** If it differs, preserve the higher consumption, flag the discrepancy, and use the smaller actually available remaining budget; never reset the ledger.

Authorize **one new scientific task**:

```
OPTICAL_T002R scientific-command total <= 120 s
per scientific command <= 35 s
cumulative project ceiling stays <= 900 s
threads <= 2
workers = 1
repair cycles after first execution <= 1
no paid APIs / no subagents / no dependencies installed without separate permission
```

These are ceilings, **not runtime estimates**. Conserve budget with cached T002 TRAIN/VALIDATION arrays, no unnecessary old calibration runs, and staged stop gates. If a command cannot complete within its limit, record the timeout/consumption and return partial evidence rather than running unbounded retries. Preserve all prior failed attempts in the cumulative ledger.

The task must not begin if another local task is active or if the source/ledger state cannot be reconciled. This handoff is **not** GitHub-push authorization.

## 11. Required return packet

Return exactly `OPTICAL_T002R_return.zip`, containing:

- `report.md`: source/derived/measured/proposed distinctions; status `READY_FOR_REVIEW`, `FAILED`, `BLOCKED`, or `BUDGET_STOP`;
- `OPTICAL_T002R_SPECTRAL_DESIGN_FREEZE.json` and complete new point/split tables;
- exposure ledger demonstrating old 96 spectral finals and old independent-bank points are historical only;
- training/validation tomography checks, source hashes and cache provenance;
- complete fixed candidate path (not only winning models), pointwise/worst/RMS error tables;
- `OPTICAL_T002R_SELECTION_FREEZE.json` if validation passes;
- all new 96 spectral-final metrics if gate opens;
- new-bank 24 x 2 transfer errors if gate opens;
- `OPTICAL_T002R_CONTINUOUS_FUNCTION_FREEZE.json` if both transfer gates pass;
- OPT_F1/OPT_F2 response errors if reached, with permanent-exposure record;
- changed code or reviewable git diff, generic API justification, source mapping, tests and exact commands/logs;
- updated source manifest, resource/accounting ledger, git status, failures/uncertainties.

Stop after packaging; do not start nonlinear magnetization, symbolic distillation, or another optical experiment.

## 12. Scientific success claim

A full pass would support:

> From independently computed pointwise optical current-current Kubo data, a reusable tomography + robust smooth-coefficient pipeline identified a compact geometric structural decomposition, recovered frequency/gap-dependent *numerical* coefficient functions without supplied analytical energy weights, and predicted fresh response probes and new periodic Hamiltonians within predeclared errors.

It would **not** establish uniqueness for an unrestricted geometry grammar, a theorem for arbitrary two-band Hamiltonians, the exact symbolic functional form, arbitrary \(\eta\), or the full physical conductivity beyond the specified tensor.
