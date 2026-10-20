# OPTICAL_T003_METHOD_DEV v1.0 — rational method-development return

**Status: FAILED.** The full fixed comparison is implemented and executed.
None of the 14 new Hall candidates met the exposed-development targets.
The best new method, **rational_A2_LOG_FIXED_SIGN_ridge1e-06**, has maximum physical response
error **8.029332190%** and equal-spectrum RMS
**1.797662313%**. It is worse than the unchanged Hall spline
(maximum 2.134957533%, RMS 0.306149505%).
The required development targets were <0.8% maximum and <0.4% RMS. No method
was nominated. All reserved spectra, independent jets and OPT_F1/OPT_F2 remain
sealed; zero new Kubo, geometric-feature or Hamiltonian evaluations occurred.

## SOURCE — authorization and information boundaries

Wen forwarded OPTICAL_T003_METHOD_DEV_HANDOFF.zip and requested implementation.
The user authorized only the enclosed v1.0 exposed-data method study. All package
member hashes verified. The live ledger reconciled at
650.4062388001895/900 seconds, with no
active competing task, existing T003 attempt or unreconciled run. This task
retained the 75-second additional cap, 30-second command cap, two threads, one
worker and two-repair ceiling. Prior consumption was never reset.

The learner used raw Delta/omega, the original fixed affine/asinh chart and
measured TRAIN coefficients only. No paper answer, online-only analytical
review, source-aware coefficient evaluator, optical Lorentzian weight, prescribed
physical pole or inverse-gap feature was accessed or supplied. The original
failures are historically known. This is algorithmically source-restricted
method development on exposed data, not a fresh blind generalization test.
The unchanged microscopic conventions and projector/tomography results are
upstream evidence, not recomputed claims from this task.

Inputs are exactly the hash-verified T002R train_pooled.npz (736 rows) and
validation_new_tomography.npz (128 now EXPOSED_DEVELOPMENT rows). Shape, float64
type, finite values, six-column order, target order, activity and upstream config
hashes were verified before fitting. Hall is coefficients_1 column 3. The
remaining five contributions are zero according to the unchanged TRAIN activity
record; the complete saved six-column structure matrix is used in reconstruction.
No new support selection or tomography occurred. Old T002 reserved errors did
not enter the method design or ranking. The two saved spline controls were
loaded exactly, without refitting or scientific promotion.

## DERIVED — generic implementations and fixed priors

The new generic rational_coeff module adds two estimators with common
fit/predict/to_spec/from_spec/save/load APIs. It imports no benchmark, optical
kernel, metric or curvature feature. The benchmark adapter has no microscopic
or final-Hamiltonian import and can open only two named NPZ roles plus immutable
baseline/metadata inputs. Existing chart, serialization and grouped-response
APIs are reused. All existing scientific modules, including spline solvers,
geometry, microscopic kernels and tomography, remain byte-identical.

Both estimators apply the original chart once, then linearly normalize its fixed
bounding box. The raw rectangle guard is enforced separately, without clipping.
IDENTITY uses coefficient/TRAIN_RMS; LOG_FIXED_SIGN uses
log(abs(coefficient)/TRAIN_geometric_mean), eligible only for a single strict
TRAIN sign above the saved noise floor. The original sign and scale are restored
on prediction. No development values set scale, sign, center locations or bounds.

Rational surfaces use a Chebyshev tensor numerator and a Bernstein tensor
denominator. A1 has degrees (3,6)/(1,3), with 35 trainable parameters; A2 has
(4,10)/(2,4), with 69. b[0,0]=1 is eliminated from the solve, and all other
denominator coefficients are bounded to [0.05,20]. For each degree pair, both
transforms and ridge strengths 1e-6/1e-4 were fitted: eight candidates total.
The data residual is divided by sqrt(736); ridge penalizes numerator coefficients
and denominator deviations from one in the prescribed normalized target units.
SciPy BVLS uses tolerance 1e-10 and at most 200 internal iterations. Each candidate
performs exactly two weighted solves: uniform initial fit, then one refit with
weights 1/Q_initial. Both parameter sets, costs, conditions, active bounds,
optimality and success statuses are preserved. No further IRLS iteration ran.

Bernstein basis functions are nonnegative and sum to one, so the prescribed
coefficient bounds imply 0.05 <= Q <=20 throughout the chart rectangle. Saved
coefficient extrema give tighter certificates per fit. This proves denominator
positivity for the approximation, not correctness of the physical coefficient.
Finite coefficients and a strictly positive continuous denominator on a compact
domain define a continuous finite real-valued rational function; signed-log
restoration is also continuous mathematically. Floating-point finiteness was
checked at all requested data/grid points, not asserted from sampling alone
for every possible machine input.

Shepard models retain every one of 736 TRAIN centers in [0,1]^2, with weights
(squared distance+rho^2)^(-2). They use only rho=0.05,0.12,0.25 and both
transforms: six candidates. All centers contribute to every query; query
chunking changes only memory use. The positive sum of weights has the global
chart-box bound N/(2+rho^2)^2 <= sum(w) <= N/rho^4. This is a smooth positive-weight
Shepard surface, not AAA or Floater-Hormann. Complexity counts stored centers,
as required by the nomination rule.

The predeclared diagnostic grid has 41x81 chart-box points. Exactly 2,584 map
inside the raw rectangle; 737 outside-domain inverse images are recorded and
excluded by the coordinate-only guard, not by prediction error. Four 41-point
raw edges add 164 entries, including repeated corners, totaling 2,748 prediction
points per candidate. These are finite-value diagnostics only, with no labels.

## MEASURED — implementation checks and controls

All **10 synthetic/integrity tests** passed (0.317 seconds internal test timer):
positive and sign-changing rational fits, Bernstein interior/edge bounds,
signed-log eligibility and restoration, Shepard positivity and continuity near
centers, one chart/raw guards, TRAIN-only scales and roundtrips, forbidden-path
loader tests, transitive import controls and immutable historical fixture evidence.
Both Kubo and final-model modules were absent from the test process's imports.
The negative loader tests rejected reserved roles, absolute path requests and
traversal before NumPy opened a file. Valid roles loaded exactly the two approved
datasets. The runtime event log confirms only those NPZ roles were used.

The ticket also requested legacy fixture compatibility, while absolutely
forbidding new microscopic evaluations. The earlier passing Q1/DC/Xiang/T001
fixture results and the exact source hashes they tested were therefore reused,
not numerically rerun. This distinction is explicit in the test and source map.
The Hall and longitudinal spline controls were independently reevaluated against
the saved exposed arrays and reproduce their original maximum/RMS values exactly:
Hall 0.021349575326018184/0.0030614950481984418; longitudinal
0.0012966435606891638/0.00041836199984334924. No raw response computation
is involved in multiplying the saved structures by a saved coefficient model.

All 35 integrity checks passed. All 16 rational weighted solves
reported success; maximum reported solver optimality was
2.46394517287e-13, maximum augmented-design condition
22301.6442757. All models enforced the raw
guard, retained positive denominators and produced finite development/grid values.
All saved-model roundtrips had maximum observed discrepancy zero, below
1e-10*(1+TRAIN coefficient RMS). These are implementation properties; the
accuracy comparison still failed. The `sign_preserved` candidate flag tests the
fixed-sign log branch; IDENTITY has no sign constraint. Actual sign disagreements
are separately retained in coefficient_sign_violations and coefficient metrics.

## MEASURED — complete exposed-development comparison

All errors below are on the already exposed 128 spectra, never fresh validation.
Each response error compares the 16 saved pointwise raw labels with the saved
six-channel structure matrix times the predicted coefficient vector. The original
TRAIN response floor and generic response_gates are unchanged. Coefficient
metrics use tau=1e-6 times TRAIN coefficient RMS. No data point was suppressed.

| New candidate | Parameter/center count | Maximum response error | Equal-spectrum RMS | Coefficient L2 | Development result |
|---|---:|---:|---:|---:|---|
| rational_A1_IDENTITY_ridge1e-06 | 35 | 21066.617676% | 3274.769970% | 23.122111% | FAIL |
| rational_A1_IDENTITY_ridge0.0001 | 35 | 20631.928528% | 3246.885771% | 23.134536% | FAIL |
| rational_A1_LOG_FIXED_SIGN_ridge1e-06 | 35 | 13.421404% | 3.774240% | 2.886293% | FAIL |
| rational_A1_LOG_FIXED_SIGN_ridge0.0001 | 35 | 21.164795% | 5.256466% | 4.505532% | FAIL |
| rational_A2_IDENTITY_ridge1e-06 | 69 | 19813.653087% | 2020.493118% | 8.071716% | FAIL |
| rational_A2_IDENTITY_ridge0.0001 | 69 | 11875.749541% | 1987.424108% | 6.992039% | FAIL |
| rational_A2_LOG_FIXED_SIGN_ridge1e-06 | 69 | 8.029332% | 1.797662% | 1.331988% | FAIL |
| rational_A2_LOG_FIXED_SIGN_ridge0.0001 | 69 | 8.234064% | 2.461059% | 1.876107% | FAIL |
| shepard_IDENTITY_rho0.05 | 736 | 963.229307% | 182.673368% | 18.398935% | FAIL |
| shepard_IDENTITY_rho0.12 | 736 | 4922.971103% | 1003.754961% | 39.461659% | FAIL |
| shepard_IDENTITY_rho0.25 | 736 | 18897.853557% | 3682.482858% | 60.090749% | FAIL |
| shepard_LOG_FIXED_SIGN_rho0.05 | 736 | 163.963711% | 32.485925% | 32.189987% | FAIL |
| shepard_LOG_FIXED_SIGN_rho0.12 | 736 | 595.414295% | 100.860261% | 64.991898% | FAIL |
| shepard_LOG_FIXED_SIGN_rho0.25 | 736 | 1555.752740% | 279.282818% | 85.776304% | FAIL |

The best new rational candidate fails at 49 of 128 spectra.
Its coefficient L2 is 1.331988466%, stabilized q95
4.343546532%. Its worst response occurs at
T002R_validation_uniform_026, Delta=7.8616950511932373, omega=1.0337682362645864:
relative L2=0.080293321902213846, absolute norm error
2.4526212869755326e-05, reference norm=0.00030545769297756614.
The best Shepard maximum error is 163.963711246%, with RMS
32.485925100%. Some candidates have very large relative
errors; every value is retained without capping, omitting or replacing the fit.
All 1792 response rows and 1792
pointwise coefficient rows, plus the two old comparator tables, are included.

The positive-denominator constraint prevented poles, but it did not make these
fixed models accurate. The result does not demonstrate that generic rational
approximation is impossible; it rejects this exact bounded trial. No change of
degree, ridge, smoothing width, chart, sampling or stopping rule followed inspection.
No method_nomination.json or model-selection freeze was written. STOP.json records
the negative comparison; every rejected serialized model remains inspectable.

## MEASURED — provenance, budget and preservation

The development design, method pool, diagnostic-grid policy, input hashes and
source manifest were frozen at 2026-10-18T18:23:15.319036+00:00, before the first new candidate fit.
That record explicitly forbids sealed-test access; it is not a future model-selection
freeze. Its file and payload hashes match events.jsonl. No scientific source changed
after the executed snapshot. All data/cache/shape/type checks precede training.

| Actually executed command stage | Status | Accounted wall seconds |
|---|---|---:|
| prepare | PASSED | 5.391750600 |
| rational_A1 | PASSED | 1.323562300 |
| rational_A2 | PASSED | 1.634687900 |
| shepard | PASSED | 2.932356600 |
| compare | FAILED | 1.258607100 |

Total consumption was **12.5409644999309 seconds**, including interpreter startup,
imports, tests, fits and numerical I/O. All commands used a 29-second timeout and
ran serially under two-thread/one-worker limits. No repair occurred. Peak recorded
process memory was 90578944 bytes (advisory memory
limit). Python 3.13.1, NumPy 2.2.2 and SciPy 1.15.3 were already installed. No new
dependency, download, paid API or subagent was used. AI usage is unavailable and
not fabricated.

The append-only ledger advanced from
650.4062388001895 to
**662.9472033001203/900 seconds**, leaving
**237.0527966998797 seconds**. Task allowance remaining
is 62.4590355000691, but the STOP closes this study.
All five STARTED/outcome pairs, including the final FAILED command, are recorded;
there are no unreconciled runs. The failed comparison is a scientific result,
not an implementation failure to spend repair time on.

All 3356 protected files from earlier outboxes and T002/T002R work
directories are byte-identical, including both old STOPs. Every pre-existing
scientific module is unchanged. All 163 executed-source hashes match.
Prior task consumption, scientific acceptance, branches, exposure records and
calibration state are preserved. The new state identifies only existing exposed
data reuse. All 96 T002R reserved spectra, 24 independent-bank probes and
OPT_F1/OPT_F2 retain their unexposed status.

Git HEAD remains edca66cc4f58d46df071b1d411eeab4a939c902a on
feature/two-band-workflow. New changes are uncommitted; all older dirty changes
remain. code_changes.diff isolates this task against its actual pre-task checkout;
the separately labeled HEAD diff includes earlier edits. git diff --check passed.
No GitHub push or merge occurred. Actual code, tests, logs, commands, candidate
specifications, grid predictions, baseline comparisons, cache provenance,
versions, source/artifact hashes, Git state and cumulative accounting are included.
Archive readback validates every member hash; that is package integrity, not
scientific acceptance. Packaging itself uses only standard-library saved-byte work.

## PROPOSED — one next task and unverified claims

The proposed next scientific task is a separately scoped TRAIN-only approximation
audit of response-weighted error versus representation capacity, after advisor
review of this complete negative result. No new labels or sealed tests should be
part of that diagnostic. It has not been authorized or executed here; this task
stops after its return.

The mechanism behind the observed approximation failures is not established by
these fixed trials. No promising method, fresh predictive accuracy, continuous
optical benchmark acceptance, exact symbolic formula, arbitrary-eta result,
arbitrary-Hamiltonian theorem or complete physical conductivity is demonstrated.
All 128 development points were already exposed before this study. Even a pass
would have required a separately preregistered prospective validation task.
