# OPTICAL_T003 — Bounded, source-blind rational-function method development

**Version:** 1.0  
**Checkpoint:** Revision of OPTICAL_T002R; **development only, not final physics validation**.  
**State:** PROPOSED. Execute only if Wen forwards this task to local Codex.  
**Required return:** `OPTICAL_T003_METHOD_DEV_return.zip`.

## 0. Scientific question

The optical Kubo label, projector geometry, six-channel tomography, and training-only channel activity all passed in T001/T002/T002R. What failed was **uniform generalization of the learned Hall coefficient function**: the best 16×28 tensor cubic spline made a 2.134957533% maximum error on 128 *already exposed* T002R validation spectra, against an original 0.8% gate (its equal-spectrum RMS was 0.306149505%).

Test one narrowly defined hypothesis:

> Can a generic, stable, **pole-free rational or barycentric** coefficient-function approximation improve the worst-case optical-Hall interpolation on the **already exposed** numerical coefficient table, without any microscopic answer formula or new Kubo labels?

This ticket is a **method-development study**, not another final/held-out experiment. Its success would justify a later prospective ticket with fresh validation data. It cannot itself complete the optical functional-discovery benchmark.

## 1. Source and exposure boundaries

### Reuse unchanged

- The microscopic two-band, q=0, absorptive current-current Kubo label with `eta=0.12`, filled lower/empty upper band, and existing ordered-pair, tensor, prefactor and Fourier conventions.
- Existing six geometric/velocity columns in this exact order: `[g_xx, g_yy, g_xy, Omega_xy, v_lower_x_sq, v_upper_x_sq]`.
- The spectral-projector geometry backend, source-independent tomography solver, normalization, sign conventions and training-only activity rule.
- The 736-row T002R exposed training NPZ and the 128-row T002R exposed validation NPZ. **No labels or structures are to be generated or recomputed.**
- The previously serialized T002R spline candidates, including the rejected Hall benchmark, as read-only comparators.

### New data absolutely prohibited

Do **not** compute or inspect **any** labels/features for:

- the 96 still-reserved T002R spectral-final points;
- the 24 reserved independent-jet spectra / new 16-jet bank;
- `OPT_F1` or `OPT_F2` periodic Hamiltonians.

Their current unexposed status must be preserved. The old T002 spectral-final points and previously failed transfer are exposed historical evidence, not a new validation set. Avoid using them to build or rank these learners.

**All 128 T002R validation rows are now `EXPOSED_DEVELOPMENT`, not new or prospective validation.** They may be used to compare method families, but any improved result must be labeled a development metric, not fresh generalization.

### No answer leakage

Do not read online post-failure analytical reviews, paper final results, source-formula notes, or source-aware diagnostic scripts. Do not hard-code exact optical spectral weights, Lorentzian energy functions, manually chosen poles, gap powers/inverse-gap factors, or fitted answers into a candidate. Use **only** the raw ``Delta`, `omega`` coordinates, the existing invertible chart, and measured coefficient values.

*Permitted numerical priors:* smoothness, bounded complexity, positivity of **denominators**, training-only target scales and optional signed-log output, and the preexisting chart based on raw microscopic detuning. These are approximation methods, not physical coefficient formulas.

## 2. Exact evidence inputs / reuse API

From `workflow/outbox/OPTICAL_T002R/` (or verified equivalent artifact locations):

```text
train_pooled.npz
    Delta                (736,)
    omega                (736,)
    coefficients_0       (736,6)  # longitudinal
    coefficients_1       (736,6)  # Hall
    structures           (736,16,6)
    labels_0             (736,16)
    labels_1             (736,16)

validation_new_tomography.npz
    Delta                (128,)
    omega                (128,)
    coefficients_0       (128,6)
    coefficients_1       (128,6)
    structures           (128,16,6)
    labels_0             (128,16)
    labels_1             (128,16)
```

Verify file hashes, shapes, data types, finite entries, target ordering and upstream config hashes **before** training. If arrays are missing, do not reconstruct them through a Kubo job: return `BLOCKED` with the missing path/hash information.

For Hall the structure index is 3 (`Omega_xy`). The other five columns remain in the saved tomography and in unchanged response reconstruction, but this ticket is **not** a new structure-selection task. Use the pre-existing training-only activity record rather than tuning structural support from the 128 exposed rows.

The previously trained, **passing but not jointly frozen** longitudinal spline (`12×20`, `LOG_FIXED_SIGN`, `lambda=1e-9`) can be a read-only control, **not** a newly accepted final model. The original failed Hall spline (`16×28`, `IDENTITY`, `lambda=1e-7`) is the read-only comparison baseline. Recover them using the generic serialized-candidate API, not re-fit or change their coefficients.

## 3. Generic chart / coverage

Use the existing chart just once:

\[
u_1=\operatorname{asinh}(\Delta/E_0),\qquad
u_2=\operatorname{asinh}[(\omega-\Delta)/\eta],
\quad E_0=1,\ \eta=0.12.
\]

Public model inputs remain raw `Delta,omega`. Linearly map each chart coordinate, using the **fixed original raw domain** `Delta∈[1.8,8.2]`, `omega∈[0.35,7.4]`, into `[0,1]` (for Bernstein and Shepard) or `[-1,1]` (for Chebyshev). Use the rectangular chart bounding box induced by the raw domain; **also enforce the original raw rectangle** on every prediction.

Do not estimate chart range, scales, or target sign/scale from exposed validation data. No clipping or extrapolation. Store chart and domain in serialization.

## 4. Candidate family A: globally pole-free positive-denominator rational surfaces

Implement a generic class, e.g. `PositiveBernsteinRationalCoefficient` under `qgeom.discovery.rational_coeff`, with no benchmark imports.

Let `x,y∈[-1,1]` be normalized chart coordinates and `t_x,t_y∈[0,1]` the corresponding Bernstein coordinates. Define

\[
R(x,y)=\frac{P(x,y)}{Q(t_x,t_y)},\quad
P=\sum_{i=0}^{p_x}\sum_{j=0}^{p_y}a_{ij}T_i(x)T_j(y),
\]

\[
Q=\sum_{i=0}^{q_x}\sum_{j=0}^{q_y}b_{ij}B_i^{q_x}(t_x)B_j^{q_y}(t_y).
\]

Here `T_i` are Chebyshev polynomials and `B_i^q` are Bernstein polynomials. Fix `b[0,0]=1` to remove scale degeneracy, constrain every other denominator coefficient to the **predeclared** interval `[0.05,20]`, and keep numerator coefficients unconstrained. Because Bernstein basis functions are nonnegative and sum to one, this gives the **mathematical global guarantee**

\[
0.05\le Q(t_x,t_y)\le20
\]

on the entire chart rectangle, independent of numerical grid sampling. Do not confuse this with proving that the recovered physical coefficient function is exact.

**Exactly two parameter resolutions:**

```text
A1: numerator Chebyshev tensor degrees (3, 6); denominator Bernstein degrees (1, 3)
A2: numerator Chebyshev tensor degrees (4,10); denominator Bernstein degrees (2, 4)
```

Fit the target variable `z` by bounded linearized least squares:

\[
P(s_i)-z_i Q(s_i)\approx0,
\]

using `scipy.optimize.lsq_linear` or another **deterministic existing** constrained least-squares solver, plus fixed ridge penalty on numerator parameters and on denominator deviations from 1. Apply the two predeclared penalties

```text
ridge = [1e-6, 1e-4]
```

in the same training-unit normalization. Allow **exactly two deterministic weighted solves per candidate**: initial linearized fit and one IRLS refit with weights `1/Q_initial(s_i)`, so the second solve better approximates actual `P/Q` error. Do not add iterative tuning after viewing development results. Record both solver optimality diagnostics.

Use both existing **generic target transforms**:

```text
IDENTITY        : z = coefficient / train_RMS
LOG_FIXED_SIGN  : z = log(abs(coefficient)/train_geomean_abs); preserve training sign
```

The signed-log branch is eligible only if all TRAIN coefficient values have one strict sign, with magnitudes exceeding the fixed TRAIN tomography noise threshold; report ineligibility rather than silently dropping points. Invert output scales on prediction. Do not allow the Hall paper result to determine transform eligibility.

This is **8 fixed rational candidates** (2 resolutions × 2 ridge penalties × 2 transforms), fewer if the signed-log branch is ineligible.

## 5. Candidate family B: pole-free barycentric/Shepard interpolation

Implement a second generic class, e.g. `PositiveShepardCoefficient`, in the same reusable module, without optical-specific code. This is a **positive-weight rational interpolant**, not the AAA or Floater–Hormann algorithm.

For each TRAIN point `s_i` in normalized chart coordinates and scalar TRAIN target `z_i`, define

\[
w_i(s)=\left(\|s-s_i\|^2+\rho^2\right)^{-2},
\qquad
R_{\rho}(s)=\frac{\sum_i w_i(s)z_i}{\sum_i w_i(s)}.
\]

Every weight and the denominator are positive on the entire real chart domain. Use **all** TRAIN centers; do not introduce a nearest-neighbor discontinuity.

The **only** smoothing-scale candidates are:

```text
rho = [0.05, 0.12, 0.25]
```

with coordinates scaled to `[0,1]^2`. Evaluate `IDENTITY` and `LOG_FIXED_SIGN` when eligible, giving at most **6 fixed Shepard candidates**. Serialize the frozen centers/targets/scales and raw-domain guard. Train/validation labels must not be mixed into the stored centers.

## 6. Exposed-development comparison only

Total fixed pool: at most **14 new generic Hall candidates** + unchanged old Hall spline diagnostic.

Each candidate is fitted **only** on the 736 TRAIN coefficient values (column `coefficients_1[:,3]`). Its prediction on the 128 exposed-development points gives a scalar coefficient; reconstruct all 16 per-spectrum physical Hall labels using the **unchanged** saved `(128,16,6)` structural matrix with all other TRAIN-inactive contributions set to zero by the existing frozen training-only activity logic. Use the existing generic `response_gates` implementation, including original TRAIN-only near-zero floor.

Save for each candidate:

- relative coefficient L2, absolute RMS, median, q95, **max** stabilized pointwise coefficient error;
- maximum per-spectrum **physical** response error `R` (not just coefficient error);
- equal-spectrum RMS response error;
- finite/coverage/sign tests, denominator bounds, condition/solver diagnostics;
- full error table, including every failing development spectrum;
- parameter count and serialization roundtrip equality;
- predictions on a predeclared dense chart diagnostic grid, **without Kubo labels** (for finite-value/continuity checks only).

### Development target, not an acceptance gate for physics

A promising candidate must satisfy, on the **already exposed** 128-point development table:

```text
Hall max per-spectrum R < 0.008
Hall equal-spectrum RMS R < 0.004
finite over the raw domain and all deterministic diagnostic grid points
no denominator zeros or signs (automatically guaranteed for the two proposed methods)
serialized roundtrip max abs discrepancy < 1e-10 times (1 + training coefficient RMS)
```

If multiple candidates are promising, nominate **one** by: (1) smallest max physical response error, (2) smallest equal-spectrum RMS, (3) fewer trainable parameters (for Shepard count stored centers), (4) lexical method/config identifier. Record all candidates regardless of outcome.

If none meet this historical 0.8% threshold, report the negative result and **stop**. Do not add new knots, rational degrees, kernels, seeds, methods, or hand-built energy formulas during this task.

If one succeeds, label it `PROMISING_EXPOSED_DEVELOPMENT_ONLY`. **Do not write a model-selection freeze authorizing sealed tests.** Return the method/configuration recommendation to Wen for a fresh preregistered validation ticket. Do not open the 96 sealed spectra, 24 new-bank probes, or OPT_F1/OPT_F2.

## 7. Tests and architecture

The candidate estimators must have a common generic coefficient-function interface compatible with existing discovery objects:

```python
model.fit(coordinates, values, *, config, training_only_scales=...)
model.predict({"Delta": ..., "omega": ..., "eta": 0.12})
model.to_spec()  # and round-trip restoration
```

Adapt exact names to the current repository; do not introduce a second tomography solver or Kubo evaluator. The optical benchmark script may construct data and call generic learners; all regression mathematics remains in `qgeom.discovery`.

Required generic tests (synthetic functions unrelated to the optical answer):

1. Rational coefficient fit for a simple smooth positive-denominator function.
2. Rational coefficient fit for a sign-changing numerator, with no real-domain poles.
3. Bernstein-denominator global bound (including interior and edge values).
4. `LOG_FIXED_SIGN` eligibility and reconstruction; a sign-changing training target must reject that transform.
5. Shepard denominator positivity and interpolant continuity near training sites.
6. Chart transformation exactly once, original raw-domain guard, no extrapolation.
7. Training-only scaling and serialization roundtrip.
8. Frozen exposed-data-only loading: negative tests ensure no reserved label/feature reads.
9. Existing small Q1/Mitscherling/Xiang/Optical T001/T002R test fixtures still pass.

A paper-specific correction factor, pole location, Lorentzian weight or direct source-derived analytical coefficient is forbidden anywhere in this new learner.

## 8. Code-change restrictions

Prefer adding only:

```text
src/qgeom/discovery/rational_coeff.py       # generic estimators
src/qgeom/benchmarks/optical_tensor/method_dev.py   # bounded adapter using saved arrays
new generic synthetic tests
new optical exposed-development tests
```

Existing geometry, microscopic optical Kubo, tomography, original tensor conventions, T002/T002R results and STOP files are **immutable**. Generic interface changes require a documented justification and tests; reuse public APIs rather than copying them. Do not push to GitHub automatically.

## 9. Scientific-command/resource ceiling

Read the authoritative repository ledger first. The last accepted online accounting is:

```text
cumulative = 650.4062388 / 900 scientific-command seconds
remaining under existing ceiling ≈ 249.5937612 seconds
```

This bounded task authorizes **at most 75 additional scientific-command seconds**, not a new 75-second budget that erases earlier consumption:

```text
per scientific/test command <= 30 s
one worker, at most two numerical threads
maximum two implementation repair cycles
no installs/downloads/external paid jobs without separate permission
zero microscopic Kubo label evaluations or fresh Hamiltonian runs
```

If a numerical method cannot finish within these limits, preserve partial candidate results and return `BUDGET_STOP`; do not silently widen the task.

## 10. Required return

Return one archive named:

```text
OPTICAL_T003_METHOD_DEV_return.zip
```

including:

```text
report.md
method_candidate_table.csv
method_exposed_response_errors.csv
method_exposed_coefficient_errors.csv
old_spline_baseline_check.csv
method_nomination.json  # or STOP.json if no promising method
rational_solver_diagnostics.csv
synthetic_test_logs.txt
new/changed source or reviewable diff
GENERIC_API_CHANGE_JUSTIFICATION.md if any generic existing API changed
cache/provenance hashes
exact commands and stdout/stderr
source manifest and SHA-256 artifact manifest
append-only updated budget ledger
git status before/after
limitations and one proposed next scientific task
```

Return `READY_FOR_REVIEW`, `FAILED`, `BLOCKED`, or `BUDGET_STOP` **and stop**. `READY_FOR_REVIEW` does not mean accepted optical discovery. Never mark `symbolic_candidate`, `continuum_validated`, or `analytically_verified` in this development study.

## 11. Decision after this return — reserved to online review

**If a promising generic learner emerges:** online review can prepare a separate, **newly preregistered** prospective validation task using fresh, never-measured coefficient points. Only after prospective validation should the still-reserved 96 spectral, 24 independent-jet and OPT_F1/OPT_F2 tests be opened in the correct order.

**If no learner emerges:** preserve the negative result and review the function-approximation assumptions, rather than repeatedly expanding the search or quietly weakening the original error thresholds.
