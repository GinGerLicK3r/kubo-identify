# OPTICAL_T002 — source-blind continuous optical coefficient discovery

**Version:** 1.0  
**Status:** PROPOSED. Authorized only when Wen forwards this task and explicitly resolves the budget-extension gate below.  
**Task:** One bounded local checkpoint after accepted `OPTICAL_T001` calibration.  
**Return:** `OPTICAL_T002_return.zip`.

## 1. Scientific question

Does the **same generic coefficient tomography and continuous smooth-function learner** recover spectral/frequency-dependent coefficient functions for two independent optical Kubo projections, without any manually supplied optical energy-weight formulas, and then predict truly new periodic Hamiltonians?

We are testing numerical **functional discovery**, not automatically claiming an exact symbolic identity.

The local learner may receive:

- raw eigenenergies and driving frequency, with fixed positive broadening;
- six physically admissible structural channels (defined below);
- independently generated raw current-current response labels;
- generic coefficient-tomography and smooth-function-fitting machinery.

The learner **must not receive** the known published answer, explicit energy-weight formulas, Lorentzian/rational candidate coefficients, previously recovered symbolic coefficients, or preselected nonzero channels.

## 2. Scope and observable: identical to accepted T001

No new microscopic physics formula is to be invented in this task. Reuse exactly the accepted `qgeom.observables.optical` kernel and projection, with

\[
\sigma_{ab}(\mathbf k,z)
=i\sum_{n\ne m}\frac{f_n-f_m}{E_m-E_n}
\frac{J_a^{nm}J_b^{mn}}{E_n-E_m+z},
\qquad z=\omega+i\eta.
\]

Set \(e=\hbar=a=1\), \(q=0\), filled lower and empty upper band, \(\mu=T=0\), positive \(\omega\), and **fixed** \(\eta=0.12\). Keep both ordered terms, the \(+i\) prefactor and \(e^{-i\omega t}\) convention. The Hermitian absorptive tensor is

\[
\sigma^{\mathrm{abs}}=(\sigma+\sigma^\dagger)/2.
\]

The two independent real pointwise labels are

\[
Y_L(\mathbf k,\omega)=\operatorname{Re}\sigma^{\mathrm{abs}}_{xx},
\qquad
Y_H(\mathbf k,\omega)=\operatorname{Im}\sigma^{\mathrm{abs}}_{xy}.
\]

This is **only** the accepted interband optical tensor. Do not append an intraband, Drude, diamagnetic, or contact contribution or claim the result covers full finite-broadening conductivity.

## 3. Reuse existing implementation: no copied pipeline

The accepted T001 return records these actual interfaces:

```python
from qgeom.observables.optical import optical_tensor, absorptive_target
from qgeom.benchmarks.optical_tensor.observable import OpticalTensorObservable
from qgeom.benchmarks.optical_tensor.structures import grammar, band_state
from qgeom.benchmarks.optical_tensor.models import local_model
from qgeom.discovery.pipeline import build_discovery_dataset
from qgeom.discovery.tomography import tomograph_coefficients
from qgeom.discovery.smooth_coeff import (
    ContinuousCoefficientFunction,
    fit_coefficient_function,
)
from qgeom.validation.freeze import freeze_record
```

Inspect current checkout: do not assume the paths are unchanged if further unreviewed edits occurred. In particular, do not create a new tomography solver or rewrite a second spline fitter. A generic improvement to the existing learner is allowed if independently tested and documented.

The generic tomography call accepts `raw_labels.shape == (points, 16)` and `structure_matrix.shape == (points, 16, 6)` for **each target separately**, with two frozen disjoint 8-jet subsets. Training/validation/test splitting is by **spectral point**, not by jet row.

Do not rerun OPTICAL_T001 just for convenience. Preserve its four exposed calibration settings as historical diagnostics, never as untouched T002 final tests.

## 4. Same six structural channels for both targets

In the exact fixed order:

```text
g_xx
g_yy
g_xy
Omega_xy
v_lower_x_sq
v_upper_x_sq
```

Compute all from the independent spectral-projector/interband geometry backend as in T001, with curvature \(\Omega_{xy}=i\operatorname{Tr}P[\partial_xP,\partial_yP]\). Do not pre-prune the presumed irrelevant channels. No channel may be multiplied beforehand by an inverse gap, a Lorentzian, \(\omega\), or a guessed spectral coefficient.

For every spectral setting solve both 6-column tomography problems, preserving all coefficients and independent-subset diagnostics.

### Data-driven channel activity policy

Use **TRAIN only** after successful tomography. For target `t`, channel `a`, and spectral point `j`, let \(c_{j,a}\) be the full-bank coefficient, \(c^A_{j,a},c^B_{j,a}\) the disjoint half-bank values, and \(G_{j,h,a}\) the original structure values.

Define standardized response-contribution amplitudes

\[
A_a=\operatorname{RMS}_{j,h}(c_{j,a}G_{j,h,a}),\quad
N_a=\operatorname{RMS}_{j,h}((c^A_{j,a}-c^B_{j,a})G_{j,h,a}),\quad
A_*=\max_a A_a.
\]

An active channel satisfies, strictly,

\[
A_a>\max(100N_a,\,10^{-8}A_*).
\]

Freeze the activity decision before spectral validation labels are used to tune any functions. Keep all inactive coefficients in diagnostics, report their absolute RMS and bound their contribution on reserved data. If no channel is active or rank/condition gates fail, STOP rather than force a known answer.

This is **numerical activity selection**, not an analytical proof that absent channels vanish for all models.

## 5. Fixed spectral design — generated and hashed before new labels

We are identifying functions at fixed \(\eta=0.12\); no claim about arbitrary \(\eta\) dependence.

Raw spectral domain:

```text
gap Delta = E_upper-E_lower in [1.8, 8.2]
omega in [0.35, 7.4]
eta = 0.12
```

For tomography set `E_lower=-Delta/2`, `E_upper=+Delta/2`. Occupations remain `[1,0]`.

Use **three disjoint roles** with deterministic `scipy.stats.qmc.Sobol(scramble=True, seed=...)` sequences. For the uniform-rectangle component use seeds `20261021/20261022/20261023` for train/validation/spectral_final; for the resonance-focused component use `20261024/20261025/20261026`. All seeds, generated point lists, rejected points and hashes must be saved before any T002 Kubo label is computed.

| Spectral role | Uniform rectangle | Focused narrow-frequency-difference band | Training boundary anchors |
|---|---:|---:|---:|
| TRAIN | 256 | 128 | 32 |
| VALIDATION | 64 | 32 | 0 |
| SPECTRAL_FINAL | 64 | 32 | 0 |

Uniform points: Sobol in the fixed `(Delta, omega)` rectangle.  
Focused points: Sobol `Delta in [2.0,6.8]`, `delta=omega-Delta in [-0.72,+0.72]`; reject any `omega` outside the raw rectangle and draw subsequent pre-seeded Sobol points until the exact count is filled.  
Boundary anchors: **eight equally spaced strict-interior points on each rectangle edge**, with no corners, making exactly 32 distinct boundary anchors. Avoid any duplicate within or across roles using a **deterministic coordinate-only rule** before observing labels. If a fixed scheme cannot produce the agreed counts, record BLOCKED and request review; do not regenerate after seeing fits.

Total new tomography points: **416 training, 96 validation, 96 reserved spectral final**, each with the frozen T001 16-jet design. No function labels at SPECTRAL_FINAL may be evaluated before the model-selection freeze.

Train/validation spectra are exposed once measured; SPECTRAL_FINAL remains unavailable until all function models and active channels have frozen.

### Center-shift invariance control

On three **previously exposed** T001 settings, repeat Kubo tomography with common energy shifts `center = -0.12, 0, +0.12`, retaining \(E_-<0<E_+\). Check that every *significant* coefficient at fixed `(Delta, omega)` is unchanged to relative `<=1e-10`; for numerical zero use absolute `<=1e-10`. This is a source-side symmetry diagnostic supporting the reduction from `(E_lower,E_upper,omega)` to `(Delta,omega)`; if it fails, stop rather than silently discarding the energy center coordinate. It must not be used to tune spline parameters.

## 6. Local-probe design and tomography gates

Reuse the fixed 16-jet T001 bank and the same six columns for both labels at each spectrum. Do not reject or resample the bank after seeing coefficients. Save original and scaled condition numbers.

For **every** measured spectral point and each target require:

```text
full rank = 6
half-bank ranks = 6, 6
scaled full and half condition number <= 100
physical-coordinate raw-label reconstruction relative L2 <= 1e-10
half-bank coefficient relative discrepancy <= 1e-8
```

For near-zero coefficients/labels apply the T001 frozen absolute-error fallback. A single failure stops the learning experiment. No post-hoc deletion of difficult spectral points.

## 7. Generic source-side coordinate chart for smooth fitting

The coefficient functions are learned numerically; no candidate energy functions are supplied.

The scalar inputs are still only raw `(Delta,omega)` at fixed `eta`. Because the **microscopic raw Kubo kernel itself** contains frequency-minus-transition-energy poles, use one predeclared generic invertible input chart to resolve their neighborhood:

\[
x_1=\Delta/E_0,\qquad
x_2=(\omega-\Delta)/\eta,\qquad
u_i=\operatorname{asinh}(x_i),\quad E_0=1.
\]

This is **source-side coordinate conditioning**, not a proposed functional coefficient, and should be implemented by a reusable coordinate-chart interface (invertible affine combinations of raw scalars followed by monotonic warp). It must not live as a paper-specific condition inside the generic smooth learner. The final fitted model accepts raw `(Delta,omega)` and performs/freeze-serializes its chart internally. It must reject out-of-domain inputs, not extrapolate silently.

The chart maps raw `(Delta, omega)` to final spline coordinates `(u1, u2)`; **do not apply `asinh` a second time** in `SmoothCoefficientTableModel` (use its identity-warp option or a single equivalent composed transform). Add generic tests for chart forward/inverse/serialization and domain validation. If this requires a generic API extension, record it in `GENERIC_API_CHANGE_JUSTIFICATION.md`. Do not duplicate smooth-coefficient training code to avoid making the extension.

This chart uses no published optical geometry answer; its two coordinates are completely determined by the microscopic starting denominator and the externally supplied regulator.

## 8. Generic continuous coefficient learner

For each training-selected active channel and target, fit a 2D cubic tensor-product B-spline with **12 basis functions in chart coordinate 1 and 20 in chart coordinate 2**, fixed knots spanning the coordinate image of the declared raw rectangle; do not infer knot endpoints from test data. Use second-difference roughness penalty, deterministic solver, training-only scaling, uncentered targets, and the existing continuous-error/coverage infrastructure.

Fixed smoothness path:

```text
lambda_s = [0, 1e-9, 1e-7, 1e-5, 1e-3]
```

Fixed, generic target transforms:

```text
IDENTITY
LOG_FIXED_SIGN
```

`LOG_FIXED_SIGN` is a **generic** extension of T003R3's positive-log representation. It is eligible only if all TRAIN coefficient measurements are finite, nonzero above a frozen noise floor and share one sign `s = ±1`. Fit `log(abs(C)/C0)` with `s` and training-only `C0 = exp(mean(log(abs(C))))` frozen. Predict `C = s*C0*exp(model_output)`. Validation must preserve the measured sign; reject the candidate if not. For sign-changing functions use IDENTITY, not a sign lookup derived from validation/final data. Add unit tests for positive, negative and sign-changing synthetic functions.

The function must not receive direct precomputed `1/Delta`, `Delta**p`, optical Lorentzian weights, or the paper's final formula. The chart is the **only** allowed deterministic frequency-gap transformation in this ticket.

For each target/channel, evaluate every eligible `(transform, lambda)` on VALIDATION only. Record condition number, solver residual, relative L2, absolute RMS, and stabilized pointwise relative `q95` with floor `tau=1e-6` times TRAIN coefficient RMS.

A candidate passes when:

```text
validation relative L2 < 1.0%
validation stabilized pointwise q95 < 5.0%
retained design condition <= 1e5
all values finite
LOG_FIXED_SIGN predictions preserve the frozen TRAIN sign
```

Choose among passing candidates by minimal pointwise q95, then minimal relative L2, then larger `lambda_s`, then `IDENTITY` for exact ties. If any active coefficient has no eligible passing candidate, STOP without SPECTRAL_FINAL, do not change chart/basis/threshold in this task.

Inactive channels are represented as numerical zero with their train-data activity threshold recorded; they remain subject to reserved-data absolute contribution checks.

## 9. Freeze chronology and reserved continuous coefficient test

Before evaluating any spectral-final coefficient table, write and hash **`OPTICAL_FUNCTION_SELECTION_FREEZE.json`** containing:

- all point/split manifest hashes and roles;
- fixed raw observable and channel definitions/hashes;
- 16-jet design hash, full activity/noise decision per target;
- frozen chart, domains and knots;
- selected transforms, penalties, coefficient arrays/scales;
- training/validation data hashes and metrics;
- code/dependency versions and numerical budget status;
- evidence that spectral-final coefficients and periodic-test features/labels are still unobserved.

Only then measure the 96 SPECTRAL_FINAL spectra with the same raw-Kubo/structural six-channel tomography procedure. No refitting.

For every active coefficient require:

```text
SPECTRAL_FINAL relative L2 < 1.5%
SPECTRAL_FINAL stabilized pointwise q95 < 7.5%
```

For inactive channels require their measured contribution RMS `<= max(100 * subset-noise contribution RMS, 1e-7 * max_training_active_contribution_RMS)` using the corresponding pre-frozen noise statistics. Also test one independent **new frozen 16-jet bank**, seed `20261031`, on the first eight SPECTRAL_FINAL spectra sorted lexicographically, comparing the already frozen coefficient functions to raw labels, without retraining. Require per-spectrum response relative L2 `<1%` or absolute fallback near zero.

If any gate fails, preserve all evidence and stop without periodic-test exposure.

If all pass, write **`OPTICAL_CONTINUOUS_FUNCTION_FREEZE.json`**; its status is `functional_learned`, not `analytically_verified`.

## 10. Genuinely new periodic Hamiltonian test

Only after the continuous coefficient freeze may the final periodic models be evaluated. Fix two new families now; they have not been used in optical T001:

\[
H(k)=d_0(k)I+d_x(k)\sigma_x+d_y(k)\sigma_y+d_z(k)\sigma_z,
\]

\[
\begin{aligned}
d_0 &= a\sin k_x+b\sin k_y,\\
d_x &= t_x\sin k_x+u\sin(k_x+k_y),\\
d_y &= t_y\sin k_y+v\sin(k_x-k_y),\\
d_z &= m+z_x\cos k_x+z_y\cos k_y+z_m\cos(k_x+k_y).
\end{aligned}
\]

Fixed final configurations:

| ID | a | b | tx | ty | u | v | m | zx | zy | zm |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| OPT_F1 | +0.12 | -0.09 | 0.85 | 1.05 | +0.12 | -0.11 | 2.18 | 0.48 | 0.45 | 0.10 |
| OPT_F2 | -0.14 | +0.07 | 1.10 | 0.82 | -0.10 | +0.14 | 2.35 | 0.52 | 0.50 | 0.09 |

`N=32` endpoint-excluded BZ grid; `omega = [1.35,2.45,3.70,5.10,6.60]`, `eta=0.12`, exactly two targets per model/frequency: 20 final blocks. The metric/curvature path uses analytic \(\partial_iH\) and spectral-projector derivatives, not finite differences of raw eigenvectors.

Before opening raw labels/features, analytic bound checks may establish gap safety and train-range coverage:

\[
2(m-|z_x|-|z_y|-|z_m|)\le\Delta(k)
\le 2\sqrt{(|t_x|+|u|)^2+(|t_y|+|v|)^2+(|m|+|z_x|+|z_y|+|z_m|)^2}.
\]

These bounds place OPT_F1/OPT_F2 inside the declared gap range, with \(\mu=0\) in the global filling gap even with `d0` tilt. If the actual program finds a gap/domain violation, stop rather than replacing a final model or extrapolating.

For each grid point obtain raw `gap` and `omega`, evaluate the **frozen** coefficient functions, multiply only the six generic structural-channel values, and compare the pointwise predicted labels with independent raw-Kubo evaluation.

For each 20-block pair report:

\[
R=\frac{\|Y_{\rm pred}-Y_{\rm raw}\|_2}{\|Y_{\rm raw}\|_2}
\]

if the raw norm is `>=1e-10`; otherwise use absolute pointwise RMS and record that fallback. Fixed success thresholds:

```text
every non-near-zero final block relative L2 < 1%
equal-block RMS relative L2 < 0.5%
near-zero blocks absolute pointwise RMS < 1e-8
```

Report both targets separately; never discard difficult frequencies or points. No fitting, hyperparameter changes, extra final models, or reconsidered channel activity after any final label is exposed. OPT_F1/F2 then become permanently exposed for this experiment.

Any BZ-integrated spectrum can be reported as an additional diagnostic but is **not** the definition of pointwise success.

## 11. Integrity and regression checks

At minimum:

1. Existing raw optical tensor, both ordered terms, target projections and curvature convention preserved exactly.
2. Label module has no import path to geometry/discovery/benchmark code; run the transitive import-graph negative controls.
3. Six-channel rank and subset stability at every new measured spectrum.
4. `LOG_FIXED_SIGN` positive/negative/sign-changing synthetic tests and saved scale restoration.
5. Coordinate chart bijection, source-only provenance, serialized predictions and extrapolation rejection.
6. Frozen-only access to SPECTRAL_FINAL and OPT_F1/F2; negative access tests before gates.
7. No leakage of validation/final data into training normalization, knots, activity decisions or penalties.
8. One inexpensive old Q1, Mitscherling, Xiang and T001 fixture check without recomputing historical full runs.
9. Freeze/hash chronology verifies design before labels, model selection before spectral final, coefficient freeze before periodic final.
10. Preserve failures and actual attempts; never silently repair by changing physics conventions or dropping observations.

## 12. Explicit resource ceiling and user approval gate

**Authoritative ledger at accepted T001:** `588.094870400133 / 600` scientific-command seconds; remaining `11.905129599867` seconds.

This ticket proposes a **new ceiling of 700 cumulative seconds** and an **OPTICAL_T002 task cap of 75 additional scientific-command seconds** (per command `<=25` seconds, 2 CPU threads, 1 process, max 1 repair cycle). This **is not yet authorized** by the current handoff. Wen must explicitly approve the increase **before** any action that would consume past the previous 600-second ceiling. Do not reset or replace the append-only historical ledger.

Until that approval is recorded, local Codex may inspect, write code/docs/tests and prepare/freeze deterministic designs under the current limit, but must not run a broad spectral sweep or fit likely to exceed the remaining 11.905 seconds. Return `BUDGET_STOP` if the full task cannot be executed under the authorized ceiling. User forwarding this file alone does not imply budget-raising consent.

Do not install new dependencies, use paid APIs, spawn subagents, or push commits to GitHub without separate authorization.

## 13. Required output

One archive named `OPTICAL_T002_return.zip`, containing:

```text
report.md
OPTICAL_T002_SPECTRAL_DESIGN_FREEZE.json
OPTICAL_FUNCTION_SELECTION_FREEZE.json  # only if reached
OPTICAL_CONTINUOUS_FUNCTION_FREEZE.json # only if reached
spectral_points.csv
full_six_channel_tomography.csv
channel_activity.csv
coefficient_fit_path.csv
coefficient_validation.csv
coefficient_spectral_test.csv          # only if opened
fresh_jet_transfer.csv                # only if opened
periodic_final_response_errors.csv    # only if opened
coefficient_surface_samples.csv
generic_api_change_justification.md   # if generic code changes
actual code/diff and tests
commands, stdout/stderr, Python/package versions
source, dataset and model hashes
freeze and test-exposure chronology
updated cumulative numerical budget ledger
git status before/after; known older dirty changes preserved
remaining uncertainties, including any failed gate
```

Each table records **both optical targets** and original six channel names (even if some are inactive). Save the frozen functions in machine-readable format with an API example of prediction using raw `Delta`, `omega` and `eta`.

Allowed return statuses: `READY_FOR_REVIEW`, `FAILED`, `BLOCKED`, `BUDGET_STOP`. Stop immediately after the return. No symbolic distillation, optical source-answer comparison, nonlinear magnetization work, or new observable in this task.

## 14. What success would and would not mean

A complete pass establishes reusable **numerical discovery of unknown optical spectral-frequency coefficient surfaces**, their selective structural support, and generalization to fresh periodic two-band Hamiltonians at fixed `eta=0.12`.

It does **not** establish a unique basis-independent integrand, recovery for arbitrary broadening, an exact closed-form equation, or analytical proof. The online advisor will compare the frozen learned result with the published source only after accepting the untouched-test evidence.
