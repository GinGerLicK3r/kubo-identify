# TASK_MITS_DC_T003_SMOOTH_COEFF — Replace hand-crafted energy powers by smooth coefficient discovery

Version: 1.0  
Task ID: `MITS_DC_T003`  
Status: PROPOSED; authorized only when Wen forwards this file to the local Codex/verifier.  
Scientific role: implementation + bounded verification of the new **base model** for formula discovery.

## 1. Scientific question

Can the existing raw-matrix Kubo calculation for the Mitscherling two-band longitudinal DC observable be represented as

\[
Y_{xx}^{\rm Kubo}(\mathbf k)
=
\sum_a C_a(\bar\xi,\Delta)\,G_a(\mathbf k),
\]

where the structural/geometric channels \(G_a\) are supplied manually, but the spectral coefficient functions
\(C_a\) are learned as generic smooth functions **without supplying powers such as**
\(\Delta^{-1},\Delta,\Delta^2\), the primitive spectral integrals \(I_{++},I_{--},I_{+-}\), or the published final formula?

This task replaces the old "energy basis + LASSO" discovery model by a smooth varying-coefficient model.

The raw Kubo label remains exactly the previously validated matrix-resolvent label. The primary geometry backend remains the validated spectral-projector backend from `MITS_DC_T002`.

## 2. Claim boundary

This is an implementation/validation task for the method, not a new blind literature-discovery claim.

The local repository has already been exposed to the previous T001/T002 sparse-regression results. Therefore do **not** claim that this run is source-blind with respect to Mitscherling. The scientifically meaningful question is narrower:

> If the algorithm is given only the raw Kubo labels, raw spectral coordinates, and structural channels, can a generic smooth learner recover accurate coefficient surfaces without being handed candidate energy functions?

For future papers, this smooth method should be run before any hand-crafted LASSO/source-answer comparison.

## 3. Non-negotiable separation of paths

### Label path

Reuse or generate labels only through the existing raw matrix Kubo backend:

\[
Y_{xx}^{\rm Kubo}(\mathbf k)
=
\pi\int d\epsilon\,[-f'(\epsilon)]
\,\mathrm{tr}
[A(\epsilon,\mathbf k)v_x(\mathbf k)
 A(\epsilon,\mathbf k)v_x(\mathbf k)].
\]

The Kubo module must not import the smooth-coefficient module, band geometry, candidate structures, source formula, or T001/T002 fitted coefficients.

### Feature path

Independently diagonalize \(H\), compute band energies/velocities, and use the T002 spectral-projector geometry backend.

For each sample define only the raw spectral coordinates

\[
\bar\xi
=
\frac{E_++E_-}{2}-\mu,
\qquad
\Delta=E_+-E_- > 0.
\]

Do **not** provide transformed spectral inputs such as

\[
1/\Delta,\quad \Delta^2,\quad
I_{++},\quad I_{--},\quad I_{+-},
\]

or any paper-specific spectral weight.

## 4. Fixed first benchmark

Use units `e = hbar = k_B = a = 1`.

For this first smooth-coefficient benchmark fix

```text
T = 0.15
Gamma = 0.18
N = 64
energy quadrature order = 160
```

Use chemical potentials

```text
mu = -1.5, -0.8, 0.0, 0.8, 1.7
```

Existing cached T001/T002 labels for `mu = -1.5, 0.0, 1.7` at `Gamma=0.18` must be reused when provenance/hash checks pass. Compute only the missing exposed-model conditions `mu=-0.8,+0.8`.

Do not regenerate a valid cached raw Kubo block merely for convenience.

## 5. Hamiltonian split

Reuse the already exposed Hamiltonians:

```text
M1, M2, M3 : training
M4         : validation
M5, M6     : previously exposed diagnostics only
```

Do not call M5/M6 untouched tests.

Add two new final-test Hamiltonians, reserved until the model-selection freeze:

```json
[
  {
    "id": "M7",
    "cx": 0.28,
    "cy": -0.34,
    "ax": 1.05,
    "ay": 0.92,
    "m": 3.65,
    "bx": 1.00,
    "by": 0.95,
    "role": "final_test"
  },
  {
    "id": "M8",
    "cx": -0.18,
    "cy": 0.27,
    "ax": 0.88,
    "ay": 1.18,
    "m": 3.55,
    "bx": 0.92,
    "by": 1.05,
    "role": "final_test"
  }
]
```

Use the same internal-pseudospin Hamiltonian convention already implemented in `mits_dc_model.py`:

\[
H =
d_0 I+d_x\sigma_x+d_y\sigma_y+d_z\sigma_z,
\]

with

\[
d_0=c_x\cos k_x+c_y\cos k_y,\quad
d_x=a_x\sin k_x,\quad
d_y=a_y\sin k_y,\quad
d_z=m-b_x\cos k_x-b_y\cos k_y.
\]

Before any final-test response/feature evaluation, verify the analytic lower gap bound

\[
\Delta_{\min}\ge 2(m-b_x-b_y)>1.
\]

Spectrum-only safety checking of M7/M8 is allowed before freeze; response/features are not.

## 6. Structural channels

The learner is given the following structural channels only:

```text
vpx2 = (partial_x E_plus)^2
vmx2 = (partial_x E_minus)^2
gxx
gyy       # decoy
gxy       # decoy
```

Use the spectral-projector/interband geometry backend accepted in T002 for `gxx,gyy,gxy`.

No gap powers and no spectral integrals may be multiplied into these channels before learning.

Thus the model is

\[
\widehat Y
=
C_+(\bar\xi,\Delta)v_{+,x}^2
+
C_-(\bar\xi,\Delta)v_{-,x}^2
+
C_{xx}(\bar\xi,\Delta)g_{xx}
+
C_{yy}(\bar\xi,\Delta)g_{yy}
+
C_{xy}(\bar\xi,\Delta)g_{xy}.
\]

## 7. Generic smooth coefficient representation

Implement a reusable module, preferably

```text
src/qgeom/smooth_coeff.py
```

with a public class/function equivalent to

```python
SmoothCoefficientModel(
    spectral_names=["xi_bar", "gap"],
    structure_names=["vpx2", "vmx2", "gxx", "gyy", "gxy"],
    degree=3,
    n_basis=[16, 10],
    spectral_domain=[[-2.6, 2.6], [1.0, 12.5]],
)
```

Exact class naming may follow repository conventions, but the scientific API must remain generic.

### 7.1 Basis

Use tensor-product cubic B-splines:

\[
C_a(\bar\xi,\Delta)
=
\sum_{mn}\theta^{(a)}_{mn}
B_m(\bar\xi)B_n(\Delta).
\]

Use:

```text
degree xi = 3
degree gap = 3
n_basis xi = 16
n_basis gap = 10
```

Use the fixed spectral domains above, not test-derived min/max values.

Prefer a sparse design matrix because each cubic tensor-product basis row has local support.

Samples outside the fixed domain are a scientific stop; record the offending range rather than silently clipping.

### 7.2 Scaling

Training-only scaling:

- divide `y` by its training RMS;
- divide each structural channel \(G_a\) by its own training RMS;
- do not center either `y` or structural channels;
- retain all scales and restore physical coefficient surfaces on output.

Do not normalize using validation or final-test samples.

### 7.3 Smoothness penalty

For each channel's coefficient matrix \(\Theta_a\), use a second-difference roughness penalty in both spectral directions:

\[
R_a
=
\|D_{\xi}^{(2)}\Theta_a\|_F^2
+
\|\Theta_a(D_{\Delta}^{(2)})^T\|_F^2.
\]

The total smoothness penalty is

\[
\frac{\lambda_s}{2}\sum_a R_a.
\]

This is a generic numerical smoothness prior, not a paper-specific physics prior.

## 8. Channel sparsity

Use **group sparsity over whole coefficient surfaces**, not LASSO over individual spline coefficients.

The convex objective is

\[
\mathcal J(\theta)
=
\frac{1}{2M}\|y-Z\theta\|_2^2
+
\frac{\lambda_s}{2}\theta^TR\theta
+
\lambda_g\sum_a w_a\|\theta_a\|_2.
\]

Here each group `a` is all spline coefficients belonging to one structural channel.

Use group weights

\[
w_a=\frac{\|Z_a\|_F}{\sqrt{M}}
\]

computed on training data, so group penalties are not dominated by arbitrary feature scale.

Implement with deterministic proximal gradient/FISTA or another deterministic convex solver already available in the repository. Do not add a heavy optimization dependency solely for this task.

A group is active iff its fitted coefficient block has nonzero norm under the solver's numerical KKT tolerance. Do not use the Mitscherling answer to zero a group manually.

## 9. Hyperparameter selection

Use validation only.

### Stage A — smoothness

With `lambda_g = 0`, fit

```text
lambda_s in
[1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 1e-1, 1.0]
```

Select the `lambda_s` with minimum M4 aggregate relative L2 error. Ties within `1e-6` absolute validation error choose the larger `lambda_s`.

Freeze `lambda_s`.

### Stage B — group sparsity

Define

\[
\lambda_{g,\max}
=
\max_a
\frac{\|Z_a^Ty\|_2}{M w_a}.
\]

Use 17 log-spaced values from

\[
\lambda_{g,\max}
\quad\text{to}\quad
10^{-5}\lambda_{g,\max}.
\]

For every distinct active-channel support, refit with the same smoothness penalty but with the support fixed and `lambda_g=0`. This is the functional analogue of post-LASSO debiasing.

Selection rule:

1. an acceptable model must have **every M4 condition block** relative L2 error `< 1%`;
2. among acceptable models choose minimum active-channel count;
3. then minimum equal-condition RMS validation error;
4. ties choose larger `lambda_g`.

Do not use M5-M8 for hyperparameter or support selection.

If no model is acceptable, preserve the best validation path and return failure; do not alter knots, basis count, or thresholds in this task.

## 10. Numerical/KKT requirements

Before scientific interpretation require:

- spectral metric projector/interband/analytic cross-check relative L2 `<=1e-10` on M1, M2, M4;
- random gauge invariance `<=1e-10`;
- Kubo label imaginary residual `<=1e-10`;
- nonnegative symmetric label within existing T001 tolerance;
- minimum gap `>1`;
- proximal/KKT residual normalized `<=1e-8`;
- deterministic refit reproduction coefficient norm discrepancy `<=1e-10`.

Record actual values.

## 11. Freeze and final test

After support, `lambda_s`, scales, knot/basis definitions, and all coefficient blocks are selected, write an immutable

```text
SMOOTH_SELECTION_FREEZE.json
```

containing hashes of:

- configuration;
- training/validation datasets;
- fitted coefficient arrays;
- structural scales;
- y scale;
- spline knots;
- active channels;
- source files.

Only after this file exists may M7/M8 response/features be evaluated.

Generate final-test labels for M7/M8 for the five prescribed `mu` values at `Gamma=0.18`, `T=0.15`.

No refitting after first M7/M8 evaluation.

Primary final-test target:

```text
each M7/M8 condition block relative L2 < 1%
equal-block RMS < 0.5%
```

Failure is scientifically valid. Preserve it. Do not replace M7/M8 or alter the spline model after exposure.

M5/M6 may be reported separately as `previously_exposed_diagnostic`; never combine them with the new final-test metric.

## 12. Coefficient-surface outputs

After freeze, save numerical coefficient surfaces on the fixed diagnostic grid

```text
xi_bar : 81 equally spaced values in [-2.4, 2.4]
gap    : 81 equally spaced values in [1.2, 12.0]
```

for every channel.

Save:

```text
coefficient_surfaces.npz
coefficient_surface_samples.csv
channel_activity.csv
smoothness_path.csv
group_path.csv
response_errors.csv
spectral_ranges.json
SMOOTH_SELECTION_FREEZE.json
```

`coefficient_surface_samples.csv` should contain at least

```text
xi_bar,gap,C_vpx2,C_vmx2,C_gxx,C_gyy,C_gxy
```

in restored physical units.

Do **not** symbolically compare these surfaces with Mitscherling's final answer in this task. The online advisor will perform that comparison after receiving the frozen result.

## 13. Generic package integration

The new smooth-coefficient code must not be Mitscherling-specific.

Preferred separation:

```text
src/qgeom/smooth_coeff.py
    generic B-spline basis, smoothness penalty, group-sparse solver,
    prediction, coefficient-surface evaluation, serialization

src/qgeom/functional_discovery.py
    optional generic orchestration over spectral coordinates + structures

src/qgeom/mits_dc_smooth_run.py
    benchmark-specific data extraction and split only
```

If the repository already contains a spline coefficient learner from the earlier Q1/NN002 branch, inspect and reuse/refactor it rather than duplicating code. Preserve its tests and provenance.

Keep the old LASSO workflow intact as an optional baseline. Do not delete or silently replace it.

The intended long-term public API is conceptually:

```python
result = discover_smooth_coefficients(
    spectral_coordinates={"xi_bar": xi_bar, "gap": gap},
    structures={
        "vpx2": vpx2,
        "vmx2": vmx2,
        "gxx": gxx,
        "gyy": gyy,
        "gxy": gxy,
    },
    target=y_kubo,
    train_groups=...,
    validation_groups=...,
    config=...,
)

result.active_channels
result.coefficient("gxx", xi_bar=..., gap=...)
result.predict(...)
```

Adapt naming to existing repository conventions, but preserve this abstraction.

## 14. Tests required

At minimum add tests for:

1. tensor B-spline partition of unity on the fixed domain;
2. exact reproduction of a synthetic smooth coefficient problem;
3. a zero structural channel is eliminated by group sparsity;
4. physical-unit coefficient restoration after training scaling;
5. deterministic solver/KKT convergence;
6. serialization/deserialization round trip;
7. reserved final-test gate cannot be opened before freeze;
8. no transformed spectral variables (`1/gap`, `gap**2`, `Ipp`, `Ipm`, etc.) enter the smooth model;
9. Kubo code has no dependency on smooth coefficient or geometry modules;
10. T002 spectral metric checks remain passing.

For the synthetic recovery test, use generic functions unrelated to Mitscherling, e.g.

\[
C_1(x,d)=0.7+0.2x-0.05d,
\qquad
C_2(x,d)=\sin(0.5x)e^{-0.1d},
\]

with a third decoy channel identically zero. This validates the implementation without leaking the target paper.

## 15. Prohibited actions

Do not:

- use T001/T002 learned constants as initialization or targets;
- use the known source support to prune channels;
- feed `Ipp`, `Imm`, `Ipm`, gap powers, inverse gaps, or any paper-derived energy weight into the learner;
- inspect/use Mitscherling's final decomposed formula to tune this task;
- call M5/M6 untouched;
- inspect M7/M8 labels/features before freeze;
- tune basis size, knots, lambda grids, or thresholds after seeing M7/M8;
- introduce a neural network in this task;
- perform symbolic regression in this task;
- delete the old LASSO implementation;
- push to GitHub automatically unless Wen separately asks.

## 16. Resource budget

Read and preserve the existing cumulative budget ledger before doing scientific work.

The latest reviewed cumulative scientific-command time is approximately

```text
402.2312757 s / 600 s
```

but the repository ledger is authoritative.

For this task authorize:

```text
task scientific-command budget: <= 120 s
per scientific command: <= 35 s
project cumulative ceiling: 600 s
threads: 2
workers: 1
repair cycles after first attempt: <= 2
```

Use cached valid arrays aggressively. Missing cached blocks may be computed only as specified above.

Stop before exceeding the project ceiling and return partial evidence.

## 17. Required return

Return exactly one archive named

```text
MITS_DC_T003_return.zip
```

containing:

- `report.md`
- changed/new source code and tests or reviewable diff
- `SMOOTH_SELECTION_FREEZE.json`
- `coefficient_surfaces.npz`
- `coefficient_surface_samples.csv`
- `channel_activity.csv`
- `smoothness_path.csv`
- `group_path.csv`
- `response_errors.csv`
- `spectral_ranges.json`
- final config
- raw dataset/cache provenance and hashes
- test stdout/stderr
- exact commands actually executed
- dependency versions
- updated cumulative budget ledger
- source/file hashes
- git status before/after
- remaining uncertainties

Return status one of:

```text
READY_FOR_REVIEW
FAILED
BLOCKED
BUDGET_STOP
```

Do not start symbolic distillation or the Hall channel afterward.

## 18. Scientific success criterion

The task is successful if a frozen smooth varying-coefficient model:

1. was trained without supplied energy-function candidates;
2. selects a compact structural-channel set under the fixed validation rule;
3. predicts all fresh M7/M8 Kubo blocks below the fixed error thresholds;
4. returns stable numerical coefficient surfaces ready for post-freeze symbolic analysis.

A successful result is **numerical functional discovery**, not an analytical proof.
