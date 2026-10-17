# TASK_MITS_DC_T003R3 — Continuous-domain coefficient learning

Version: 1.0
Task ID: `MITS_DC_T003R3`
Status: PROPOSED; authorized only when Wen forwards this task.
Relationship: REVISE SAME CHECKPOINT after T003R2 failed continuous global transfer.

## 1. Scientific question

Can the Kubo-derived coefficient functions

\[
C_+(\xi_+),\qquad
C_-(\xi_-),\qquad
C_g(\xi_+,\xi_-)
\]

be learned accurately over a **continuous spectral domain**, including small tails and domain boundaries, without supplying any candidate energy formula?

The raw band-energy coordinates remain

\[
\xi_\pm=E_\pm-\mu.
\]

The structural decomposition remains

\[
Y_{xx}^{\rm Kubo}
=
C_+(\xi_+)v_{+,x}^2
+
C_-(\xi_-)v_{-,x}^2
+
C_g(\xi_+,\xi_-)g_{xx}.
\]

Dependency classes are reused from the pre-exposure T003R2 freeze. This task does not re-select them using M7/M8.

## 2. Exposed and reserved data

M7/M8 are permanently exposed. They may be reported only as diagnostics after the new model is frozen. They cannot be used for fitting, hyperparameter selection, stopping, or scientific acceptance.

Reserve two new full-Hamiltonian final tests M9/M10. Their parameters are fixed below and may not be changed after any response/feature evaluation.

Spectrum-only domain checks are allowed before freeze.

## 3. Reuse

Reuse without recomputation:

- raw Kubo implementation;
- spectral-projector geometry backend;
- coefficient-tomography jet machinery;
- discovered dependency freeze from T003R2;
- all generic spline/dependency code that remains correct.

Do not rerun the old coarse T003R2 coefficient learner.

The new scientific computation is additional coefficient tomography at newly specified continuous spectral points.

## 4. Fixed physical settings

```text
T = 0.15
Gamma = 0.18
energy quadrature = GL160 on [-4,4]
e = hbar = k_B = 1
```

Use exactly the validated 8-jet coefficient tomography design.

Tomography gates remain:

```text
rank = 3
condition <= 30
raw-Kubo reconstruction relative L2 <= 1e-10
independent-subset coefficient discrepancy <= 1e-8
```

## 5. Expanded continuous spectral domain

Use fixed raw domains

```text
xi_plus  in [-1.5, 8.0]
xi_minus in [-8.2, 1.0]
physical gap: xi_plus - xi_minus > 1.0
```

No fitted model is allowed to evaluate outside its actual training-support domain.

### Generic coordinate warp

As before,

\[
u(\xi)=\operatorname{asinh}(\xi/0.18).
\]

Public inputs and returned functions remain in raw \(\xi\).

## 6. Continuous tomography design

The complete train/validation/final point sets must be generated and hashed **before any new coefficient value is measured**.

### 6.1 C_plus line

Because the dependency \(C_+=C_+(\xi_+)\) was frozen before M7/M8 exposure, measure it along

```text
xi_minus = -2.6
xi_plus in [-1.5, 8.0]
```

which satisfies gap > 1.0 across the line.

Construct in warped coordinate `u_plus`:

- 49 TRAIN nodes equally spaced including both endpoints;
- 48 VALIDATION nodes at interval midpoints;
- 48 SPECTRAL_FINAL nodes at alternating quarter-points, distinct from both train and validation.

Do not use a lattice subset from the old spectral-node table.

### 6.2 C_minus line

Measure along

```text
xi_plus = 2.2
xi_minus in [-8.2, 1.0]
```

which satisfies gap > 1.0.

Use the same nested 49 / 48 / 48 warped-coordinate construction.

### 6.3 C_g two-dimensional surface

Generate deterministic scrambled-Sobol points in the warped rectangle corresponding to the full domains above, rejecting points with gap <= 1.

Use fixed seed `20261017`.

Before any coefficient evaluation freeze:

```text
320 TRAIN points
96 VALIDATION points
96 SPECTRAL_FINAL points
```

Additionally add 24 deterministic TRAIN boundary anchors spanning the four domain edges wherever gap > 1. These anchors are training coverage, not validation/test points.

The three splits must be disjoint.

Save and hash all point sets before tomography.

## 7. Dynamic-range-aware target representation

For each coefficient learner compare two **generic** target representations:

```text
IDENTITY
LOG_POSITIVE
```

### IDENTITY

Fit the physical coefficient directly.

### LOG_POSITIVE

Eligible only if every training coefficient is strictly positive and finite.

Fit

\[
z=\log(C/C_0),
\]

where \(C_0\) is the training geometric-mean scale computed from that coefficient's training data only.

Prediction is

\[
C=C_0 e^{\hat z}.
\]

This is a generic dynamic-range transform; it supplies no spectral formula.

If any training value is nonpositive, LOG_POSITIVE is ineligible and recorded as such.

## 8. Smooth models

### C_plus / C_minus

For each target representation use:

```text
cubic B-spline
n_basis = 24
fixed warped domain
```

Smoothness path:

```text
lambda_s =
[0, 1e-10, 1e-9, 1e-8, 1e-7, 1e-6, 1e-5, 1e-4]
```

### C_g

For each target representation use:

```text
tensor cubic B-spline
n_basis = 20 x 20
same fixed warped domain
```

with the same lambda path and second-difference roughness penalty.

Use deterministic solvers only.

## 9. Continuous validation metrics

Do not select only by global coefficient relative L2.

For a prediction \(p_i\) and tomography value \(c_i\), define the stabilized pointwise relative error

\[
e_i=
\frac{|p_i-c_i|}
{\max(|c_i|,\tau C_{\rm rms})},
\qquad
\tau=10^{-6},
\]

where \(C_{\rm rms}\) is the training RMS for that coefficient.

For every candidate record:

- ordinary relative L2;
- absolute RMS;
- median \(e_i\);
- 95th percentile \(e_i\);
- maximum \(e_i\);
- sign violations;
- retained condition number.

Eligibility:

```text
finite
retained condition <= 1e5
no sign violation for LOG_POSITIVE by construction
```

Selection on VALIDATION:

1. require relative L2 < 0.5%;
2. require stabilized pointwise q95 < 2%;
3. among passing candidates minimize q95;
4. then relative L2;
5. then larger lambda_s;
6. then prefer IDENTITY only for an exact tie.

If any coefficient has no passing candidate, stop without opening SPECTRAL_FINAL or M9/M10.

## 10. Coverage guard

Every frozen coefficient model must store:

- raw dependency domains;
- actual train minimum/maximum;
- coordinate warp;
- basis knots;
- nearest training-support diagnostics.

For univariate functions prediction outside the train min/max is prohibited.

For C_g, prediction outside the fixed rectangle or gap <= 1 is prohibited.

Before opening M9/M10, spectrum-only checks must verify that every final-Hamiltonian point lies in supported domains.

If not, stop; do not extrapolate.

## 11. Continuous spectral-final test

Only after model-selection freeze evaluate the 48 + 48 + 96 SPECTRAL_FINAL tomography points.

No refitting.

For each coefficient require:

```text
relative L2 < 1%
stabilized pointwise q95 < 3%
```

If all pass, write

```text
CONTINUOUS_COEFFICIENT_FREEZE.json
```

Otherwise stop.

## 12. Fresh global Hamiltonians

Reserve:

```json
[
  {
    "id": "M9",
    "cx": 0.31,
    "cy": 0.16,
    "ax": 1.12,
    "ay": 0.84,
    "m": 3.85,
    "bx": 1.08,
    "by": 0.88
  },
  {
    "id": "M10",
    "cx": -0.22,
    "cy": -0.29,
    "ax": 0.94,
    "ay": 1.09,
    "m": 3.70,
    "bx": 0.90,
    "by": 1.10
  }
]
```

Use the existing periodic two-band model convention.

Final settings:

```text
N = 64
mu = -1.5, -0.8, 0.0, 0.8, 1.7
T = 0.15
Gamma = 0.18
GL160 [-4,4]
```

Before any raw response/geometry evaluation, spectrum-only domain checks must pass.

No refitting after first M9/M10 response/feature evaluation.

Final acceptance:

```text
every M9/M10 block relative L2 < 1%
equal-block RMS < 0.5%
```

M9/M10 become permanently exposed after evaluation.

## 13. Exposed diagnostic M7/M8

Only after M9/M10 are complete may the frozen model optionally be evaluated on already-exposed M7/M8.

Report them under:

```text
EXPOSED_DIAGNOSTIC_ONLY
```

They do not enter acceptance.

## 14. Package requirements

Extend the generic coefficient-function framework with:

- frozen dependency-specific samplers;
- target transforms `IDENTITY` and `LOG_POSITIVE`;
- continuous validation metrics;
- coverage guards.

No Mitscherling-specific energy formula may appear in the generic learner.

Preferred generic API concept:

```python
fit_coefficient_function(
    raw_coordinates=...,
    measured_coefficients=...,
    dependency=("xi_plus",),
    target_transforms=["identity", "log_positive"],
    spline_config=...,
    validation=...,
)
```

The same machinery must work for arbitrary coefficient names and raw spectral coordinates.

## 15. Required tests

At least:

1. positive multi-decade synthetic function chooses/handles LOG_POSITIVE without sign failure;
2. sign-changing synthetic function rejects LOG_POSITIVE;
3. coefficient tail interpolation between train points passes pointwise metrics;
4. univariate coverage guard rejects outside train support;
5. full-2D gap/domain guard rejects invalid points;
6. continuous train/validation/final point sets are disjoint and frozen before coefficient evaluation;
7. final global gate cannot open before continuous coefficient freeze;
8. no source spectral weights or hand-built energy functions are constructed;
9. existing tomography integrity tests remain passing.

Synthetic functions must be unrelated to Mitscherling.

## 16. Prohibited

Do not:

- use the paper's final coefficient functions;
- use Ipp/Imm/Ipm as learner inputs;
- use gap powers or inverse gaps;
- use M7/M8 for tuning or acceptance;
- modify M9/M10 after exposure;
- extrapolate beyond measured training support;
- train a neural network;
- run symbolic regression;
- relax thresholds after seeing final data.

## 17. Budget

Read the authoritative project ledger first.

Latest reviewed cumulative use:

```text
500.3656062 / 600 s
```

Authorize:

```text
task scientific-command budget <= 75 s
per command <= 30 s
project cumulative <= 600 s
threads = 2
workers = 1
repair cycles <= 2
```

Stop before the project ceiling.

## 18. Required return

Return exactly:

```text
MITS_DC_T003R3_return.zip
```

with at least:

- `report.md`
- frozen continuous spectral point manifest;
- tomography checks;
- transform/smoothness candidate table;
- validation metrics including q95;
- selection freeze;
- continuous spectral-final metrics;
- `CONTINUOUS_COEFFICIENT_FREEZE.json` if successful;
- M9/M10 response errors if gate opens;
- sampled frozen coefficient functions;
- code/tests/diff;
- exact commands/logs;
- updated budget ledger;
- hashes/manifests;
- remaining uncertainties.

Return status:

```text
READY_FOR_REVIEW
FAILED
BLOCKED
BUDGET_STOP
```

Do not start symbolic distillation afterward.

## 19. Interpretation

A pass would show that:

- structural coefficients are directly identifiable from Kubo;
- relevant raw spectral variables can be selected automatically;
- smooth coefficient functions can be learned across a continuous spectral domain and dynamic range;
- the frozen functions transfer to unseen periodic Hamiltonians.

It is still numerical functional recovery, not an exact analytical identity.
