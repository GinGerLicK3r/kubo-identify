# TASK_MITS_DC_T003R2 — Automatic spectral-dependency selection

Version: 1.0
Task ID: `MITS_DC_T003R2`
Status: PROPOSED; authorized only when Wen forwards this task.
Relationship: REVISE SAME CHECKPOINT after T003R narrowly failed coefficient validation.

## 1. Scientific question

Can the already-measured Kubo coefficient table autonomously determine:

1. which raw spectral variables each coefficient actually depends on; and
2. the smooth functional dependence within those variables,

without candidate energy functions, source weights, gap powers, inverse gaps, or the published Mitscherling formula?

The available raw coordinates remain

\[
\xi_+=E_+-\mu,\qquad
\xi_-=E_--\mu.
\]

The structural decomposition remains

\[
Y_{xx}^{\rm Kubo}
=
C_+\,v_{+,x}^2+
C_-\,v_{-,x}^2+
C_g\,g_{xx}.
\]

## 2. Reuse; do not recompute

Reuse the validated T003R files:

```text
tomography_train_validation.npz
tomography_points.csv
SPECTRAL_SPLIT_FREEZE.json
```

after provenance/hash checks.

Do not regenerate the 1,424 train/validation raw Kubo labels.

Do not change the spectral split.

Do not expose the 19 spectral-final points or M7/M8 until the new train/validation dependency models are frozen.

## 3. Generic dependency candidate classes

For **every** coefficient independently, fit the same four answer-independent model classes:

```text
CONST        : C = constant
XI_PLUS      : C = f(xi_plus)
XI_MINUS     : C = f(xi_minus)
FULL_2D      : C = f(xi_plus, xi_minus)
```

No coefficient is preassigned to a class.

Do not include source-specific combinations such as gap, xi_plus-xi_minus, products, Fermi functions, Lorentzians, or spectral integrals as learner coordinates.

The selection problem is therefore only:

> Which subset of the raw spectral coordinates is needed?

This is functional variable selection, not energy-function basis selection.

## 4. Spline representations

Use the same public raw coordinates and internal warp

\[
u(\xi)=\operatorname{asinh}(\xi/0.18).
\]

### CONST

One scalar parameter.

### XI_PLUS / XI_MINUS

Cubic B-spline:

```text
degree = 3
n_basis = 18
fixed domain:
    xi_plus  [-1.2, 7.2]
    xi_minus [-7.7, 0.8]
```

Use the relevant coordinate's domain only.

### FULL_2D

Keep the accepted T003R representation:

```text
degree = 3 x 3
n_basis = 18 x 18
same fixed warped domains
```

All models use training-only RMS scaling and physical-unit restoration.

## 5. Smoothness path

For every nonconstant model use exactly:

```text
lambda_s = [0, 1e-8, 1e-7, 1e-6, 1e-5, 1e-4, 1e-3]
```

Use the existing second-difference penalty.

Add a generic numerical-stability gate:

```text
retained design condition number <= 1e4
```

Models exceeding this are recorded but are not eligible for selection.

This prevents a nearly interpolating but grossly ill-conditioned spline from winning merely by a tiny validation advantage.

CONST has no smoothness parameter and is always numerically eligible when finite.

## 6. Validation selection

For each coefficient and each dependency class:

1. fit using training coefficient tomography only;
2. select the eligible `lambda_s` with minimum validation relative L2;
3. record absolute RMS, condition number, KKT/normal-equation residual, parameter count.

A class is scientifically acceptable when:

```text
validation relative L2 < 1%
```

unless the validation target is in the preexisting near-zero branch.

Across acceptable dependency classes choose by:

1. minimum number of raw spectral coordinates used:
   `CONST < univariate < FULL_2D`;
2. minimum validation relative L2;
3. lower parameter count;
4. larger lambda_s for exact ties.

This hierarchy is frozen before the task runs.

If any coefficient has no acceptable class, stop and return failure without opening reserved data.

## 7. Required dependency diagnostics

Save a generic empirical invariance table computed from the already-exposed coefficient tomography:

For each coefficient and coordinate, report within-equal-coordinate dispersion wherever at least two points share exactly that coordinate:

```text
max within-group range
RMS within-group standard deviation
number of repeated-coordinate groups
global coefficient RMS
normalized within-group dispersion
```

This diagnostic is evidence only; it must not override the validation-based model-selection rule.

## 8. Train/validation freeze

If all three coefficients pass, write:

```text
DEPENDENCY_SELECTION_FREEZE.json
```

containing:

- chosen dependency class for every coefficient;
- chosen lambda;
- knots/domains/warp;
- training scales;
- coefficient arrays;
- train/validation data hashes;
- split hash;
- source hashes.

Only after this file exists may the spectral-final points be measured.

## 9. Reserved spectral coefficient test

Measure the 19 existing `spectral_final` points using the unchanged coefficient-tomography pipeline.

No refitting.

For each coefficient require:

```text
spectral-final relative L2 < 2%
```

unless the near-zero rule applies.

If successful, write:

```text
COEFFICIENT_FUNCTION_FREEZE.json
```

and permanently expose those 19 points.

If unsuccessful, preserve failure and stop without M7/M8.

## 10. Untouched global-Hamiltonian test

Only after `COEFFICIENT_FUNCTION_FREEZE.json` exists evaluate M7/M8.

Use exactly:

```text
M7, M8
N = 64
T = 0.15
Gamma = 0.18
mu = -1.5, -0.8, 0.0, 0.8, 1.7
GL160 [-4,4]
```

Prediction:

\[
\widehat Y=
\widehat C_+(\xi_+,\xi_-)v_{+,x}^2+
\widehat C_-(\xi_+,\xi_-)v_{-,x}^2+
\widehat C_g(\xi_+,\xi_-)g_{xx}.
\]

The evaluation API must allow univariate models to ignore the unused coordinate internally while preserving the common coefficient-function interface.

No refitting after first M7/M8 exposure.

Final success:

```text
every M7/M8 block relative L2 < 1%
equal-block RMS < 0.5%
```

## 11. Package architecture

Extend the generic coefficient-table learner rather than add Mitscherling-specific conditionals.

Preferred abstraction:

```python
candidate_dependencies = [
    (),
    ("xi_plus",),
    ("xi_minus",),
    ("xi_plus", "xi_minus"),
]

result = select_spectral_dependencies(
    spectral=train_spectral,
    coefficients=train_coefficients,
    validation=validation,
    candidate_dependencies=candidate_dependencies,
    config=...
)
```

Each learned coefficient stores its own dependency tuple while exposing a common method:

```python
model.coefficient("C_plus", xi_plus=..., xi_minus=...)
```

Extra supplied coordinates are ignored only if they are not in that coefficient's frozen dependency set.

The framework should generalize later to more spectral variables.

## 12. Tests

Add at least:

1. synthetic coefficient depending only on first coordinate selects first-coordinate class;
2. synthetic coefficient depending only on second coordinate selects second-coordinate class;
3. genuine interaction surface requires FULL_2D;
4. constant coefficient selects CONST;
5. irrelevant-coordinate changes leave a frozen univariate prediction invariant;
6. dependency freeze serialization round trip;
7. stability-gate exclusion for condition number >1e4;
8. reserved spectral/global exposure blocked before freeze;
9. no source-derived spectral transforms are constructed;
10. all T003R tomography integrity tests remain passing.

Synthetic functions must be unrelated to Mitscherling.

## 13. Prohibited

Do not:

- use Mitscherling's final coefficient formula;
- use T001/T002 source coefficients as targets;
- construct `Ipp`, `Imm`, `Ipm` as learner inputs;
- use gap powers/inverse gaps/Fermi/Lorentzian candidate functions;
- manually assign C_plus to xi_plus or C_minus to xi_minus;
- lower the 1% validation threshold;
- change the existing spectral split;
- use neural networks or symbolic regression;
- expose spectral-final data before dependency freeze;
- expose M7/M8 before coefficient-function freeze.

## 14. Budget

Read the authoritative ledger first.

Latest reviewed cumulative use:

```text
462.5954093 / 600 s
```

Authorize:

```text
task scientific-command budget <= 65 s
per command <= 30 s
project cumulative <= 600 s
threads = 2
workers = 1
repair cycles <= 2
```

Most train/validation data already exist. Reuse them.

## 15. Required return

Return:

```text
MITS_DC_T003R2_return.zip
```

containing at least:

- `report.md`
- `dependency_candidates.csv`
- `dependency_selection.csv`
- `invariance_diagnostics.csv`
- `DEPENDENCY_SELECTION_FREEZE.json` if successful
- `coefficient_spectral_test.csv` if gate opened
- `COEFFICIENT_FUNCTION_FREEZE.json` if successful
- sampled frozen coefficient functions
- M7/M8 response errors if final gate opened
- changed source/tests
- commands/logs
- updated resource ledger
- hashes/manifests
- remaining uncertainties

Return status:

```text
READY_FOR_REVIEW
FAILED
BLOCKED
BUDGET_STOP
```

Do not start symbolic distillation afterward.

## 16. Scientific interpretation

A pass would establish:

- coefficient values are identifiable directly from raw Kubo data;
- the relevant raw spectral-variable dependence can itself be selected from data;
- generic splines recover the numerical functions;
- the frozen functions transfer to unseen full Hamiltonians.

It would still not be an exact symbolic identity or analytical proof.
