# TASK_MITS_DC_T003R — Coefficient tomography + smooth functional discovery

Version: 1.0
Task ID: `MITS_DC_T003R`
Status: PROPOSED; authorized only when Wen forwards this task.
Relationship to prior task: **REVISE SAME CHECKPOINT** after `MITS_DC_T003` failed validation.

## 1. Scientific question

Can the longitudinal two-band DC Kubo observable determine the unknown spectral coefficient functions autonomously when:

1. the structural channels are supplied manually;
2. coefficient values are first identified by isospectral/local-jet tomography;
3. the energy dependence is then learned by a generic smooth spline;
4. no candidate energy functions, gap powers, inverse gaps, spectral primitives, or published final formula are supplied?

The target representation is

\[
Y_{xx}^{\rm Kubo}
=
C_+(\xi_+,\xi_-)\,v_{+,x}^2
+
C_-(\xi_+,\xi_-)\,v_{-,x}^2
+
C_g(\xi_+,\xi_-)\,g_{xx},
\]

where

\[
\xi_\pm=E_\pm-\mu,\qquad \xi_+-\xi_->1.
\]

The functions \(C_+,C_-,C_g\) are unknown.

## 2. Why T003 is revised

Do not rerun the failed T003 model.

T003 established that a uniform 16 x 10 tensor spline in

\[
(\bar\xi,\Delta)
\]

does not adequately resolve this observable. The new task changes two methodological ingredients:

- use the raw individual band energies \((\xi_+,\xi_-)\), which are an invertible, answer-independent change of spectral coordinates;
- identify coefficients at fixed spectral points before fitting their functional dependence.

M7/M8 remain unexposed and reserved.

## 3. Raw Kubo label

Use the same validated matrix-resolvent definition:

\[
Y_{xx}
=
\pi\int d\epsilon\,[-f'(\epsilon)]
\operatorname{tr}[A v_x A v_x].
\]

Fixed:

```text
T = 0.15
Gamma = 0.18
energy quadrature = existing validated GL160 on [-4,4]
e = hbar = k_B = 1
```

Do not use the final decomposed formula anywhere in label generation.

## 4. Local two-band jet tomography

This observable is pointwise in momentum. Therefore coefficient identification does not require a full periodic Bloch Hamiltonian at this stage.

At every chosen spectral point \((\xi_+,\xi_-)\), construct a canonical nondegenerate local Hamiltonian in its instantaneous band basis,

\[
H_{\rm loc}
=
\begin{pmatrix}
\xi_+ & 0\\
0 & \xi_-
\end{pmatrix},
\qquad \mu=0.
\]

Generate deterministic Hermitian velocity/current jets

\[
v_x=
\begin{pmatrix}
a & z\\
z^* & b
\end{pmatrix},
\]

with independently varied real `a`, real `b`, and complex `z`.

For each jet:

- compute the raw Kubo label through the same matrix-resolvent backend;
- define
  \[
  v_{+,x}=a,\qquad v_{-,x}=b;
  \]
- construct \(g_{xx}\) through the generic spectral-projector derivative/interband backend from `H_loc` and `v_x`, not through a paper formula.

Use at least 8 deterministic jets per spectral point. Design them so the local structural matrix

\[
G=
[v_{+,x}^2,\;v_{-,x}^2,\;g_{xx}]
\]

has condition number `< 10` whenever possible and always `< 30`. If a point exceeds 30, record it and stop rather than silently replacing points after observing coefficient values.

At each spectral point solve the overdetermined unregularized least-squares problem

\[
\mathbf y=G\mathbf C
\]

for

\[
\mathbf C=(C_+,C_-,C_g)^T.
\]

This stage is **coefficient tomography**, not ML.

Required tomography diagnostics:

```text
relative reconstruction residual <= 1e-10
rank = 3
condition number <= 30
independent jet subsets give coefficient relative discrepancy <= 1e-8
```

Use absolute error when a coefficient norm is near zero.

## 5. Spectral sampling

Use raw individual band energies, not `xi_bar` and `gap`.

Define a fixed one-dimensional node set dense near the Fermi level:

```text
[-7.5, -5.0, -3.5, -2.5, -1.8, -1.2, -0.8, -0.55,
 -0.38, -0.26, -0.18, -0.12, -0.06, 0.0,
  0.06, 0.12, 0.18, 0.26, 0.38, 0.55, 0.8, 1.2,
  1.8, 2.5, 3.5, 5.0, 7.5]
```

Take Cartesian pairs `(xi_plus, xi_minus)` and keep only points satisfying

```text
xi_plus > xi_minus
xi_plus - xi_minus > 1.0
xi_plus in [-1.2, 7.2]
xi_minus in [-7.7, 0.8]
```

The dense spacing near zero is a generic resolution choice based on the known thermal/broadening scale, not on the published coefficient formula.

Before fitting, split spectral points deterministically:

- training: hash(point) mod 10 in {0,...,6}
- validation: hash(point) mod 10 in {7,8}
- spectral final test: hash(point) mod 10 == 9

Use a fixed explicit deterministic integer hash in code; do not use Python's randomized `hash()`.

Freeze this split before coefficient values are computed.

## 6. Smooth functional learner

The spline learner receives the tomographically measured table

```text
xi_plus, xi_minus, C_plus, C_minus, C_g
```

and nothing else.

Implement/reuse a generic coefficient-table learner.

### Coordinate warping

For numerical resolution only, internally map each raw band energy to

\[
u(\xi)=\operatorname{asinh}\left(\frac{\xi}{E_s}\right),
\qquad
E_s=\max(T,\Gamma)=0.18.
\]

This monotonic answer-independent warp is part of spline coordinate conditioning only. Public inputs/outputs remain functions of raw \(\xi_\pm\).

Do not supply `1/xi`, gap powers, Fermi functions, Lorentzians, or paper spectral weights to the learner.

### Spline

For every coefficient function use a tensor-product cubic spline in `(u_plus,u_minus)`.

Use:

```text
degree = 3
n_basis = 18 x 18
```

Place knots uniformly in the fixed warped coordinate domain corresponding to:

```text
xi_plus  in [-1.2, 7.2]
xi_minus in [-7.7, 0.8]
```

Use the same second-difference smoothness penalty machinery already implemented.

Fit each coefficient surface directly to tomography values. No structural group sparsity is needed in this task because the structural identifiability problem was separated upstream.

Smoothness path:

```text
lambda_s = [0, 1e-8, 1e-7, 1e-6, 1e-5, 1e-4, 1e-3]
```

Select independently for each coefficient using spectral validation points.

Primary coefficient validation metric:

\[
\frac{\|C_{\rm pred}-C_{\rm tomo}\|_2}
{\max(\|C_{\rm tomo}\|_2,\epsilon_C)}
\]

with an explicitly recorded `epsilon_C` based only on training RMS, e.g. `1e-8 * train_RMS`.

Also report absolute RMS.

## 7. Spectral-function acceptance

Before any M7/M8 evaluation require:

- tomography gates all pass;
- each coefficient surface validation relative L2 `< 1%`, unless its validation norm is below the near-zero threshold, in which case use absolute RMS `< 1e-6`;
- spectral-final-test coefficient relative L2 `< 2%`;
- spline solve residual/KKT `< 1e-10`;
- no final/paper formula was used.

If these fail, stop. Do not open M7/M8.

Write

```text
COEFFICIENT_FUNCTION_FREEZE.json
```

only after the coefficient surfaces pass.

## 8. Global Hamiltonian verification

After coefficient-function freeze, evaluate the learned formula on the already prepared global periodic Hamiltonians.

Use:

```text
M4 : exposed diagnostic only
M7, M8 : untouched final Hamiltonians
mu = -1.5, -0.8, 0.0, 0.8, 1.7
Gamma = 0.18
T = 0.15
N = 64
```

For each global sample compute raw

\[
\xi_\pm=E_\pm-\mu
\]

and structures

\[
v_{+,x}^2,\quad v_{-,x}^2,\quad g_{xx}
\]

using the accepted spectral geometry backend.

Predict

\[
\widehat Y
=
\widehat C_+(\xi_+,\xi_-)v_{+,x}^2
+
\widehat C_-(\xi_+,\xi_-)v_{-,x}^2
+
\widehat C_g(\xi_+,\xi_-)g_{xx}.
\]

No refitting.

Final success:

```text
every M7/M8 block relative L2 < 1%
equal-block RMS < 0.5%
```

M7/M8 become exposed after this evaluation.

## 9. Important interpretation

This task does not use LASSO over energy functions.

It separates:

```text
raw Kubo
-> coefficient tomography at fixed spectral point
-> smooth unknown C_a(xi_plus,xi_minus)
-> frozen global-Hamiltonian prediction
```

A pass establishes numerical functional recovery. It is not yet symbolic discovery and not an analytical proof.

## 10. Generic package integration

Add/reuse generic modules rather than benchmark-only code.

Suggested API:

```python
table = tomograph_coefficients(
    spectral_points=...,
    jet_generator=...,
    label_fn=raw_kubo_label,
    structure_fn=...,
)

model = SmoothCoefficientTableModel(
    spectral_names=["xi_plus", "xi_minus"],
    coefficient_names=["C_plus", "C_minus", "C_g"],
    coordinate_warp="asinh",
    energy_scale=0.18,
    degree=3,
    n_basis=[18,18],
)

model.fit(table.train, validation=table.validation)
```

The local-jet generator may be benchmark-specific, but the tomography linear algebra and coefficient-table spline model should be generic.

Keep the failed T003 response-level smooth model in the repository as evidence/baseline; do not delete it.

## 11. Prohibited

Do not:

- use T001/T002 fitted constants or source coefficients;
- compute `Ipp`, `Imm`, `Ipm` as learner inputs;
- use final paper spectral weights;
- use LASSO over gap/energy powers;
- train a neural network;
- symbolically regress coefficients;
- change M7/M8 after exposure;
- fit on M7/M8;
- claim exact formula recovery.

## 12. Resource budget

Authoritative project ledger must be read first.

Latest reviewed cumulative use:

```text
456.831187 s / 600 s
```

Authorize this revision:

```text
task scientific-command budget <= 95 s
per command <= 30 s
project cumulative <= 600 s
threads = 2
workers = 1
repair cycles <= 2
```

Tomography is local 2 x 2 work and should be cheap. Reuse all valid global caches.

## 13. Required return

Return

```text
MITS_DC_T003R_return.zip
```

with at least:

- `report.md`
- `tomography_points.csv`
- `tomography_checks.csv`
- `coefficient_fit_path.csv`
- `coefficient_validation.csv`
- `coefficient_spectral_test.csv`
- `COEFFICIENT_FUNCTION_FREEZE.json` if successful
- sampled coefficient surfaces
- M7/M8 response errors if the freeze gate opens
- changed source/tests
- exact commands/logs
- updated budget ledger
- manifests/hashes
- remaining uncertainties

Return status:

```text
READY_FOR_REVIEW
FAILED
BLOCKED
BUDGET_STOP
```
