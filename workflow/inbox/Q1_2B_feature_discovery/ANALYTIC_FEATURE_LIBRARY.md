# Q1_2B feature-discovery preparation

## 1. Scientific objective

The completed Q1_2B calibration answered a restricted question: if the three source terms are supplied, can their coefficients be recovered from an independent pointwise Kubo kernel? The next question is harder:

> If the correct terms are embedded in a larger, symmetry-compatible feature library, can sparse regression select the correct first-order geometric structure without being told which columns are the source terms?

The observable is unchanged: the coefficient of `i q_x` in the symmetric `xy/yx` part of the reduced static interband paramagnetic kernel selected from the supplied manuscript. It is not a nonzero first-order antisymmetric Hall conductivity and not the complete symmetric conductivity including diamagnetic pieces.

The independent pointwise label remains `Y_K(k)`, generated through the accepted matrix/Kubo derivative path. No geometric formula may be used to construct `Y_K`.

## 2. Source first-order result

After stripping the common conductivity prefactor and setting e = hbar = a = 1, define

- `Delta = epsilon_C - epsilon_V`,
- `S_i = partial_i epsilon_V + partial_i epsilon_C`.

The source's first-order symmetric component is

`Y_source = (S_x/Delta) g_xy - (S_y/Delta) g_xx - partial_x g_xy`.

This expression is a post-selection comparison target. It must not be used to choose the sparse support or regularization strength.

## 3. Why the enlarged library has this form

For a symmetric response pair `(i,j)` and one external-wavevector index `k`, the lowest derivative-order metric structures linear in the band-velocity sum are spanned by

- `S_k g_ij`,
- `S_i g_jk + S_j g_ik`,

and the one-extra-momentum-derivative metric structures are spanned by

- `partial_k g_ij`,
- `partial_i g_jk + partial_j g_ik`.

For `(i,j,k) = (x,y,x)`, these are spanned component-wise by

- `S_x g_xy`,
- `S_y g_xx`,
- `partial_x g_xy`,
- `partial_y g_xx`.

Thus the four component building blocks below span the natural metric-only first-order rank-three structures for this fixed response component. The fourth block is a symmetry-compatible decoy for the source formula.

Simple Berry-curvature columns are deliberately excluded from the primary library because the target is symmetric under `x <-> y`, whereas Berry curvature is antisymmetric in those indices; the supplied source's first-order symmetric expression contains metric-sector terms only. This is a symmetry filter, not a fitted conclusion.

## 4. Energy-weight library

Fix a non-trainable reference energy `E0 = 1` in the project energy units. Define dimensionless spectral weights

- `w_-1(Delta) = E0 / Delta`,
- `w_0(Delta)  = 1`,
- `w_+1(Delta) = Delta / E0`.

Define four component building blocks

- `M_x = (S_x/E0) g_xy`,
- `M_y = (S_y/E0) g_xx`,
- `D_x = partial_x g_xy`,
- `D_y = partial_y g_xx`.

The 12 candidate columns are the Cartesian product of these four building blocks with the three spectral weights:

| index | name | definition |
|---:|---|---|
| 0 | `Mx_m1` | `(E0/Delta) (S_x/E0) g_xy = (S_x/Delta) g_xy` |
| 1 | `Mx_0`  | `(S_x/E0) g_xy` |
| 2 | `Mx_p1` | `(Delta/E0) (S_x/E0) g_xy` |
| 3 | `My_m1` | `(E0/Delta) (S_y/E0) g_xx = (S_y/Delta) g_xx` |
| 4 | `My_0`  | `(S_y/E0) g_xx` |
| 5 | `My_p1` | `(Delta/E0) (S_y/E0) g_xx` |
| 6 | `Dx_m1` | `(E0/Delta) partial_x g_xy` |
| 7 | `Dx_0`  | `partial_x g_xy` |
| 8 | `Dx_p1` | `(Delta/E0) partial_x g_xy` |
| 9 | `Dy_m1` | `(E0/Delta) partial_y g_xx` |
| 10 | `Dy_0` | `partial_y g_xx` |
| 11 | `Dy_p1` | `(Delta/E0) partial_y g_xx` |

The source expression corresponds, for comparison only after the model is frozen, to support `{Mx_m1, My_m1, Dx_0}` with coefficients `(1, -1, -1)` in original feature units. All other source-library coefficients are zero.

The task is not permitted to use that support or coefficient vector during training/validation selection.

## 5. New deterministic Hamiltonian family

Use a periodic two-band family

`H(k) = d0(k) I + dx(k) sigma_x + dy(k) sigma_y + dz(k) sigma_z`, with

`d0 = a sin(kx) + b sin(ky) + c sin(kx+ky)`,

`dx = s [ tx sin(kx) + u sin(kx+ky) ]`,

`dy = s [ ty sin(ky) + v sin(kx-ky) ]`,

`dz = s [ m + zx cos(kx) + zy cos(ky) + zm cos(kx+ky) ]`.

This family is PROPOSED for the feature-identification experiment; it is not claimed to be the manuscript's numerical model. It remains smooth, periodic, two-band, and nondegenerate for the fixed parameters below.

Analytical safety bounds are

`r_min = s [m - |zx| - |zy| - |zm|] <= |d|`,

`Delta >= 2 r_min`,

`|d0| <= d0_max = |a|+|b|+|c|`,

and if `r_min > d0_max`, then `mu=0` lies globally between the two bands with Fermi-margin at least `r_min-d0_max`.

### Training models

| model | s | tx | ty | u | v | m | zx | zy | zm | a | b | c | gap lower bound | mu-margin lower bound |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| H1 | .85 | .90 | 1.10 | .15 | -.10 | 3.35 | .90 | .75 | .20 | .16 | -.11 | .08 | 2.55 | .925 |
| H2 | 1.10 | 1.15 | .85 | -.18 | .12 | 3.50 | .80 | 1.00 | -.25 | -.12 | .15 | .10 | 3.19 | 1.225 |
| H3 | .95 | .80 | 1.20 | .20 | .18 | 3.80 | 1.00 | .70 | .30 | .10 | .14 | -.09 | 3.42 | 1.38 |
| H4 | 1.20 | 1.05 | .95 | -.12 | -.16 | 3.20 | .75 | .80 | .15 | .14 | .09 | .11 | 3.60 | 1.46 |

### Validation models

| model | s | tx | ty | u | v | m | zx | zy | zm | a | b | c | gap lower bound | mu-margin lower bound |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| H5 | .90 | 1.20 | .90 | .10 | .22 | 3.60 | .95 | .85 | -.20 | .13 | -.16 | .07 | 2.88 | 1.08 |
| H6 | 1.15 | .85 | 1.15 | -.22 | .08 | 3.90 | .70 | 1.05 | .25 | -.15 | .12 | .09 | 4.37 | 1.825 |

### Reserved final-test models — freeze now, DO NOT evaluate in T005

| model | s | tx | ty | u | v | m | zx | zy | zm | a | b | c | gap lower bound | mu-margin lower bound |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| H7 | 1.00 | 1.10 | .80 | .17 | -.20 | 3.45 | .85 | .90 | .18 | .11 | .17 | -.08 | 3.04 | 1.16 |
| H8 | 1.05 | .90 | 1.20 | -.14 | .15 | 3.75 | 1.05 | .75 | -.22 | -.13 | -.10 | .12 | 3.633 | 1.4665 |

The old C0/CX/CY/Tmix/Tani/Tcoupled cases are already exposed and must not be relabeled as fresh train/validation/test evidence for this feature-discovery experiment.

## 6. Learning protocol fixed before local execution

Primary resolution: `N=256` only. Do not repeat lower grids unless a later separately authorized diagnostic requests it.

Rows are momentum points. Split by complete Hamiltonian, never by momentum point:

- training: H1-H4,
- validation: H5-H6,
- final test reserved for a later task: H7-H8.

Use the numerical finite-difference geometric columns only for fitting. Analytical geometry is diagnostic only.

Training-only RMS scaling without centering. No intercept and no sign constraints.

### Baselines

1. Full 12-column OLS.
2. Ridge on the fixed dimensionless penalty path `lambda/lambda_ref in {1e-8,1e-7,...,1e2}`, with the precise objective and lambda_ref recorded. Ridge is secondary context, not the sparse-primary selection rule.

### Sparse path

Use the standardized objective

`(1/(2M)) ||y-X beta||_2^2 + lambda ||beta||_1`.

Set

`lambda_max = max_j |X_j^T y| / M`

on training data only. Evaluate exactly 31 lambdas

`lambda = lambda_max * 10^(-5 r/30), r=0,...,30`,

which spans `[lambda_max, 1e-5 lambda_max]` logarithmically. No adaptive extension of this path is allowed in T005.

For every distinct nonempty LASSO support, refit its coefficients by ordinary least squares on the unpenalized training loss and restore coefficients to the original feature units. Deduplicate identical supports before validation comparison.

### Primary model-selection rule

For each refitted support, compute per-Hamiltonian validation errors

`R_H = ||X_H beta - y_H||_2 / ||y_H||_2`, for H5 and H6.

A support is validation-acceptable iff **both** H5 and H6 have `R_H < 0.01`.

Choose the smallest-cardinality validation-acceptable support. Among supports of equal cardinality, choose the smallest equal-Hamiltonian aggregate

`sqrt((R_H5^2 + R_H6^2)/2)`.

If still tied within `1e-12`, prefer the support first appearing at the larger lambda. Freeze the selected support, original-unit coefficients, scaling, and selection record before any source-support/source-coefficient comparison.

If no support is validation-acceptable, return that negative result. Do not change the library, lambda path, thresholds, or models within T005.

## 7. Numerical/identifiability gates before interpreting selection

For H1-H6:

- observed direct gap must be >= 0.5 and mu=0 must remain in the gap;
- eigensystem/projector/algebraic residuals <= 1e-10;
- numerical metric/derivative columns must be compared with the accepted analytical-geometry diagnostic; report relative L2 plus absolute errors. Proposed task gate: each non-negligible base geometric block `gxx`, `gxy`, `Dx(gxy)`, `Dy(gxx)` has relative L2 error < 0.0075 at N=256, with an absolute criterion when the analytical norm is near zero;
- training feature matrix numerical rank must be 12 after scaling. Report singular values and condition number. If scaled condition number exceeds 1e6, stop for scientific review rather than interpreting a sparse support;
- report column norms and the maximum absolute pairwise correlation after training-only scaling.

The source combination and source support are inspected only after the sparse model is frozen. At that point, also report the independent Kubo-vs-analytical-source residual and the numerical-FD-source residual for H1-H6.

## 8. What a successful T005 would establish

A successful selection would establish that, within this fixed 12-column symmetry-compatible library and these new Hamiltonians, sparse regression can identify a compact first-order expression from independent pointwise Kubo labels.

It would not establish discovery over arbitrary geometric tensors, uniqueness under arbitrary changes of basis, or publication novelty. H7-H8 remain untouched until a later separately authorized test.
