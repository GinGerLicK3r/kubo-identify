# IMPLEMENTATION_GUIDE

## Existing code to reuse

Inspect the current repository before editing.

The current Mitscherling branch already has:

- raw Kubo matrix-resolvent labels;
- `DCSymmetricConductivity`;
- energy quadrature;
- two-band model definitions;
- spectral-projector geometry;
- cached `N=64` datasets;
- task/budget runners;
- train/validation/final gating patterns.

Do not reimplement these.

Search the repository for the earlier smooth-spline/Q1 function-learning branch. If a generic spline learner already exists, refactor it into the public module requested by T003 instead of creating a duplicate.

## Suggested generic data interface

A lightweight immutable training container is enough:

```python
@dataclass
class FunctionalDataset:
    spectral: dict[str, np.ndarray]      # same flattened sample length
    structures: dict[str, np.ndarray]
    target: np.ndarray
    group_id: np.ndarray                 # Hamiltonian/condition group labels
```

The model should not know anything about `M1`, Mitscherling, Kubo, or quantum geometry.

## Suggested fitted object

```python
@dataclass
class SmoothCoefficientResult:
    spectral_names: tuple[str, ...]
    structure_names: tuple[str, ...]
    knots: ...
    degree: ...
    coefficients: dict[str, np.ndarray]
    active_channels: tuple[str, ...]
    structure_scales: dict[str, float]
    target_scale: float
    lambda_s: float
    lambda_g: float
    diagnostics: dict
```

Methods:

```python
predict(spectral, structures)
coefficient(channel, **spectral_coordinates)
sample_surfaces(grid)
save(path)
load(path)
```

## Sparse design

Do not materialize a dense `(samples x all_spline_parameters)` array if avoidable.

For cubic splines, each one-dimensional row has at most four nonzero basis functions. A two-dimensional tensor-product row has at most sixteen. Use `scipy.sparse` where practical.

For each structural channel `a`:

```python
Z_a = diag(G_a_scaled) @ B_tensor
```

and horizontally concatenate sparse blocks.

## Smoothness operator

If the coefficient matrix has shape `(K_xi, K_gap)`, define second-difference matrices:

```text
D_xi  shape (K_xi-2, K_xi)
D_gap shape (K_gap-2, K_gap)
```

The quadratic roughness matrix is equivalent to

\[
R_a =
(D_\xi^TD_\xi)\otimes I
+
I\otimes(D_\Delta^TD_\Delta)
\]

up to vectorization convention.

Unit-test the vectorization convention on a small known matrix.

## Proximal solver

The differentiable part is

\[
f(\theta)=
\frac{\|y-Z\theta\|^2}{2M}
+\frac{\lambda_s}{2}\theta^TR\theta.
\]

Gradient:

\[
\nabla f=
\frac{Z^T(Z\theta-y)}{M}
+\lambda_sR\theta.
\]

Group proximal operator for group `a`:

\[
\mathrm{prox}_{t\lambda_gw_a}(u_a)
=
\max\left(1-\frac{t\lambda_gw_a}{\|u_a\|_2},0\right)u_a.
\]

A deterministic FISTA implementation with backtracking is sufficient.

Record:

- objective;
- gradient/proximal residual;
- iterations;
- active groups;
- KKT residual.

Warm starts along descending `lambda_g` are allowed.

## Post-group refit

For every distinct support:

- remove inactive channel blocks;
- refit with fixed selected `lambda_s`;
- set `lambda_g=0`;
- solve the smooth quadratic problem to high tolerance;
- evaluate validation errors.

The frozen published coefficient surfaces are the post-group-refit surfaces, not the shrunken group-lasso surfaces.

## Physical-unit restoration

If

```text
y_scaled = y / s_y
G_a_scaled = G_a / s_a
```

and the spline solver finds `C_a_scaled`, then

\[
C_a^{\rm physical}
=
\frac{s_y}{s_a}C_a^{\rm scaled}.
\]

Unit-test this relation.

## Spectral coordinates

At each point:

```python
xi_bar = 0.5 * (E_plus + E_minus) - mu
gap = E_plus - E_minus
```

Use only these raw numbers.

Do not include current spectral primitives such as `Ipp`, `Ipm`.

## Benchmark extraction

A new benchmark-specific helper may construct:

```python
spectral = {
    "xi_bar": xi_bar.ravel(),
    "gap": gap.ravel(),
}
structures = {
    "vpx2": vpx2.ravel(),
    "vmx2": vmx2.ravel(),
    "gxx": gxx.ravel(),
    "gyy": gyy.ravel(),
    "gxy": gxy.ravel(),
}
target = raw_kubo_label.ravel()
```

Then pass those arrays to the generic learner.

## No source-answer hooks

Do not add functions named after expected weights, gap powers, or known constants. The benchmark code should remain unable to express the source answer except through the generic learned spline surfaces.
