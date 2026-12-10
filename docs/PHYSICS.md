# Physics and learning protocol

## 1. System and Hamiltonian

The implemented experiment is a clean, periodic, two-dimensional, noninteracting
two-band insulator. Use `e = hbar = a_lattice = 1`, `mu = 0`, zero temperature,
and an occupied valence band V with an empty conduction band C. The Brillouin
zone is `[-pi, pi)^2`, with normalized measure `dkx dky/(2 pi)^2`.

The feature-discovery and final-test family is

```text
H(k) = d0(k) I + dx(k) sigma_x + dy(k) sigma_y + dz(k) sigma_z
d0 = a sin(kx) + b sin(ky) + c sin(kx+ky)
dx = s [tx sin(kx) + u sin(kx+ky)]
dy = s [ty sin(ky) + v sin(kx-ky)]
dz = s [m + zx cos(kx) + zy cos(ky) + zm cos(kx+ky)]
epsilon_V = d0 - |d|; epsilon_C = d0 + |d|; Delta = 2 |d|
Si = partial_i epsilon_V + partial_i epsilon_C = 2 partial_i d0
```

Parameters and splits are frozen in `configs/Q1_2B_T005.json` and
`configs/Q1_2B_T006.json`. This chosen numerical family is our experiment's
realization of the manuscript's general two-band setting, not the manuscript's
three-band numerical example. H1-H4 train, H5-H6 select the sparse model,
H7-H8 provide the subsequently evaluated frozen final test.

## 2. Exact Kubo target

The source is Phu Nguyen and Vladyslav Kozii, *Quantum Geometry Description of
Conductivity in an Inhomogenous Electric Field*, user-supplied manuscript.
Its Eqs. (3), (4), and (12) fix the local momentum routing and reduced static
interband paramagnetic response. The source PDF has SHA-256
`a73c7222c0b8c1c33162d97ba730330aefc56e3f1730c34b470434f653831dbb`.

```text
Ji(k) = partial_i H(k); P(k) = |uV(k)><uV(k)|; Q(k) = I-P(k)
Fij(k,q) = <uV(k)|Ji(k+q/2)|uC(k+q)>
           <uC(k+q)|Jj(k+q/2)|uV(k)>
Gij(k,q) = Fij(k,q) / [epsilon_V(k)-epsilon_C(k+q)]^2
Kij(k,q) = -i [Gij(k,q)-Gji(k,-q)]
KS = (Kxy+Kyx)/2; KA = (Kxy-Kyx)/2; q = qx xhat
YK(k) = (1/i) partial_qx KS(k,q)|q=0
KS(k,q) = i qx YK(k) + O(qx^3)
```

The occupied momentum stays at k; only the current is at the midpoint. Changing
the integration variable changes this local pointwise target. The reduced
symmetric conductivity contribution is `sigma_S^red = i qx integral_BZ YK`
in these units, or with the source's common `e^2/hbar` prefactor restored.
The antisymmetric kernel is even in q and has zero first-q coefficient.

The implementation differentiates the matrix formula directly. At q=0,

```text
Qx_eig = (P Jx Q + Q Jx P)/Delta
epsilon_C,x = <uC|Jx|uC>
Fij' = Tr P [ (1/2) Ji,x Q Jj + Ji Qx_eig Jj + (1/2) Ji Q Jj,x ]
Gij' = Fij'/Delta^2 - 2 epsilon_C,x Fij/Delta^3
YK = -(Gxy' + Gyx')
```

This path does not consume metric features. Earlier calibration separately
checked it against finite-q differences of the original ordered amplitudes.
The target is not the complete dc symmetric conductivity: omitted diamagnetic
pieces, intraband contributions, and the full derivative removed before source
Eq. (12) are not silently restored. No q^2 or three-band claim is made here.

## 3. Independent numerical geometry and 12 candidates

Build P from numerical eigenvectors, then use periodic centered projector
differences: `Pi = [P(k+h_i)-P(k-h_i)]/(2h)`, `h=2 pi/256`.
Use `gij = Re Tr(Pi Pj)/2` and centered differences of these numerical metrics.
The analytical `gij = partial_i n . partial_j n / 4`, `n=d/|d|`, is a diagnostic,
not the fitting feature source.

With fixed E0=1, multiply the four blocks
`Mx=(Sx/E0)gxy`, `My=(Sy/E0)gxx`, `Dx=partial_x gxy`, `Dy=partial_y gxx`
by the three weights `E0/Delta`, `1`, `Delta/E0`. The ordering is block-major:

| Block | inverse-gap weight | constant weight | gap weight |
|---|---|---|---|
| Mx | 0: Mx_m1 | 1: Mx_0 | 2: Mx_p1 |
| My | 3: My_m1 | 4: My_0 | 5: My_p1 |
| Dx | 6: Dx_m1 | 7: Dx_0 | 8: Dx_p1 |
| Dy | 9: Dy_m1 | 10: Dy_0 | 11: Dy_p1 |

Symmetry and the candidate library are supplied design choices. The learned
quantities are the retained columns and their coefficients. A coefficient
function is represented within this finite energy basis; no arbitrary function
learner or neural network is trained.

## 4. Regression and freeze protocol

Each of H1-H8 has 65,536 momentum rows at N256. Training uses 262,144 rows,
validation 131,072, and the later final test 131,072. Whole Hamiltonians are
assigned to splits; no momentum point is randomly moved between them.

Training-only RMS scaling uses `Zj=Xj/sj`, without centering or an intercept.
The LASSO objective is `||Z b-y||^2/(2M) + lambda ||b||_1`, with
`lambda_max=max_j |Z_j^T y|/M`. The fixed 31-value path is
`lambda=lambda_max*10^(-5r/30)`, `r=0,...,30`.
The implemented optimizer is cyclic coordinate descent with KKT checks.
Each distinct nonempty support is refitted by unpenalized least squares,
then coefficients are converted back to original units (`beta_j=b_j/s_j`).

A candidate support is acceptable if both H5 and H6 have relative L2 <1%.
Select the smallest cardinality, then the smallest equal-Hamiltonian aggregate error,
then the larger first lambda for ties within 1e-12. One full OLS and 11 Ridge
baselines are reported separately. Seven nonempty support refits were reached.
Source coefficients are inspected only after selection is frozen. T006 reads
the exact original frozen vector, performs no fitting, and exposes H7/H8 once.

## 5. Result and Kubo comparison

The selected indices are [0,3,7] with coefficients
`[1.0006995085712065,-1.000450142878902,-1.0014363221717797]`.
All other candidate coefficients are zero. The manuscript's comparison is

```text
Y_source = (Sx/Delta) gxy - (Sy/Delta) gxx - partial_x gxy.
```

The frozen final-test relative L2 errors are H7=0.0008006531001735377 and
H8=0.0010070181837039632, i.e. 0.0800653% and 0.100702%. The corresponding
analytic-source-versus-direct-Kubo residuals are 7.2511e-16 and 6.4109e-16.
The ML features use finite differences, so their small coefficient and response
discrepancies must not be confused with the analytic comparison's machine-level
agreement. The paper must identify which representation supplies each number.

Because the fit is pointwise, it can identify partial_x gxy. A periodic total
derivative integrates to zero over the Brillouin zone, so its coefficient could
not be determined from integrated conductivity data alone. This is one reason
to keep the local Kubo representation explicit.

Evidence is scoped to the fixed library, selected model family, grids, and
frozen test. It establishes neither a universal symbolic proof nor novelty.
The latest T006 return awaits scientific review despite passing numerical gates.
