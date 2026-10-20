# Xiang paper source audit and information boundary

## Primary paper

L. Xiang, B. Wang, Y. Wei, Z. Qiao, and J. Wang, "Linear displacement current solely driven by the quantum metric," *Phys. Rev. B* **109**, 115121 (2024), DOI `10.1103/PhysRevB.109.115121`.

Verified arXiv manuscript v3 (Feb. 7, 2024):
- https://arxiv.org/html/2307.07145
- https://arxiv.org/pdf/2307.07145

## Allowed microscopic source

The paper's **Eq. (5)** is a quantum Liouville equation for the band-basis density matrix driven by a homogeneous electric field. It contains covariant derivatives and interband connection commutators. At linear order, **Eq. (6)** supplies the first-order band-density-matrix harmonics with denominators of the form

\[
\omega_1-(E_m-E_n)+i\eta,
\]

and the numerator `i δ_mn ∂_α f_m + (f_n-f_m) r^α_mn`, for field harmonics \(\omega_1=\pm\omega\). The paper's **Eq. (7)** contracts the density matrix with the bare current vertex to produce the current. Its interband relation is

\[
v_{nm}^\beta=i(E_n-E_m)r_{nm}^\beta
\]

under \(\hbar=e=1\). Reconstruct interband dipoles from `J` and band gaps, **not** from the metric.

This is a density-matrix *linear response* starting point, not necessarily a separately coded Matsubara Kubo current-current correlator. Call it `liouville_linear_response` or `density_matrix_linear_response` in provenance.

## Restricted physical sector for first task

- two noncrossing 2x2 Bloch bands in 2D, both periodic controls and local current jets;
- `e=hbar=k_B=a=1`;
- `q=(0,0)`, drive `E_alpha(t)=E0 cos(omega t)` with `omega>0`;
- `mu=0` in a **global insulating gap**, `T=0` filled lower / empty upper;
- finite-frequency interband part, `omega <= 0.60 * global minimum gap` on periodic models;
- primary off-resonant limit `eta=0` after verifying nonzero denominators; positive-regulator consistency on exposed controls;
- diagonal occupation-gradient/Drude source vanishes in the filled-band regime, but do not silently remove it from the general source equation in documentation;
- select the sine quadrature of **total interband linear current** from raw Eq. (5)–(7), not the full complex conductivity and not arbitrary time-dependent polarization pieces.

## Target definition and phase convention

Define the complex harmonic amplitude by

\[
\frac{j_\beta(t)}{E_0}=\operatorname{Re}[\chi_{\beta\alpha}(\omega)e^{-i\omega t}]
=A_{\beta\alpha}(\omega)\cos\omega t+B_{\beta\alpha}(\omega)\sin\omega t.
\]

Thus `A=Re(chi)` and `B=Im(chi)`. Define pointwise real targets:

\[
Y_{xx}(\mathbf k,\omega)=B_{xx}(\mathbf k,\omega)/\omega,
\quad
Y_{Sxy}(\mathbf k,\omega)=\frac{B_{xy}+B_{yx}}{2\omega}.
\]

Keep the cosine component and antisymmetric part as diagnostics, not features in these symmetric sine targets. Verify convention by reconstructing `j(t)` at four or more phases from both harmonics.

The paper writes the external field using both `±omega` harmonics; Eq. (6) includes an `i eta` regulator. Fix the time/Fourier convention in a manifest *before* any numerical answer comparison. Do not flip signs or factors of 2 later to match a paper equation.

## Sealed source answer

Do **not** use the geometric-reorganized Eqs. (8)–(13), Appendix A, or the Dirac-model final integrals/Eqs. (15)–(22) for constructing labels, features, the jet bank, regularizers or acceptance thresholds.

Those equations may be compared with the frozen coefficient tables **later by the online reviewer**, not within T001.

## Physics diagnostics that do not leak the final formula

- Hermiticity, gap, occupation, and direct raw Liouville response algebra.
- `chi(-omega) ≈ conj(chi(omega))` in the source's conventions at `eta=0`.
- Liouville-superoperator solve versus independently coded band-harmonic Eq. (6) sum.
- Phase/gauge invariance.
- Harmonic time reconstruction.
- Spectral-projector metric evaluated independently of the label.
- Finite-frequency regulator sensitivity.

This benchmark is not a claim about metallic Drude response, electromagnetic vacuum displacement, finite-q Hall response, or all interacting optical conductivity.
