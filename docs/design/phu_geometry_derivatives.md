# Design note: high-accuracy derivative geometry (Phase 0)

*Status: proposal, 2026-10-20. Awaiting the user's OK. **Needs the collaborator's review**
(new modules under `src/qgeom/geometry/`, one new optional model capability).
Conventions: [`docs/notes/CONVENTIONS.md`](../notes/CONVENTIONS.md). No library code yet.*

Every number below comes from the exploratory prototype in
[`studies/phu/geometry_derivatives_prototype/`](../../studies/phu/geometry_derivatives_prototype/):
`compare_methods.py` → `compare_methods_results.json` (marked **[CM]**) and
`compare_exact_variants.py` → `compare_exact_variants_results.json` (marked **[CV]**).
"Relative error" is the relative L2 norm over all grid points, ‖x − x_ref‖/‖x_ref‖.

## 1. Goal

Pointwise, at any momentum k, to near machine precision (target ≤ 1e−10 relative):

- **Projector derivatives** ∂^I P for every multi-index I up to order 3 (order 4 later),
  where P = P_n = |n⟩⟨n| is the projector of an isolated band n (for two bands, n = V).
- **Table I objects** from them: Q2, g, Ω (order 1); Q3, Γ, Im Q3, T, Γ̃ (order 2);
  Q4, Λ, Λ̃ (order 3). Normal-bundle objects (N, K, Ω̃, g̃) are out of scope.
- **Momentum derivatives of these objects** as library entries need them, e.g.
  ∂_x g_xy, ∂_y g_xx, ∂_i Ω_aj. A k-th derivative of an object built from ∂^p P needs
  projector derivatives up to order p + k.
- **Energy coordinates** with explicit band index: ε^n, ∂_i ε^n, ∂_i∂_j ε^n, …, and gaps
  Δ = ε^C − ε^V with their derivatives.

## 2. What exists today

- Exact **first** derivatives: `spectral_projector_derivative`
  ([projectors.py:42](../../src/qgeom/geometry/projectors.py)), any band count, from the
  eigensystem and an analytic ∂H. g and Ω from them: `quantum_metric_from_projector_derivatives`,
  `berry_curvature_from_projector_derivatives` (same conventions as the sheet).
- Exact velocities and **energy Hessians**: `band_jet_geometry`
  ([band_jets.py:7](../../src/qgeom/geometry/band_jets.py)), from an analytic ∂²H.
- Q1 uses **centered finite differences** for P and again for g
  ([q1_geometry.py:9](../../src/qgeom/benchmarks/q1_two_band/q1_geometry.py)), h = 2π/256.
- Model capability: `hamiltonian`, `derivative` (∂H); optionally `second_derivative`.
  The Q1 model supplies only H_xx and H_xy, with signature `second_derivative(k, axes, params)`,
  while `core/second_derivatives.py` declares `second_derivative(k, axis_b, axis_c, params)`.
  No model supplies third derivatives.

## 3. The three candidate methods

### (i) Exact derivatives from analytic Hamiltonian jets

Needs the **Hamiltonian jet**: the mixed derivatives H_A = ∂^A H for every multi-index A up
to the target order. For lattice models these are exact (a hopping e^{iν·k} differentiates
to (iν_i) e^{iν·k}). Three equivalent formulations were prototyped:

**(i-a) Recursive sum-over-states (recommended implementation).** Differentiate the two
defining identities P² = P and [H, P] = 0 with the Leibniz rule. Writing X_I = ∂^I P and
summing over splittings of the index positions I = A ⊔ B,

```text
S_I = Σ_{A,B ≠ ∅} X_A X_B          R_I = Σ_{A ≠ ∅} [H_A, X_B]
P X_I P = −P S_I P,    Q X_I Q = Q S_I Q,    (X_I)_ab = −(R_I)_ab / (E_a − E_b)   (a∈P, b∈Q or a∈Q, b∈P)
```

All in the eigenbasis of H at the same k. Each order uses only lower orders and matrix
products, so the cost per k-point is a handful of n_b × n_b products per multi-index.
At first order it reduces exactly to the existing `spectral_projector_derivative`.
Energy jets follow from ε^n = Tr[H P_n]: ∂^I ε^n = Σ_{A ⊆ I} Tr[H_A X_{I∖A}].

**(i-b) Contour integral / divided differences.** P = (1/2πi)∮(z − H)⁻¹dz around E_n, and
∂ of the resolvent R gives R H_A R, so ∂^I P is a sum over ordered set partitions of I of
contour integrals of R H_{B1} R H_{B2} … R. In the eigenbasis each contour integral is an
exact residue (a divided difference of 1/(z − E_m)). Same result, more bookkeeping.

**(i-c) Contour integral with the trapezoid rule.** The same contour evaluated numerically
(48 nodes on a circle of radius half the nearest gap), with matrix inverses instead of an
eigenbasis. Generic, but slower and less accurate here.

Measured agreement up to **4th order** on N = 64 grids, 2-band (H1 and a Chern variant) and
random 3- and 4-band models **[CV]**:

| | (i-a) vs (i-b) | (i-c) vs (i-b) | time (i-a) | time (i-b) | time (i-c) |
|---|---|---|---|---|---|
| H1, 2 bands | 7.1e−16 | 3.5e−11 | 0.09 s | 0.27 s | 19.8 s |
| random, 4 bands | 5.7e−16 | 1.7e−10 | 0.21 s | 2.3 s | 43.5 s |

### (ii) High-order local stencils with Richardson extrapolation

Diagonalize at shifted points k ± m h, form P (gauge invariant), and combine with central
finite-difference weights (4th or 8th order), optionally Richardson-extrapolated.
Needs only H(k). Best results at 64 random k-points against (i), choosing the best h
afterwards (which a real run cannot do) **[CM]**:

| | ∂_x P | ∂_x∂_y P | ∂_x²∂_y P |
|---|---|---|---|
| H1, best 8th-order stencil | 2.7e−13 | 4.4e−11 | 1.1e−9 |
| Chern variant (m = 1.0), best 8th-order | 2.7e−13 | 1.4e−11 | 1.7e−9 |
| 8th order, h = 1e−3 (too small: roundoff) | 1.9e−12 | 1.2e−8 | 3.3e−5 |

Third derivatives stall near 1e−9 because roundoff grows like ε_mach/h³. A mixed third
derivative also needs 81 diagonalizations per point (a 9 × 9 stencil) instead of one.

### (iii) Periodic FFT derivatives on the full grid

Compute P on the whole N × N periodic grid, Fourier-transform, multiply by (i k)^p, and
transform back. P is smooth and periodic (it is gauge invariant, so this also holds in a
Chern phase), so the error falls exponentially with N. Then g = ½Tr[∂P∂P], etc.

Accuracy of the Q1 features against the analytic n-vector formulas on N = 256, compared with
(i) and with the existing finite differences (FD) **[CM]**:

| Model (min gap, Chern number) | Method | g_xx | g_xy | ∂_x g_xy | ∂_y g_xx |
|---|---|---|---|---|---|
| H1 (3.23, 0) | (i) exact | 8.6e−16 | 9.5e−16 | 1.1e−15 | 1.2e−15 |
| | (iii) FFT | 4.4e−14 | 1.6e−13 | 1.1e−11 | 1.1e−11 |
| | FD (as in Q1) | 3.8e−4 | 2.7e−4 | 1.0e−3 | 8.7e−4 |
| H1 with m = 1.0 (0.765, −1) | (i) exact | 9.0e−16 | 9.7e−16 | 1.2e−15 | 1.2e−15 |
| | (iii) FFT | 3.9e−14 | 7.8e−14 | 3.7e−12 | 2.3e−12 |
| | FD | 9.8e−4 | 8.1e−4 | 4.4e−3 | 2.8e−3 |
| H1 with m = 1.95 (0.85, 0) | (i) exact | 9.5e−16 | 1.1e−15 | 1.3e−15 | 1.4e−15 |
| | (iii) FFT | 3.8e−14 | 7.3e−14 | 2.5e−12 | 1.7e−12 |
| | FD | 1.3e−3 | 6.8e−4 | 4.0e−3 | 4.5e−3 |

FFT third derivatives ∂³P against (i), as the grid grows **[CM]**:

| N | 32 | 64 | 128 | 256 |
|---|---|---|---|---|
| H1 | 4.9e−6 | **5.9e−11** | 4.7e−10 | 3.8e−9 |
| H1 with m = 1.0 (Chern) | 4.3e−2 | 9.8e−5 | **1.1e−10** | 2.5e−10 |

Two limits show up. First, once the series has converged, roundoff is amplified like
(N/2)^p for a p-th derivative, so the error **grows** with N; for third derivatives on
N = 256 it sits at about 1e−9. Second, smaller gaps or longer-range hoppings need larger N:
a random 4-band model with min gap 0.58 reaches only 1.5e−6 at N = 128 **[CM]**.

### Identities checked with the exact method (preview of Task 4 tests)

On random 2-, 3- and 4-band models, N = 128 **[CM]**:
- [H] Eq. (37), Im Q_{a,ij} − T_aij = −⅙(∂_iΩ_aj + ∂_jΩ_ai), with ∂Ω from exact ∂²P:
  max relative violation 6.1e−16, 5.5e−16, 4.8e−16.
- Γ from ½Tr[∂_aP ∂_i∂_jP] vs the Christoffel combination of FFT derivatives of g:
  5.1e−14, 4.4e−13, 6.4e−7 (the last is limited by FFT on the small-gap 4-band model, not by (i)).
- The prototype's Fourier form of the Q1 model reproduces the collaborator's H, J_x, J_y,
  H_xx, H_xy for H1 to ≤ 1.3e−16 **[CM]** (`model_check`).

## 4. Comparison

| | (i) exact jets | (ii) stencils + Richardson | (iii) periodic FFT |
|---|---|---|---|
| Accuracy (measured) | ~1e−15 at every order tested (up to 4) | ∂P 1e−13, ∂²P 1e−11, ∂³P ~1e−9, only with a tuned h | ∂P, ∂²P ≤ 1e−11 on N = 256; ∂³P 1e−10 to 4e−9, depends on N and gap |
| Cost | one eigh + a few small products per point and multi-index (N = 256: ~1 s to order 3 with (i-b); (i-a) is 3–10× faster) | 9 to 81 eigh per point per derivative | one eigh per point + FFTs (N = 256: 0.09 s) |
| Any number of bands | yes (isolated band) | yes | yes |
| Arbitrary k / non-periodic grids | yes, fully pointwise | yes | **no**: needs the full uniform periodic grid |
| Small gaps | conditioning ~ (bandwidth/gap)^order, no N dependence | worse (h must resolve the gap) | needs larger N |
| Needs from the model | ∂^A H up to the target order (new **jet** capability) | H only | H only |
| Main risk | wrong analytic jets in a model (testable) | silent h-dependent error | spectral leakage with small gaps; roundoff growth at high order |

## 5. Recommendation

**Use (i), implemented as the recursion (i-a).** Use (iii) FFT as an independent check on
periodic grids and (i-b) as a second, independent exact formulation in the tests.
Stencils (ii) are not used.

In plain terms: the Hamiltonian is a known formula, so all of its momentum derivatives are
known exactly. The eigenvector's derivatives then follow from two exact facts, P² = P and
"P commutes with H". Differentiating those facts again and again gives every higher
derivative of P from lower ones, with no step size and no grid. That is why the error stays
at roundoff (~1e−15) at every order. The FFT method instead reads derivatives off the
Fourier content of P sampled on the grid. It is excellent for second derivatives, but at
third order its own roundoff and the finite grid limit it to about 1e−9 to 1e−10.
Finite differences are a further 6–7 digits worse.

### What it needs from the model protocol (no change to existing files)

- A new **optional** capability, declared in the new module and not added to
  `core.model` yet:
  `hamiltonian_jet(k, axes, params) -> ∂^{axes} H` (axes a tuple of ints, order-independent;
  `()` gives H).
- An adapter that builds this from the existing protocol (`hamiltonian`, `derivative`,
  `second_derivative` in either signature) up to order 2, and raises a clear error above
  the available order. The Q1 model's H_xx and H_xy are enough for Task 5:
  ∂_x g_xy = ½Tr[∂_x²P ∂_yP + ∂_xP ∂_x∂_yP] and ∂_y g_xx = Tr[∂_xP ∂_x∂_yP] need only
  ∂_x², ∂_x∂_y of P.
- For third-order objects and fresh Hamiltonians, a generic Fourier-series model
  H(k) = Σ_ν M_ν e^{iν·k} with exact jets of any order. It lives in `studies/phu/` for now.
  Moving it to `core/` would need the collaborator's agreement.

### Proposed modules (new files only)

- `src/qgeom/geometry/projector_jets.py`: `projector_jets(energies, vectors, jet, band, max_order)`
  → {multi-index: ∂^I P}; `energy_jets(...)`; the jet adapter. Same input checks as
  `spectral_projector_derivative` (finite, Hermitian, isolated band via `gap_tol`).
- `src/qgeom/geometry/periodic_fft.py`: the FFT derivative, for cross-checks and the
  quick route.
- `src/qgeom/geometry/hermitian_forms.py`: Table I objects with the sheet's code names
  (`Q2, g, Omega, Q3, Gamma, ImQ3, T, Gamma_tilde, Q4, Lambda, Lambda_tilde`), their
  momentum derivatives via the Leibniz rule on traces, and `StructuralChannel` builders.
  Names and signatures follow the Q1 adapter's style: a derivative index comes first, so
  `dx_gxy` has signature `('x','x','y')`. `derivative_order` counts momentum derivatives
  acting on P: 2 for g, 3 for Q3 and ∂g, 4 for Q4.
- Imports only `numpy`, `qgeom.core`, `qgeom.geometry`, so the `validation.audits` import
  boundaries are unaffected.

### Definitions used (from the sheet, no changes)

- T_aij = ⅓(Im Q_{a,ij} + Im Q_{i,ja} + Im Q_{j,ai}), [H] Eq. (35).
- Γ̃_{a,ij} computed two ways and tested equal: 2(Im Q_{a,ij} − T_aij) and
  −⅓(∂_iΩ_aj + ∂_jΩ_ai), [H] Eqs. (37)–(38).
- Λ = ½Tr[∂_aP ∂_i∂_j∂_kP] = Re Q4 and Λ̃ = i Tr[P[∂_aP, ∂_i∂_j∂_kP]] = −2 Im Q4. The two
  projector forms agree identically for Hermitian P and ∂P, consistent with the sheet.
  The geometric forms [M] Eqs. (10)–(11) involve normal-bundle terms or are not copied
  into the sheet, so they are not tested in Phase 0.

## 6. Deadline route for the midway report (Fri 23 Oct, noon)

The brief suggests a quick route: implement FFT first, run Task 5 with it, then repeat with
the general method. The prototype changes the trade-off. The recursion (i-a) is about as
short to write as the FFT path, and the Q1 model's existing jets already cover the Task 5
features. Two options:

- **A (brief's quick route):** FFT module → Task 5 with FFT features (expected ~1e−11 feature
  error, from the table above) → exact module → repeat Task 5 as a cross-check.
- **B (recommended):** implement the exact module and the FFT check together in Task 4,
  run Task 5 once with exact features, and report the FFT run beside it as the independent
  cross-check. The midway report gets both numbers, and Λ, Λ̃ are ready for Phase 1–2.

Either way, Task 5 can run within minutes once Task 4's tests pass.

## 7. Tests planned for Task 4 (new file `tests/test_phu_hermitian_forms.py`)

(i) Q2 = g − (i/2)Ω, Re Q3 = Γ, Q4 = Λ − (i/2)Λ̃; (ii) Γ from ½Tr[∂_aP ∂_i∂_jP] = Γ from ∂g;
(iii) [H] Eq. (37); (iv) gauge invariance (random eigenvector phases) and basis invariance
(k-independent unitary rotation of H); (v) agreement with `quantum_metric_from_projector_derivatives`
and `berry_curvature_from_projector_derivatives`, and with `band_jet_geometry` Hessians;
(vi) convergence: FFT → exact as N grows, and contour (i-c) → exact as nodes grow;
(vii) 2-, 3-, 4-band models; plus (i-a) = (i-b), and first order = `spectral_projector_derivative`.

## 8. Open points for review

- **Collaborator:** the optional `hamiltonian_jet` capability (later perhaps in `core.model`),
  the three new geometry files, and whether the Fourier-series model belongs in `core/`.
- **Collaborator:** whether `studies/phu/` work is registered as tickets (default: no,
  separate exploratory studies).
- **User:** whether to add a check of the geometric form [M] Eq. (11) for Λ̃ in a later
  phase. That would need the formula transcribed into the sheet.
- Multiband with several occupied bands (Phase 3) will need the subspace projector (sum of
  residues over a band group, degeneracies allowed inside the group). The recursion extends
  to this directly; it is not in Phase 0.
