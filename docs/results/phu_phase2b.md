# Phase 2b results: intraband correlator and conductivity in general index form

## Conventions v14 note (2026-11-05)

In this file Λ_{a,ijk} (comma; code `Lambda`) means Re[Q_{a,ijk}] and Λ̃_{a,ijk} (code `Lambda_tilde`) means −2Im[Q_{a,ijk}]. Both names are retired in v14. The translation is Re[Q_{a,ijk}] = Λ_aijk + ¾(∂_(i ∂_j g_k)a − ∂_a ∂_(i g_jk)) and −2Im[Q_{a,ijk}] = −2(2∂_(a T_ijk) − ∂_a T_ijk + ¼∂_(i ∂_j Ω_k)a − 3g_(ij Ω_k)a), where Λ_aijk = Re[Q_(a,ijk)] is the kurtosis tensor (no comma).

C1–C3 and the conductivity through the order-q² term contain no rank-4 form and are unchanged. The restated C4 is in the migration report (M6): the coefficients of Δ(v^V_i ∂_h∂_k∂_l g_mj + (i ↔ j)) and Δ(v^V_i ∂_h∂_k∂_j g_lm + (i ↔ j)) become −1/384 and +1/256 once Λ_{k,lmj} is written with Λ_klmj; this is a rewriting of the same function. The relation counts by old columns stand as counts of the v13 column list.

Every number in this file is unchanged (`docs/results/phu_conventions_v14_migration.md`). The text below is left as written.

*Branch `feature/phu-phase2b`, 2026-10-22. Exploratory work in the user's lane, not a ticket.
macOS 15.2 (arm64), Python 3.12.7, NumPy 2.5.4, sympy 1.14.0. Code written with Claude Code (Opus 5.5)
under the user's direction; disclose as AI-tool use per the course rules. Notation follows
`docs/notes/CONVENTIONS.md` v3 and Appendix N of the Phase 2b specification.*

**Blind rule.** The user's hand expansion, Kozii et al., PRL 126, 156602 (2021), Supplemental Material
Section I.C, and manuscript Eqs. (13), (15), (18) were not looked at, reconstructed or used. Comparisons
happen in the Project chat.

**What is new relative to Phase 2.**
- The fits use projectors with generic shape tensor K^{a′}_ij and mixed Berry curvature Ω̃_{aa′}
  (one band V in CP^{n−1}, n = 3, 4, in 2D and 3D). No two-band relation was used anywhere before
  Section 2.
- Every component is fitted at once, so the results are index expressions with free i, j and dummy
  indices summed against q^h q^k ….
- Phase 2's results are superseded. Section 2 shows that they follow from the general result.

**Sources.** Scripts are in `studies/phu/intraband_index/`; each number names script → output file.

## 1. General result

**Model class.** H[k] = ε^C[k] 𝕀 − Δ[k] P[k]: exactly two band energies, ε^V (the occupied band V,
P = |V⟩⟨V|) and ε^C = ε^V + Δ, the latter (n − 1)-fold degenerate. P, ε^V and Δ > 0 are independent.
v^V_i = ∂_iε^V and v^C_i = v^V_i + ∂_iΔ.

**Centred correlator.** F^{VV}_ij[c − q/2, q] = Tr[P[c − q/2] ∂_iH[c] P[c + q/2] ∂_jH[c]]
= v^V_i v^V_j + C1_{ij,h}q^h + C2_{ij,hk}q^hq^k + C3_{ij,hkl}q^hq^kq^l + C4_{ij,hklm}q^hq^kq^lq^m + … .
C1, C3 are imaginary and antisymmetric in ij; C2, C4 are real and symmetric (verified, Section 4.1).

### 1.1 The conductivity, from the order-1/q term to the order-q² term

With the identified C1, C2, C3 (Section 1.2) inserted into the expansion of the Background (Section 3 of
the specification), and v_m ≡ v^V_m:

σ^{intra}_ij[q] = (1/S) Σ_{occupied momenta} (−i) { q^h∂_h ( ( v^V_i v^V_j
  + (i/2) Δ (v^V_i Ω_kj − v^V_j Ω_ki) q^k
  + ( (1/4) Δ² Ω_ki Ω_lj − (1/4) Δ (v^V_i ∂_k g_lj + v^V_j ∂_k g_li) + (1/8) Δ (v^V_i ∂_j g_kl + v^V_j ∂_i g_kl)
      − (1/4) (∂_iΔ v^V_j + ∂_jΔ v^V_i) g_kl − v^V_i v^V_j g_kl ) q^kq^l
  + i ( (1/8) Δ² (Ω_ki ∂_l g_mj − Ω_kj ∂_l g_mi) − (1/16) Δ² (Ω_ki ∂_j g_lm − Ω_kj ∂_i g_lm)
      − (1/8) Δ (∂_iΔ Ω_kj − ∂_jΔ Ω_ki) g_lm − (3/8) Δ (v^V_i Ω_kj − v^V_j Ω_ki) g_lm
      + (1/96) Δ (v^V_i ∂_k∂_l Ω_mj − v^V_j ∂_k∂_l Ω_mi) + (1/16) Δ (v^V_i ∂_k T_lmj − v^V_j ∂_k T_lmi)
      − (1/48) Δ (v^V_i ∂_j T_klm − v^V_j ∂_i T_klm) − (1/8) (∂_iΔ v^V_j − ∂_jΔ v^V_i) T_klm ) q^kq^lq^m
  ) / (v^V_n q^n)²
  − q^r q^s q^t ∂_r∂_s v^V_t ( v^V_i v^V_j + (i/2) Δ (v^V_i Ω_kj − v^V_j Ω_ki) q^k ) / (12 (v^V_n q^n)³) )
  + (1/24) q^h q^r q^s ∂_h∂_r∂_s ( ( v^V_i v^V_j + (i/2) Δ (v^V_i Ω_kj − v^V_j Ω_ki) q^k ) / (v^V_n q^n)² ) } + O(q³).

How to read it:
- **Indices.** The sum runs over the occupied Bloch momenta, and every function is evaluated there.
  The letters h, k, l, m, n, r, s, t are dummy indices only.
- **Orders.** Every term is homogeneous in q. The order-1/q term comes from v^V_i v^V_j under q^h∂_h, and
  the order-q⁰ term from C1. The order-q¹ term comes from C2 and from the two v^V_i v^V_j corrections. The
  order-q² term comes from C3 and from the two C1 corrections. The fourth-order coefficient C4 does not
  enter at this order (Background, Section 3). Terms beyond the order-q² term are dropped; the expression
  is not claimed there.
- **Reality.** Odd orders of the centred correlator carry an explicit i. So the order-q⁰ and order-q²
  terms are real, and the order-1/q and order-q¹ terms are imaginary.
- **Singularities.** The factors 1/(v^V_n q^n) are regularized by the retarded +i0 (Background). This phase
  is pointwise: the expression is checked at points with |v^V_n q̂^n| ≥ 5% of its median.
- **Check.** It matches the exact Kubo integrand pointwise at every order (Section 4.4): relative L² error
  ≤ 8.5e−12 on 18 development models, and ≤ 4.9e−12 on the six fresh held-out models.

### 1.2 C1–C4 in index form

Dummy indices are contracted with q's (`fit.py` → `results/fit_C<n>.json`; rendered by `formulas.py` →
`results/formulas.md`). Every coefficient is the fraction shown, to ≤ 9.2e−15.

C1_{ij,h}q^h = (i/2) Δ (v^V_i Ω_hj − v^V_j Ω_hi) q^h

C2_{ij,hk}q^hq^k = ( (1/4) Δ² Ω_hi Ω_kj − (1/4) Δ (v^V_i ∂_h g_kj + v^V_j ∂_h g_ki) + (1/8) Δ (v^V_i ∂_j g_hk + v^V_j ∂_i g_hk)
 − (1/4) (∂_iΔ v^V_j + ∂_jΔ v^V_i) g_hk − v^V_i v^V_j g_hk ) q^hq^k

C3_{ij,hkl}q^hq^kq^l = i ( (1/8) Δ² (Ω_hi ∂_k g_lj − Ω_hj ∂_k g_li) − (1/16) Δ² (Ω_hi ∂_j g_kl − Ω_hj ∂_i g_kl)
 − (1/8) Δ (∂_iΔ Ω_hj − ∂_jΔ Ω_hi) g_kl − (3/8) Δ (v^V_i Ω_hj − v^V_j Ω_hi) g_kl
 + (1/96) Δ (v^V_i ∂_h∂_k Ω_lj − v^V_j ∂_h∂_k Ω_li) + (1/16) Δ (v^V_i ∂_h T_klj − v^V_j ∂_h T_kli)
 − (1/48) Δ (v^V_i ∂_j T_hkl − v^V_j ∂_i T_hkl) − (1/8) (∂_iΔ v^V_j − ∂_jΔ v^V_i) T_hkl ) q^hq^kq^l

C4_{ij,hklm}q^hq^kq^lq^m = ( − (1/8) Δ² Ω_hi Ω_kj g_lm + (1/192) Δ² (Ω_hi ∂_k∂_l Ω_mj + Ω_hj ∂_k∂_l Ω_mi)
 + (1/32) Δ² (Ω_hi ∂_k T_lmj + Ω_hj ∂_k T_lmi) − (1/96) Δ² (Ω_hi ∂_j T_klm + Ω_hj ∂_i T_klm)
 + (1/16) Δ² ∂_h g_ki ∂_l g_mj − (1/32) Δ² (∂_h g_ki ∂_j g_lm + ∂_h g_kj ∂_i g_lm) + (1/64) Δ² ∂_i g_hk ∂_j g_lm
 + (1/16) Δ (∂_iΔ Ω_hj + ∂_jΔ Ω_hi) T_klm + (1/16) Δ (∂_iΔ g_hk ∂_l g_mj + ∂_jΔ g_hk ∂_l g_mi)
 − (1/32) Δ (∂_iΔ g_hk ∂_j g_lm + ∂_jΔ g_hk ∂_i g_lm)
 − (1/96) Δ (v^V_i ∂_h Λ_{k,lmj} + v^V_j ∂_h Λ_{k,lmi}) + (1/384) Δ (v^V_i ∂_j Λ_{h,klm} + v^V_j ∂_i Λ_{h,klm})
 + (1/16) Δ (v^V_i Ω_hj + v^V_j Ω_hi) T_klm + (1/8) Δ (v^V_i g_hk ∂_l g_mj + v^V_j g_hk ∂_l g_mi)
 − (1/16) Δ (v^V_i g_hk ∂_j g_lm + v^V_j g_hk ∂_i g_lm) − (1/16) Δ (v^V_i g_hj + v^V_j g_hi) ∂_k g_lm
 − (1/192) Δ (v^V_i ∂_h∂_k∂_l g_mj + v^V_j ∂_h∂_k∂_l g_mi) + (5/768) Δ (v^V_i ∂_h∂_k∂_j g_lm + v^V_j ∂_h∂_k∂_i g_lm)
 + (1/16) ∂_iΔ ∂_jΔ g_hk g_lm − (7/192) (∂_iΔ v^V_j + ∂_jΔ v^V_i) Λ_{h,klm}
 + (1/128) (∂_iΔ v^V_j + ∂_jΔ v^V_i) ∂_h∂_k g_lm − (1/12) v^V_i v^V_j Λ_{h,klm} ) q^hq^kq^lq^m

Term counts as fitted (one column = a pattern with its i↔j partner): C1 1, C2 5, C3 8, C4 22.

**Form of these expressions.** They are unique modulo the identities the library basis used, and those
identities hold for every n:
- the Bianchi identity ∂_hΩ_ij + ∂_iΩ_jh + ∂_jΩ_hi = 0;
- the Λ̃ identity in terms of T, ∂∂Ω and gΩ;
- the Λ antisymmetry relation;
- the rank-5 relations: every Re[Q_{a,bcde}] column that occurs equals ∂Λ and ∂³g terms, and Im[Q_{a,bcde}]
  pairs are related (Section 4.2).

So, for example, Λ_{h,klm} in C4 could be traded for Λ_{k,hlm} plus ∂∂g terms. Λ̃ and Re[Q], Im[Q] were
dropped by your decisions D2 and option A. The six Im[Q] columns that stayed in the C4 library received
zero weight.

## 2. Two-band simplification (K = Ω̃ = 0)

**The general result needs no change for two bands.** The frozen C1–C4 were fitted on n = 3, 4 only. On
the four n = 2 models PHU_N1–N4 they reproduce the exact labels to ≤ 1.3e−15, 6.6e−15, 3.7e−15 and
3.4e−14 (`two_band_check.py` → `results/two_band_check.json`, `numeric_general_on_two_band`).

**What simplifies.** For two bands the other space is one state |C⟩, and ∂_aP has no V–V block. So
Q_ab = ⟨V|∂_aP|C⟩⟨C|∂_bP|V⟩, which gives Q_ab Q_cd = Q_ad Q_cb (`two_band_index_form.py` →
`results/two_band_index_form.json`):
- **Real part:** g_ab g_cd − (1/4) Ω_ab Ω_cd = g_ad g_cb − (1/4) Ω_ad Ω_cb.
  - It holds to ≤ 1.6e−16 on n = 2.
  - It fails on n = 3, 4 (0.017–0.15).
- **Imaginary part:** g_ab Ω_cd + Ω_ab g_cd = g_ad Ω_cb + Ω_ad g_cb.
  - It holds on n = 2.
  - In 2D it also holds on n = 3, 4, so it is not two-band-specific there; in 3D it fails at 0.027.
- **The C2 rewrite.** Contracted with q^hq^k and symmetrized in ij, the real part gives
  (1/4) Ω_hi Ω_kj q^hq^k = (g_hk g_ij − g_hj g_ik) q^hq^k (≤ 1.2e−15 on n = 2; 0.06–0.42 on n = 3, 4).
  So for two bands the first term of C2 becomes Δ² (g_hk g_ij − g_hj g_ik) q^hq^k. Then C2, and with it
  the order-q¹ conductivity, contains only the quantum metric and its first derivative, besides the
  energies.

### 2.1 Phase 2 recovered (q ∥ x), and the identities needed

**Method** (`two_band_check.py`). The general C_r are evaluated with every dummy index equal to x, as exact
rational polynomials. They are converted to the uncentred coefficients of F^{VV}_ij[k, t x̂] by
F_n = Σ_{m=0}^{n} (1/2)^m/m! ∂_x^m C_{n−m}, with C_0 = v^V_i v^V_j, because F[k, q] is the centred
correlator at k + q/2. They are then rewritten in Phase 2's (ε^C, Δ) basis and compared with Phase 2's
fitted formulas, term by term.

**Result.** All 19 nonzero Phase 2 targets are recovered:
- **13 of them term by term:** q⁰ xx, xy, yy; q¹ all four; q² xx, xy, Im xy; q³ xx, xy; q⁴ xx. The
  vanishing q⁰ Im xy also agrees.
- **6 up to two-band identities:** q² yy, q³ Im xy, q³ yy, q⁴ xy, q⁴ Im xy, q⁴ yy.

The differences are exact sums of the identities below, times energy factors (`two_band_identities.py`
→ `results/two_band_identities.json`). Each identity vanishes on the n = 2 models and fails on
n = 3, 4 (PHU_A1, PHU_A7). The violation is the norm relative to the largest term.

| Identity (two bands) | Used in | n = 2 | n = 3, 4 (min) |
|---|---|---|---|
| Y: Ω_xy² − 4det[g] = 0, and ∂_xY = 0, ∂_x∂_xY = 0 | q² yy (¼Δ² Y); q³ yy (⅛Δ² ∂_xY, ¼Δ ∂_xΔ Y); q⁴ yy | 3.3e−16 | 0.17 |
| X = 0, X = (1/16) Ω_xy ∂_x g_xx + ¼ (T_xxx g_xy − T_xxy g_xx) − (1/12) g_xx ∂_x Ω_xy (Phase 2a) | q³ Im xy (−Δ² X); q⁴ Im xy (Δ ∂_xΔ X, −3Δ ∂_xε^C X) | 4.9e−16 | 0.15 |
| Z_xxx: Ω_xy T_xxx − g_xy ∂_x g_xx + 2 g_xx ∂_x g_xy − g_xx ∂_y g_xx = 0 | q⁴ xy (1/16 Δ ∂_xε^C Z_xxx); q⁴ yy (⅛ Δ ∂_yε^C Z_xxx) | 3.9e−16 | 0.11 |
| R6: Ω_xy² g_xx + (1/12) Ω_xy ∂_x∂_x Ω_xy − ½ Ω_xy ∂_x T_xxy + ½ Ω_xy ∂_y T_xxx − ½ ∂_x g_xx ∂_x g_yy + ∂_y g_xx ∂_x g_xy − ½ ∂_y g_xx ∂_y g_xx = 0 | q⁴ yy: the Δ² part equals (1/32) ∂_x∂_xY − ⅛ R6 | 3.0e−16 | 0.047 |

**Where the identities come from:**
- **Y** is the real part of Q_xx Q_yy = Q_xy Q_yx.
- **Z_xxx** is the two-band T formula T_aij = −⅙(Ω_ab Γ^b_ij + Ω_ib Γ^b_ja + Ω_jb Γ^b_ai), at aij = xxx,
  multiplied by Ω_xy, with Ω_xy² = 4det[g] used to clear g⁻¹. This is my algebra; the identity itself is
  verified numerically, as in the table.
- **R6** was found by the Phase 2 rank test (library n4_yy). It is **not** an exact combination of Y, X,
  Z_abc and their derivatives times forms. It is also not a combination of the bilinear identities
  Q_{a,B} Q_{c,D} = Q_{a,D} Q_{c,B} (a, c single indices, ranks up to 6), even with the Λ antisymmetry
  relation added (exact sympy solve, and a numerical span test with residual 4%). Its derivation is
  open; probably it needs the factorization of Tr[P ∂_a∂_bP ∂_c∂_dP].

**Answer to the specification's question.** Yes: the general result, reduced with Ω_xy² = 4det[g] (and two
of its x-derivatives), X = 0, Z_xxx = 0 and R6 = 0, reproduces every Phase 2 q ∥ x formula exactly.

## 3. Notable components

- **The vertices are not expanded.** The full Phase 2 energy budget was offered (energy factors up to
  fifth derivatives, decision D1). Yet every surviving term carries, at each current vertex, only v^V_i,
  ∂_iΔ or Δ, with the index on the geometry in the last case. Columns with higher energy derivatives
  received scaled weight ≤ 3.1e−14 (`fit_C<n>.json`, `full_ols.max_scaled_weight_energy_order_ge_2`). This is
  the structure of the centred correlator, where both currents sit at c. The fit found it without being
  told.
- **The order-q¹ conductivity is set by g and Ω alone.** C2 contains only g, ∂g and ΩΩ, plus energies. T,
  whose normal part holds Σ_{a′} Ω̃_{aa′} K^{a′}_ij, first appears in C3, so at the order-q² term. Λ, which
  holds Σ_{b′,d′} g̃_{b′d′} K^{b′} K^{d′}, first appears in C4, which does not enter σ to the order-q² term.
  Λ̃ never appears, and neither do Re[Q_{a,bcde}] or Im[Q_{a,bcde}].
- **C1 is one term**, (i/2) Δ (v^V_i Ω_hj − v^V_j Ω_hi) q^h. So the order-q⁰ conductivity is
  ½ q^h∂_h ( Δ (v^V_i Ω_kj − v^V_j Ω_ki) q^k/(v^V_n q^n)² ), summed over the occupied momenta with 1/S.

## 4. Methods

### 4.1 Labels (Task A)
- **Models** (`make_models.py`, committed in baeebbd before any label):
  - P is the lowest band of `fourier_model.random_model(n, seed, spread, d)`.
  - ε^V and Δ are Fourier scalars with harmonics (1,0), (0,1), (1,±1), (2,0), (0,2) and the 3D analogues.
  - Δ is shifted to a chosen grid minimum.
  - Sets:

    | Set | Models | Dimension | n | Notes |
    |---|---|---|---|---|
    | Development | PHU_A1–A12 | 2D | 3, 4 | four normal, one with Δ_min 0.03–0.04, one with H₀ gap 0.07–0.08, per n |
    | Development | PHU_B1–B6 | 3D | 3, 4 | |
    | Fresh held-out | PHU_W1–W6 | 2D | 3, 4 | normal, small Δ, small H₀ gap, per n |
    | Two-band | PHU_N1–N4 | 2D | 2 | Section 2 only |

  Generator: `studies/phu/common/two_energy_model.py`.
- **Route.** `labels.py` computes the exact multivariate series of both correlators from the jets of H
  alone. The tensor component with q-index multiset α is (α!/n!) × the coefficient of q^α.
- **Checks** (`label_checks.py` → `results/label_checks.json`, maximum over the 18 development models):

  | Check | Result |
  |---|---|
  | vs. the independent directional Rayleigh–Schrödinger series plus polarization (`observables/intraband_index.py`) | ≤ 6.4e−15, centred and uncentred, every order |
  | vs. the literal correlator at finite q (h = 0.02, 13 points) plus polarization | ≤ 9.7e−7 centred, ≤ 1.8e−5 uncentred at order four |
  | random eigenvector phases and a random unitary in the degenerate ε^C block | ≤ 6.5e−15 |
  | parity (C1, C3 imaginary antisymmetric; C2, C4 real symmetric) | ≤ 3.3e−15 |
  | C0 = v^V_i v^V_j | 1.2e−15 |

  The finite-q check is limited by roundoff and truncation (worst on PHU_A11, minimum Δ 0.04).

### 4.2 Libraries and rank test (Task B)
- **Generator:** `src/qgeom/geometry/index_library.py`.
  - Columns are (energy factor) × (energy factor) × (forms), with index labels exactly {i, j, h, …}:
    each once, no other contraction and no Levi-Civita symbol.
  - Each column is symmetrized over the h's and (anti)symmetrized in ij.
  - Energy factors: ∂^mΔ (m ≥ 0) and ∂^mε^V (m ≥ 1), with m ≤ 5.
  - Forms: g, Ω, T, Λ, Λ̃, Re[Q_{a,bcde}], Im[Q_{a,bcde}], their derivatives and products; no g⁻¹, no
    normal frame.
  - Sizes for C0–C4: 6 / 13 / 69 / 142 / 517.
- **Rank test** (`library_rank.py` → `results/library_rank.json`, rendered in `results/library_rank.md`).
  It ran on 2D (N = 16) and 3D (N = 6) development data separately.

  | Order | 3D rank | Singular-value gap | Relations in 2D and 3D | Need Re[Q]/Im[Q] | 2D only |
  |---|---|---|---|---|---|
  | C0 | 6 | — | 0 | 0 | 0 |
  | C1 | 12 | 0.25 → 9e−16 | 1 (Bianchi) | 0 | 2 |
  | C2 | 66 | 5.0e−3 → 9e−16 | 3 (two Λ̃ identity, one Λ antisymmetry) | 0 | 0 |
  | C3 | 116 | 4.7e−4 → 1.2e−15 | 24 (Λ̃ 9, Λ 6, Bianchi 9) | 2 | 44 (one column vanishes identically) |
  | C4 | 424 | 4.1e−5 → 7.3e−16 | 75 (Λ̃ 53, Λ 22) | 18 | 0 |

  - **Quality.** All coefficients are fractions to ≤ 1e−11, and the relations hold on the data to ≤ 9e−13.
  - **Band count.** The 3D nullity is the same on the n = 3 models alone and on the n = 4 models alone.
  - **2D only.** The 2D-only relations come from three-index antisymmetrization, which vanishes in 2D;
    they were not used to drop columns. Their appearance only at C1 and C3 fits the antisymmetric (odd)
    targets.
- **Basis.** Decision D2 for general relations (drop Λ̃, then Λ, then products) and option A for the
  Re[Q]/Im[Q] relations (drop them wherever allowed; keep the dummy-first placement Im[Q_{h,klmj}],
  Im[Q_{k,lmij}]). Kept C0–C4: 6 / 12 / 66 / 116 / 424. Frozen in `library_frozen.json` (commit 4cc21b0,
  SHA-256 `c3573c00…5bed`) together with `config.json`, before any fit.

### 4.3 Fits (Task C)
- **Data.** Training: PHU_A1, A2, A3, A5, A7, A8, A9, A11, B1, B3, B4, B5. Validation: PHU_A4, A6, A10,
  A12, B2, B6. Grids 2D N = 32, 3D N = 10. Targets: Im[C_n] (odd n) and Re[C_n] (even n), at all
  components.
- **Method.** One coefficient per column, using the collaborator's unchanged `sparse_solvers.regress`
  on RMS-scaled columns, then one pruning pass (scaled weight < 1e−8 of the largest) and a refit
  (`fit.py` → `results/fit_C<n>.json`, frozen predictors `results/selection_freeze_C<n>.json`).

  | | Columns | Rows | Full fit: condition number, validation | Pruned: terms, condition number, validation |
  |---|---|---|---|---|
  | C1 | 12 | 52,384 | 3.3, 7.3e−15 | 1, 1.0, 3.9e−15 |
  | C2 | 66 | 217,728 | 1.4e2, 8.4e−15 | 5, 6.5, 8.4e−15 |
  | C3 | 116 | 152,768 | 3.8e2, 1.3e−14 | 8, 11, 4.9e−15 |
  | C4 | 424 | 482,880 | 1.2e4, 2.8e−13 | 22, 2.5e2, 5.3e−14 |

  Validation is the relative L² error, maximum over the six validation models. Pruning moved the kept
  coefficients by ≤ 3.9e−14, and the dropped columns had full-fit coefficients ≤ 4.4e−13
  (`selection_freeze_C<n>.json`, `beta` vs `beta_full`).
- **LASSO versus least squares (C2, once).** `discover_formula` ran unchanged, with the Phase 2a relaxed
  settings (KKT tolerance 1e−7, 61-point path over 10 decades) and converged.
  - The path supports grow 3, 4, 5, 6, 8, 13, ….
  - The 5-term support on the path is not the exact one (validation 0.32).
  - The first acceptable support has 6 terms, at λ/λ_max = 0.046. It is the exact 5-term support plus
    v^V_h v^V_i g_kj, which the refit sets to 2.5e−15 (`results/fits/C2_lasso.json`).
  - So even on this well-conditioned library, LASSO admits a spurious term before the last true one.
    Full least squares plus pruning gives the exact support directly.
- **Residual floor.** The residuals sit at roundoff on every model, so no missing geometric quantity is
  indicated, and no columns were added.

### 4.4 Conductivity (Task D) and the held-out evaluation
- **Method** (`assemble.py` → `results/assembly_check.json`). The Background expansion is evaluated with
  the frozen C1–C3. Derivatives along q̂ are exact: every factor is expanded in s at k + s q̂ from exact
  projector jets and scalar jets. It is compared with the exact Laurent coefficients of the literal
  integrand (`intraband_index.integrand_laurent`), on all 18 development models, for q along x, along y
  and at a generic angle (2D: 0.7 rad; 3D: (0.6, −0.48, 0.64)/|…|).
- **Development results:**

  | Order | Relative L² error (worst) | Largest pointwise error / RMS |
  |---|---|---|
  | 1/q | 6.1e−14 | 2.8e−12 |
  | q⁰ | 3.0e−12 | 1.1e−10 |
  | q¹ | 1.2e−13 | 5.0e−12 |
  | q² | 8.5e−12 | 3.4e−10 |

  - The masked fraction is 1.3–4.0%, and the exact 1/q² coefficient vanishes (≤ 8e−18).
  - The fitted C1–C3 contracted with q̂ equal the labels to ≤ 1.4e−14.
  - The larger errors at the order-q⁰ and order-q² terms sit at the mask edge. Where |v^V·q̂| ≥ its
    median, they are ≤ 7e−15 (`assembly_error_location.py` → `results/assembly_error_location.json`).
- **Fresh held-out set, evaluated once** (`heldout_eval.py` → `results/heldout.json`, N = 64, after commit
  df0e3a1 froze the predictors and the assembly):
  - C1–C4: ≤ 8.1e−14, 7.9e−15, 7.0e−15, 4.5e−14.
  - σ, order 1/q to order q²: ≤ 8.9e−14, 2.9e−12, 6.0e−13, 4.9e−12 (relative L²). The largest pointwise
    error / RMS is ≤ 3.7e−10, and the masked fraction is 2.1–3.8%.
  - Small Δ (0.03–0.04) and a small H₀ gap (0.06–0.11) are included.

### 4.5 Deviations, scope, and items for the collaborator
- **Decisions and deviations recorded:**
  - D1: the full Phase 2 energy budget for the main library.
  - D2 and option A for the basis.
  - 3D fit grid N = 10, to keep memory modest.
  - The held-out set was evaluated once, after both the fits and the assembly were frozen, as planned.
  - The finite-q cross-check is ≤ 1.8e−5, not roundoff, at the fourth order.
- **Scope.**
  - Pointwise integrands only, with no Brillouin-zone integration or Fermi-surface treatment.
  - Midpoint current, and the two-energy class H = ε^C 𝕀 − Δ P. Non-degenerate complements (more energies)
    are multiband and outside this phase.
  - Numerical evidence for exact identities, not proofs.
- **Exposure.** PHU_W1–W6 are now exposed. PHU_A, PHU_B and PHU_N are development data.
- **For the collaborator's review** (new files only; no existing file edited):
  - `src/qgeom/observables/intraband_index.py`: a raw observable that imports no geometry (audit test in
    `tests/test_phu_phase2b_labels.py`);
  - `src/qgeom/geometry/index_library.py`;
  - `studies/phu/common/two_energy_model.py`;
  - tests `tests/test_phu_phase2b_labels.py` (6) and `tests/test_phu_index_library.py` (5).
- **Checks.** All 74 user tests pass. `python -m qgeom verify` passes (H7 8.0065e−4, H8 1.0070e−3).
  `scripts/check_core.py` is still 26/28, with the same two known golden-test failures.
- **Open.**
  - The derivation of R6.
  - Whether the Λ placement in C4 should be changed with the Λ antisymmetry relation, for readability.
