# Phase 2 results: intraband correlator to q⁴ along x

## Conventions v14 note (2026-11-05)

In this file Λ_{a,ijk} (comma; code `Lambda`) means Re[Q_{a,ijk}] and Λ̃_{a,ijk} (code `Lambda_tilde`) means −2Im[Q_{a,ijk}]. Both names are retired in v14. The translation is Re[Q_{a,ijk}] = Λ_aijk + ¾(∂_(i ∂_j g_k)a − ∂_a ∂_(i g_jk)) and −2Im[Q_{a,ijk}] = −2(2∂_(a T_ijk) − ∂_a T_ijk + ¼∂_(i ∂_j Ω_k)a − 3g_(ij Ω_k)a), where Λ_aijk = Re[Q_(a,ijk)] is the kurtosis tensor (no comma).

For q along x: Re[Q_{x,xxx}] = Λ_xxxx and Re[Q_{x,xxy}] = Λ_xxxy + ¼(∂_x∂_y g_xx − ∂_x∂_x g_xy). The order-q⁴ terms are restated in the migration report (M6); `Lambda_xxxx`-type names of Phase 2a (`formulas_epsV.md`) translate the same way.

Every number in this file is unchanged (`docs/results/phu_conventions_v14_migration.md`). The text below is left as written.

*Branch `feature/phu-phase2`, 2026-10-22. Exploratory work in the user's lane, not a ticket.
macOS 15.2 (arm64), Python 3.12.7, NumPy 2.5.4, sympy 1.14.0 (installed into the project
environment for Task F). Code written with Claude Code (Opus 5.5) under the user's direction;
disclose as AI-tool use per the course rules. Notation follows `docs/notes/CONVENTIONS.md` v3.*

**Blind rule.** The user's hand expansion and Kozii et al., PRL 126, 156602 (2021),
Supplemental Material Section I.C, were not looked at, reconstructed or used. Comparisons
happen in the Project chat.

**Scope.**
- Two-band models with one occupied band V, the midpoint current, and pointwise integrands only.
- This report covers q ∥ x, as agreed for the midway report. q ∥ y and the mixed components
  come next.

**Sources.** Scripts are in `studies/phu/intraband/`. Each number names the script and its
output file, written as script → file.

## 1. Headline

- **The label.** F^{VV}_ij[k, q] = Tr[P[k] ∂_iH[k + q/2] P[k + q] ∂_jH[k + q/2]] is now a raw
  observable, with Taylor coefficients up to q⁴ from two independent routes.
- **The identified coefficients.** All 19 nonzero targets were identified on frozen
  rule-generated libraries: F^{(n)}_{ij,x…x} for n = 0–4 (Re xx, Re xy, Re yy, Im xy), except
  Im F⁽⁰⁾_xy, which is identically zero. Each is written as two energy factors (∂^mε^C or
  ∂^mΔ) times tangent geometric blocks. Every coefficient is an exact fraction with a
  denominator 2^a·3^b ≤ 768, to ≤ 5.7e−11.
- **The fresh held-out test.** Six general two-band models (two normal-gap, two small-gap with
  minimum gap 0.25 and 0.13, one with C = +1, one with C = −1) are reproduced to:
  - ≤ 2.4e−14 for n ≤ 2;
  - ≤ 3.6e−14 for n = 3;
  - ≤ 5.7e−11 for n = 4.

  (`fit.py` → `results/fit_n<n>.json`, `heldout`.)
- **The intraband integrand.** For K^{VV}_ij[k, q x̂]:
  - the q⁻² coefficient vanishes pointwise;
  - the q⁻¹ coefficient vanishes for K^{VV}_xx, but **not** for K^{VV}_yy or the symmetric
    part K^{VV}_S (§4.4);
  - the q² coefficient exists only in the antisymmetric part K^{VV}_A. Assembled symbolically
    from the fitted F^{(n)}, it matches the exact Laurent coefficient pointwise to ≤ 7.5e−13 (§6).
- **Findings that need the user's attention:**
  1. The S2 family satisfies ∂_x³H = −∂_xH identically, which produces family-specific
     identities. General two-band models were added with the user's approval (§5.1).
  2. The collaborator's LASSO cannot converge on the n = 3, 4 libraries. These orders use the
     approved OLS-plus-pruning route (§5.3).

## 2. Task A and new code

- **`git fetch` on 2026-10-22:** no new commits on `feature/two-band-workflow`. The
  collaborator's separate branch `feature/framework-examples-2026-10-21` is unchanged and was
  not merged.
- **New or changed modules:**
  - `src/qgeom/geometry/hermitian_forms.py`: the rank-5 form Q_{a,ijkl} = Tr[P ∂_aP ∂_i∂_j∂_k∂_lP]
    with code names `ReQ5`, `ImQ5`. Channels are labelled like `ReQ5_x,xxxy`.
  - `src/qgeom/geometry/intraband_library.py` (new): rules R1–R6.
  - `src/qgeom/observables/intraband_kernel.py` (new raw observable; no geometry or learner
    imports, audit-tested).
- **Study helpers:** `studies/phu/common/general_two_band.py` (general two-band models).
- **Tests:** `tests/test_phu_phase2_geometry.py` (8) and `tests/test_phu_intraband_kernel.py` (9).
  All 63 user tests pass. `qgeom verify` passes, and `check_core.py` is still 26/28 with the
  same two roundoff failures.

## 3. Task B: rank-5 form, energy jets, library

- **ReQ5 and ImQ5** (`tests/test_phu_phase2_geometry.py`, on two-band models and CP², CP³
  embedding checks), each to ≤ 1e−12 or better:
  - Re[Q_{a,ijkl}] = ½Tr[∂_aP ∂_i∂_j∂_k∂_lP] (R.4 (i));
  - Re[Q_{a,ijkl}] − Re[Q_{i,ajkl}] = ∂_iΛ_{a,jkl} − ∂_aΛ_{i,jkl} (R.4 (ii));
  - symmetry in ijkl;
  - invariance under random eigenvector phases.
- **Independent components** over 22 S2 two-band models, 2D (`rank5_components.py` →
  `results/rank5_components.json`): all **10 of 10** for ReQ5 and **10 of 10** for ImQ5. The
  smallest scaled singular values are 2.9e−2 and 3.1e−3.
- **Energy jets.** ∂^mε^C and ∂^mΔ for m ≤ 5 come from the exact recursion. They agree with
  `band_jets.py` for m ≤ 2 to ≤ 1e−11, and with finite differences for m = 3–5 to ≤ 1e−6 (tests).
- **Library rule R3 cap.** I cap m ≤ 5. Each vertex ∂_iH[k + q/2] expanded to fourth order
  carries at most ∂⁵ε^C, ∂⁵Δ, or ∂⁴Δ (from the term −Δ∂_iP). Rules R1–R5 alone would also
  allow Δ·∂⁶ε^C and Δ·∂⁶Δ at n = 4, which the vertex expansion cannot produce.
- **Library sizes** for q ∥ x (generated, before relations), for ij = xx / xy / yy:

| n | 0 | 1 | 2 | 3 | 4 |
|---|---|---|---|---|---|
| columns | 6 / 8 / 6 | 10 / 20 / 20 | 23 / 53 / 69 | 44 / 127 / 195 | 87 / 287 / 517 |

## 4. Task C: labels

Checks on H1–H6 and PHU_X1–X6 at N = 64 (`label_checks.py` → `results/label_checks.json`;
maximum over the 12 models):

| Check | Result |
|---|---|
| (i) F⁽⁰⁾_ij = v^V_i v^V_j | ≤ 5.7e−16 |
| (ii) Hermiticity, F^{(n)}_ij* = F^{(n)}_ji (n ≤ 4), and at finite q | ≤ 5.6e−16; ≤ 4.7e−16 |
| (iii) random eigenvector phases | ≤ 8.9e−16 |
| (iv) route (a) vs route (b), H1–H6, n = 0, 1, 2, 3, 4 | 8.3e−13, 1.2e−11, 2.5e−11, 1.8e−8, 7.9e−8 |
| (iv) route (a) vs route (b), PHU_X1–X6, n = 0, 1, 2, 3, 4 | 1.5e−12, 9.0e−11, 2.9e−9, 9.2e−8, 1.7e−7 |

### 4.1 The two routes
- **Route (a), finite q:** the literal F^{VV} at t = jh, j = −6, …, 6, interpolated by a
  degree-12 polynomial. The step is h = 0.04·min(1, Δ_min/2).
- **Route (b), exact:** the Rayleigh–Schrödinger series of the occupied band at k + t x̂.
  It provides the labels.

### 4.2 Accuracy of route (a)
- The target ≤ 1e−10 for n ≤ 2 is **met on H1–H6** (≤ 2.5e−11).
- On the small-gap models it is not met at n = 2: PHU_X3 (gap 0.20) reaches 2.9e−9. A scan of
  steps found no better than 3.4e−10 there, where roundoff and truncation meet.
- Convergence: halving h increases the n ≥ 2 error, because the error is roundoff-dominated
  (`iv_convergence_h_h2_h4`).

### 4.3 Laurent coefficients of K^{VV}_ij[k, q x̂]
- **Source:** `intraband_kernel.kernel_laurent_series` (exact), on the points where
  |v^V_x| > 5% of its median. The masked fraction is 2.1–4.1%.
- **Symmetry:** K^{VV}_A is even in q and K^{VV}_S, K^{VV}_xx, K^{VV}_yy are odd, so the
  nonzero powers are q⁻², q⁰, q² for A and q⁻¹, q¹ for the others.
- **q⁻² coefficient:** vanishes; max |coefficient| / max (v^V_x)²/(v^V_x)² ≤ 1.4e−12.
- **Finite-q Laurent fit:** compared with the exact values (per-point step
  h_k = 0.01·min(1, Δ_min/2)·|v^V_x|/median|v^V_x|), it agrees to:
  - ≤ 4e−8 (H) and 7e−7 (X) for q⁻¹ and q⁰;
  - ≤ 3e−4 (H) and 2e−2 (X) for q¹ and q².

  These limits come from roundoff in the t²-weighted fit. The exact series is used from here on.

### 4.4 The q⁻¹ coefficient (open question): answer
It vanishes pointwise for K^{VV}_xx, to ≤ 6.3e−12 relative to the other components at the same
k. It is **nonzero** for K^{VV}_xy, K^{VV}_yx and K^{VV}_yy: medians of |coefficient| are
0.6–2.0 for xy and 0.9–4.9 for yy, with maxima up to 5.2e5 near the mask edge, where v^V_x → 0.

**Explanation** (exact algebra; source `assemble.py` → `results/assembly_symbolic.json`):
- The q⁻¹ coefficient is K^{VV,(−1)}_ii = 2i(2F⁽⁰⁾_ii e₂ − F⁽¹⁾_ii e₁)/e₁³, with
  e_m = ∂_x^mε^V/m!.
- The fitted first-order coefficients are F⁽¹⁾_{xx,x} = v^V_x ∂_xv^V_x and
  F⁽¹⁾_{yy,x} = v^V_y ∂_xv^V_y (§5.4).
- For ii = xx the bracket vanishes identically. For ii = yy it equals
  v^V_y(v^V_y ∂_xv^V_x − v^V_x ∂_xv^V_y), which is nonzero unless v^V_y/v^V_x is constant along x.
- The q⁻¹ term of K^{VV}_S has the same structure.
- **Note:** this is a statement about the pointwise integrand. Whether it survives Brillouin-zone
  integration is not addressed in Phase 2.

## 5. Tasks D and E: libraries and identification

### 5.1 Finding: the S2 family has extra identities
- **First rank test** (22 S2 models; `library_rank.py --s2-only` →
  `results/library_rank_s2_only_pivot_old.json`). It found, already at n = 2 (ij = xx), a
  relation between energy jets and the metric:

  ∂_xΔ ∂_x³ε^C = −6Δ ∂_xε^C ∂_xg_xx + 3Δ ∂_xΔ ∂_xg_xx − 12 ∂_xε^C ∂_xΔ g_xx + ∂_xε^C ∂_x³Δ + 6(∂_xΔ)² g_xx.

- **Origin:** every term of the S2 Hamiltonian is sin or cos of a unit wavevector along x
  (or independent of x), so ∂_x³H = −∂_xH holds identically. It is verified to 7.8e−16.
- **Consequence:** on 22 random two-band models with second-neighbour harmonics, this relation
  disappears, and the number of relations drops from 14 to 4 (n3_xx) and from 35 to 13 (n4_xx).
  A fit on S2 data alone would be unique only modulo identities special to S2, and an S2
  held-out set could not detect that.
- **Remedy (approved by the user):** add general two-band models (`general_two_band.py`,
  harmonics up to (2,0), (0,2), (1,±1)). The models are PHU_G1–G12 for development (seed
  20261025) and PHU_Z1–Z6 as the fresh held-out set (seed 20261026). Both were generated and
  committed in 2458e55 before any evaluation.

### 5.2 Rank test and freeze
- **Rank test** on 34 development models (22 S2 + 12 general), N = 32 (`library_rank.py` →
  `results/library_rank.json`). The singular-value gaps are clean, 9–11 orders of magnitude.
- **Relations:**
  - n ≤ 1: none.
  - n = 2: the I4 identity (Λ̃ through ∂T, ∂∂Ω, gΩ) times Δ², the Λ antisymmetry relation,
    and the two-band identity Ω_xy² = 4(g_xx g_yy − g_xy²).
  - n = 3, 4: also Leibniz-type relations that involve ReQ5 and ImQ5. Example:
    Δ² ∂_xΛ_{x,xxx} = (1/6)Δ² ∂_x³g_xx + (2/3)Δ² ReQ5_{x,xxxx}, which follows from ∂_x of
    ½Tr[∂_xP ∂_x³P].
- **Rational coefficients:** every relation has coefficients that are fractions to ≤ 1e−12,
  except at n = 4, where 62–127 relations are reduced together; there the deviations reach
  1e−8 and the residuals ≤ 4e−10.
- **Canonical basis** (the user's decision for relations involving ReQ5/ImQ5): drop
  ReQ5/ImQ5 components wherever a relation allows, then Λ̃, then Λ, then products. A ReQ5 or
  ImQ5 column that remains in the library therefore carries content not expressible through
  the lower forms in it.
- **Frozen libraries:** `library_frozen.json` (SHA-256 `931d8ecb…cb23`, commit ec53203),
  kept columns for ij = xx / xy / yy:
  - n = 0: 6 / 8 / 6;
  - n = 1: 10 / 20 / 20;
  - n = 2: 22 / 50 / 65;
  - n = 3: 40 / 110 / 168;
  - n = 4: 74 / 225 / 390;
  - Δ^r control libraries: 3× each, up to 1170.
- **Fit configuration** in `config.json`, committed before any label. Two amendments are
  recorded there, both made before the affected held-out evaluation:
  - N = 64 for all development fits (memory);
  - the OLS fallback for n ≥ 3.

### 5.3 Identification
- **Data:**
  - training: 20 models (14 S2 + PHU_G1, G2, G5, G6, G9, G11);
  - validation: 14 models (8 S2 + PHU_G3, G4, G7, G8, G10, G12);
  - the six fresh models are evaluated once each, at N = 256.
- **n ≤ 2:** the collaborator's `discover_formula`, unchanged, with acceptance < 1e−8 and a
  61-point path over 10 decades.
- **n = 3, 4:** that LASSO fails its own KKT check on the 61-point path and on the T005 path.
  For example, at path point 10 (λ/λ_max ≈ 0.02) on the 40-column n3_xx library. With the
  user's approval, these orders use:
  - full OLS with the collaborator's unchanged `sparse_solvers.regress`;
  - then one pruning pass: drop terms with scaled weight < 1e−8 × the largest, and refit.

  A LASSO retry with relaxed solver settings is still pending (approved, not yet run).
- **Pruning at n ≤ 2:** the same pruning is applied as a diagnostic on top of the LASSO
  selection, as in Phase 1. The tables report the pruned formulas.

Results (`summarize.py` → `results/summary.md`; formulas in `formulas.py` → `results/formulas.md`):

| Target | Library | Method | Terms | Validation | Held-out max: pruned / primary / control | max \|coef − p/q\|, q ≤ 4000 | Control: Δ^±1 weight |
|---|---|---|---|---|---|---|---|
| n0 Im xy | — | identically zero (max \|Im\|/max \|F\| = 1.4e−16) | 0 | — | — | — | — |
| n0 xx | 6 | discover_formula | 3 | 1.2e−15 | 1.7e−15 / 3.9e−15 / 4.4e−15 | 4.8e−15 | 1e−15 |
| n0 xy | 8 | discover_formula | 4 | 2.8e−15 | 4.7e−15 / 2.3e−15 / 6.5e−15 | 1.6e−15 | 1e−15 |
| n0 yy | 6 | discover_formula | 3 | 1.3e−14 | 1.2e−14 / 3.0e−15 / 4.2e−15 | 2.5e−14 | 3e−15 |
| n1 xx | 10 | discover_formula | 4 | 2.2e−15 | 3.0e−15 / 3.0e−15 / 4.4e−15 | 6.7e−15 | 4e−15 |
| n1 xy | 20 | discover_formula | 8 | 8.4e−15 | 8.4e−15 / 4.1e−15 / 3.6e−15 | 7.4e−15 | 2e−14 |
| n1 Im xy | 20 | discover_formula | 2 | 1.1e−15 | 1.3e−15 / 1.1e−15 / 8.1e−16 | 5.6e−16 | 9e−15 |
| n1 yy | 20 | discover_formula | 4 | 2.2e−15 | 2.5e−15 / 3.7e−15 / 5.2e−15 | 3.3e−15 | 2e−14 |
| n2 xx | 22 | discover_formula | 12 | 8.7e−15 | 9.5e−15 / 9.4e−15 / 1.8e−14 | 3.6e−14 | 8e−14 |
| n2 xy | 50 | discover_formula | 22 | 5.5e−15 | 6.0e−15 / 6.4e−15 / — | 9.4e−15 | 6e−13 |
| n2 Im xy | 50 | discover_formula | 6 | 2.7e−15 | 1.9e−15 / 1.3e−14 / 2.4e−14 | 1.2e−15 | 1e−13 |
| n2 yy | 65 | discover_formula | 16 | 6.0e−15 | 5.1e−15 / 1.3e−14 / — | 9.1e−15 | 5e−13 |
| n3 xx | 40 | OLS + pruning | 19 | 1.3e−14 | 1.3e−14 (all three) | 2.3e−14 | 4e−12 |
| n3 xy | 110 | OLS + pruning | 44 | 5.7e−14 | 1.6e−14 (all three) | 8.9e−15 | 1e−10 |
| n3 Im xy | 110 | OLS + pruning | 24 | 3.0e−14 | 3.6e−14 (all three) | 2.8e−14 | 3e−11 |
| n3 yy | 168 | OLS + pruning | 32 | 1.2e−13 | 1.5e−14 (all three) | 1.6e−13 | 1e−9 |
| n4 xx | 74 | OLS + pruning | 39 | 2.5e−11 | 5.7e−11 (all three) | 5.7e−11 | 3e−11 |
| n4 xy | 225 | OLS + pruning | 90 | 6.4e−13 | 6.7e−13 (all three) | 2.9e−12 | 3e−9 |
| n4 Im xy | 225 | OLS + pruning | 53 | 9.3e−13 | 2.9e−12 (all three) | 8.0e−12 | 4e−9 |
| n4 yy | 390 | OLS + pruning | 76 | 1.2e−12 | 9.9e−13 / 9.9e−13 / 1.4e−11 | 1.6e−12 | 1e−7 |

How to read the table:
- **Held-out:** maximum relative L² error over PHU_Z1–Z6 (min gaps at N = 256: 7.81, 2.41,
  0.254, 0.133, 0.595 with C = +1, and 0.411 with C = −1).
- **"—" under control:** the control LASSO failed its KKT check on both paths, so no control
  predictor was frozen.
- **"Control: Δ^±1 weight":** the largest scaled full-OLS weight on an r = ±1 column, relative
  to the largest weight. Homogeneity is rediscovered by every control fit.
- **Control supports:** with OLS + pruning they reduce to the same supports as the main
  library, except for n4 yy (99 vs 76 terms; that control library has condition number 4.5e11).

### 5.4 Fractions, residual floor, LASSO behaviour
- **Fractions.**
  - With the specified rule (q ≤ 48), all coefficients for n ≤ 3 except Im F⁽³⁾_xy are
    fractions to ≤ 1.6e−13.
  - Im F⁽³⁾_xy and all n = 4 coefficients need larger denominators. With q ≤ 4000, every
    coefficient of every order is a fraction to ≤ 5.7e−11, and all denominators have the form
    2^a·3^b (largest 768). That is consistent with 1/n!, the factors (1/2)^n of the midpoint
    routing, and Leibniz coefficients (`results/formulas.md`, both columns).
- **Residual floor.** It is roundoff for n ≤ 3 (≤ 1.3e−13 on validation). At n = 4 the
  libraries are ill-conditioned (full-OLS condition numbers 8.5e6–5.0e8). Full OLS reaches
  7.8e−13 to 2.5e−11 on validation. The pruned n4 xx formula is at 2.5e−11 (validation) and
  5.7e−11 (held-out). That is consistent with the conditioning, so no missing term is indicated.
- **LASSO paths at n ≤ 2.** They grow non-monotonically, admit small spurious terms before the
  exact support, and reach acceptance only at large supports. Examples:
  - n2 xy: sizes 1, 2, …, 46 along the path; first acceptable support 40; pruned to 22.
  - In every case the pruning diagnostic gives the same held-out accuracy.

  The T005 1% rule would select much smaller (approximate) supports
  (`one_percent_rule_size` in `fit_n<n>.json`).
- **Two-band caution (specification R.3).** For two bands, T, Λ, Λ̃ and the rank-5 forms are
  functions of g and Ω where Ω_xy ≠ 0. These functional dependences are nonlinear (they
  involve g⁻¹), so the columns stay linearly independent. The fitted formulas are therefore
  unique relative to the frozen library, not absolutely.

### 5.5 The low-order formulas
Exact algebra on the fitted terms; v^V_i = ∂_iε^C − ∂_iΔ; source `results/formulas.md`:
- **F⁽⁰⁾_ij = v^V_i v^V_j.** Fitted as (∂_iε^C − ∂_iΔ)(∂_jε^C − ∂_jΔ), with coefficients ±1
  and ±2 to ≤ 2.5e−14.
- **F⁽¹⁾_{xx,x} = v^V_x ∂_xv^V_x and F⁽¹⁾_{yy,x} = v^V_y ∂_xv^V_y** (4 terms each, coefficients ±1).
- **Im[F⁽¹⁾_{xy,x}] = ½Δ v^V_x Ω_xy.** Fitted as ½Δ∂_xε^C Ω_xy − ½Δ∂_xΔ Ω_xy.
- **Im[F⁽²⁾_{xy,xx}] = ¼∂_x(Δ v^V_x Ω_xy).**
  - The six fitted terms, each with coefficient ±1/4, are ¼Δ v^V_x ∂_xΩ_xy + ¼Δ ∂_xv^V_x Ω_xy
    + ¼∂_xΔ v^V_x Ω_xy, written out in ε^C and Δ.
  - So Im[F⁽²⁾_{xy,xx}] = ½∂_x Im[F⁽¹⁾_{xy,x}].
  - Whether this pattern continues to n = 3, 4 has not been checked (24 and 53 fitted terms).
- **Higher orders:** Re[F^{(n)}_xy] for n ≥ 1 and all n ≥ 3 components are listed in full in
  `results/formulas.md`.

## 6. Task F: the assembled q² coefficient of K^{VV}

**Derivation.**
- Notation: t = q along x, e_m = ∂_x^mε^V/m!, and a_n = Im[F^{(n)}_{xy,x…x}]. So e₁ = v^V_x,
  e₂ = ½∂_xv^V_x, e₃ = (1/6)∂_x²v^V_x, e₄ = (1/24)∂_x³v^V_x.
- By Hermiticity, G^{VV}_xy − G^{VV}_yx = 2i Im[F^{VV}_xy]/(ε^V[k] − ε^V[k + t x̂])².
- Hence K^{VV}_A[k, t x̂] = 2 × (the even part in t of Im[F^{VV}_xy[k, t x̂]]/(ε^V[k] − ε^V[k + t x̂])²).
- With ε^V[k] − ε^V[k + t x̂] = −t(e₁ + e₂t + …) and a₀ = 0 (§5.3), sympy gives (`assemble.py`
  → `results/assembly_symbolic.json`):

  K^{VV,(0)}_A = 2(a₂e₁² − 2a₁e₁e₂)/e₁⁴,

  K^{VV,(2)}_A = 2(a₄e₁⁴ − 2e₁³(a₁e₄ + a₂e₃ + a₃e₂) + 3e₁²(2a₁e₂e₃ + a₂e₂²) − 4a₁e₁e₂³)/e₁⁶.

- The K^{VV}_xx, K^{VV}_yy and K^{VV}_S channels have no q² term (they are odd in q). Their q⁻¹
  and q¹ coefficients are in the same file.

**With the identified a₁, a₂** (§5.5): K^{VV,(0)}_A = ½(∂_xΔ Ω_xy + Δ ∂_xΩ_xy)/v^V_x − ½Δ Ω_xy ∂_xv^V_x/(v^V_x)².
This is exact algebra from the two formulas above. It is also checked directly against the exact
Laurent coefficient on PHU_Z1–Z6, H1 and H2, to ≤ 6.3e−13 (`check_q0_closed_form.py` →
`results/q0_closed_form.json`).

**For K^{VV,(2)}_A**, substitute:
- a₁ = ½Δ v^V_x Ω_xy and a₂ = ¼∂_x(Δ v^V_x Ω_xy);
- a₃ = Im[F⁽³⁾_{xy,xxx}], 24 terms (`results/formulas.md`, section n3_xy_im);
- a₄ = Im[F⁽⁴⁾_{xy,xxxx}], 53 terms (section n4_xy_im).

Powers up to (v^V_x)⁻⁶ appear, as expected.

**Pointwise check** against the exact Laurent coefficients (`assemble.py --check` →
`results/assembly_check.json`). Points with |v^V_x| > 5% of its median, on H1–H6 and
PHU_X1–X6, using the frozen pruned (and primary) predictors:

| Laurent channel | Assembled vs exact, max over 12 models (pruned / primary) |
|---|---|
| K_A, q⁰ | 3.5e−13 / 3.6e−13 |
| **K_A, q²** | **7.2e−13 / 7.5e−13** |
| K_S, q⁻¹ | 7.8e−14 / 4.6e−14 |
| K_S, q¹ | 2.7e−13 / 1.6e−13 |
| K_yy, q⁻¹ | 9.2e−15 / 3.5e−15 |
| K_yy, q¹ | 1.1e−14 / 8.4e−15 |
| K_xx, q⁻¹ (zero channel; assembled / scale) | 8.2e−11 / 1.3e−10 |
| K_xx, q¹ | 2.2e−7 / 1.5e−7 |

The K_xx q¹ coefficient is small and results from strong cancellation, consistent with its
vanishing q⁻¹ partner. The other channels agree to roundoff.

## 7. Scope, caveats, next steps
- **Covered:** q ∥ x. q ∥ y and the mixed components were dropped after review (Phase 2a):
  the identified formulas are exact pointwise identities among the jets of H, so they hold in
  any rotated frame.
- **The q⁻¹ term of K^{VV}_S and K^{VV}_yy.** It is nonzero pointwise; whether it integrates
  to zero is open.
- **Exposure.** PHU_Z1–Z6 are now exposed. PHU_G1–G12 and the S2 models are development data.
- **Recorded deviations from the specification:**
  1. general two-band models were added (user-approved, §5.1);
  2. N = 64 for development fits (approved for n = 3, 4; amended for all orders before any label);
  3. OLS + pruning for n ≥ 3 after the LASSO failed (user-approved);
  4. the m ≤ 5 cap in rule R3 (§3).
- **For the collaborator's review:**
  - the new observable `intraband_kernel.py`;
  - `intraband_library.py`;
  - the rank-5 form entries in `hermitian_forms.py`;
  - the LASSO non-convergence on libraries with condition numbers ≳ 1e4 (default solver settings;
    see Phase 2a, §8.4).

## 8. Phase 2a: consolidation and limited LASSO retry (2026-10-22)

**Notation in this section.** Orders of q are named in words. A_n is the qⁿ coefficient of
Im[F^{VV}_xy[k, q x̂]], and R_n is the qⁿ coefficient of Re[F^{VV}_ij[k, q x̂]] (ij = xx, xy, yy).
Scripts are in `studies/phu/intraband/`.

### 8.1 Exact relations between orders (Task A)

**The statement** (proof by cyclicity and Hermiticity, from the Project chat):
- A₀ = 0, A₂ = ½∂_xA₁, A₄ = ½∂_xA₃ − (1/24)∂_x³A₁;
- R₁ = ½∂_xR₀, R₃ = ½∂_xR₂ − (1/24)∂_x³R₀.

So only R₀, R₂, R₄ and A₁, A₃ carry independent information.

**1. Pointwise, on the exact labels.** `phase2a_series.py` → `results/phase2a_series.json`.
- **Method:** an exact two-variable series of F^{VV}_ij[k + s x̂, t x̂] up to total degree 4, so
  each ∂_x^m of a q-coefficient is m! times an s^m coefficient, with no numerical
  differentiation.
- **Result**, on all 34 development models, maximum relative error:

| Relation | A₀ = 0 | A₂ | A₄ | R₁ (xx, xy, yy) | R₃ (xx, xy, yy) |
|---|---|---|---|---|---|
| Max relative error | 4.1e−16 (relative to Re[F_xy]) | 3.9e−16 | 1.9e−15 | 2.2e−16, 3.7e−16, 3.2e−16 | 4.8e−16, 9.9e−16, 4.6e−16 |

**2. Symbolically, on the fitted formulas.** `phase2a_symbolic.py` → `results/phase2a_symbolic.json`.
- **Method:** each fitted formula, with its exact fractions, is a polynomial in named jets; ∂_x
  acts by the product rule.
- **A₂ and all R relations** hold term by term (0 surviving terms).
- **A₄** leaves 15 terms. Their sum equals, term for term, the Project chat's expression
  Δ(∂_xΔ + 3∂_xε^V)X − ½Δ²∂_xX (0 surviving terms in the difference), with
  X = (1/16)Ω_xy∂_xg_xx + ¼(T_xxx g_xy − T_xxy g_xx) − (1/12)g_xx∂_xΩ_xy.
- **The A₄ residual evaluated numerically** is ≤ 8.8e−16 of its largest term on the 34
  development models.

**3. X = 0 is a two-band identity.** Checked with the exact geometry module (same file):
- **Two-band models** (34 development + 6 held-out, used here only as geometry): ‖X‖/max‖term‖ ≤ 9.3e−16.
- **Embedding checks:** CP² 4.3e−2 and 8.9e−3; CP³ 5.2e−3 and 9.7e−2. So X ≠ 0 for one
  projector in CP² and CP³.
- **The Phase 2 rank test found X = 0, times an energy factor,** in three libraries
  (`results/library_rank.json`):
  - n3_xy: Δ²X;
  - n4_xy: Δ∂_xΔ X and Δ∂_xε^C X;
  - n4_yy: Δ∂_yΔ X and Δ∂_yε^C X.

  Each relation read 16X = 0, solved for Ω_xy∂_xg_xx, i.e.
  Ω_xy∂_xg_xx = (4/3)g_xx∂_xΩ_xy + 4g_xx T_xxy − 4g_xy T_xxx. **The canonical basis therefore
  dropped the column (energy factor) × Ω_xy∂_xg_xx** in each case.

**4. Consequence.** The fitted formulas are valid for two bands. They are unique only modulo
two-band identities such as X = 0 and Ω_xy² = 4det[g], both of which the frozen basis used.

### 8.2 The formulas in ε^V (Task B)

**Method.** `phase2a_epsv.py` → `results/formulas_epsV.md` and `results/phase2a_epsv.json`.
Exact rational algebra, ∂^Aε^C = ∂^Aε^V + ∂^AΔ. The rewritten formulas reproduce the originals
numerically to 5.5e−16 (H1, PHU_G1).

**Term counts.** These agree exactly with the Project chat:

| Order of q | (ε^C, Δ) form: xx / xy / yy / Im xy | (ε^V, Δ) form: xx / xy / yy / Im xy |
|---|---|---|
| q⁰ | 3 / 4 / 3 / — | 1 / 1 / 1 / — |
| q¹ | 4 / 8 / 4 / 2 | 1 / 2 / 1 / 1 |
| q² | 12 / 22 / 16 / 6 | 5 / 9 / 8 / 3 |
| q³ | 19 / 44 / 32 / 24 | 9 / 21 / 18 / 16 |
| q⁴ | 39 / 90 / 76 / 53 | 22 / 52 / 49 / 36 |

### 8.3 Closed form of the intraband Hall integrand (Task C)

**Derivation (Project chat).**
- Define W[c, q] = Im[F_xy][c − q/2, q]/(ε^V[c + q/2] − ε^V[c − q/2])². It is odd in q, and
  K^{VV}_A[k, q] = W[k + q/2, q] − W[k − q/2, q], so every order in q is an exact ∂_x derivative.
- With v = v^V_x and ε = ε^V:
  - **the q⁰ coefficient of K^{VV}_A** = ∂_x(A₁/v²);
  - **the q² coefficient of K^{VV}_A** = ∂_x[(A₃ − ⅛∂_x²A₁)/v² − A₁∂_x³ε/(12v³) + (1/24)∂_x²(A₁/v²)].

**Check.** Pointwise against the exact Laurent coefficients, on the masked points of Phase 2
Task F, using the exact two-variable series (`phase2a_series.py`): ≤ 8.0e−13 for the q⁰
coefficient and ≤ 4.8e−12 for the q² coefficient, on all 34 development models (masked
fraction ≤ 4.6%).

**With the identified formulas** (§5.5, `results/formulas.md`, `results/formulas_epsV.md`):
- A₁ = ½Δ v^V_x Ω_xy, so **the q⁰ coefficient of K^{VV}_A = ½∂_x(ΔΩ_xy/v^V_x)**.
- A₃ is the fitted q³ coefficient of Im[F^{VV}_xy]: 24 terms in the (ε^C, Δ) form, 16 in the
  (ε^V, Δ) form. Substituting it and A₁ into the bracket above gives the q² coefficient of
  K^{VV}_A as a total ∂_x derivative.
- Both coefficients are total ∂_x derivatives of functions that are singular where v^V_x = 0.
  Since ε^V is periodic in k_x, v^V_x vanishes somewhere on every k_x cycle (Rolle), so no
  statement about the Brillouin-zone integral follows from this form alone. The Fermi-surface
  treatment is outside Phase 2.

### 8.4 Limited LASSO retry (Task D)

**Runs.** `phase2a_lasso.py` → `results/lasso_retry/<target>_<basis>_<path>.json`; development
data only.
- **Solver settings,** approved before any run: KKT tolerance 1e−7 (was 1e−9) and
  max_sweeps = 1,000,000 (was 200,000). `discover_formula` is unchanged in code.
- **Paths:** 61 points over 10 decades, and T005 (31 points over 5 decades). The T005 path is
  exactly the first 31 points of the 61-point path (λ/λ_max = 10^(−i/6)), so it is the
  61-point path truncated at λ/λ_max = 1e−5.
- **ε^V libraries:** rank-tested with the same rules and preference, then frozen and committed
  before fitting (`phase2a_epsv_library.py` → `results/library_rank_epsV.json`,
  `library_frozen_epsV.json`, SHA-256 `08e4bacc…764d`, commit f20121a).
  - n3_xy: 127 columns, 17 relations, 110 kept.
  - n4_xx: 87 columns, 13 relations, 74 kept.
  - These are the same numbers as in the ε^C basis.

**Results:**

| Target, basis | Full-OLS condition number | Reference support (OLS + pruning) | KKT failures (both paths) | Selected support, 61-point path | Contains the reference? | Held-out max (once, selected support ≠ reference) |
|---|---|---|---|---|---|---|
| q³ of Im[F_xy], (ε^C, Δ) | 5.9e5 | 24 | none (≤ 419,285 sweeps) | 73 (first acceptable at path point 43) | yes, 24 of 24 | 2.1e−13 |
| q³ of Im[F_xy], (ε^V, Δ) | 7.0e5 | 16 | none (≤ 292,056 sweeps) | 54 (point 41) | yes, 16 of 16 | 2.6e−14 |
| q⁴ of Re[F_xx], (ε^C, Δ) | 8.5e6 | 39 | none (≤ 902,534 sweeps) | none acceptable | — | — |
| q⁴ of Re[F_xx], (ε^V, Δ) | 1.2e7 | 22 | none (≤ 464,006 sweeps) | 74, the whole library (point 58) | yes, 22 of 22 | 2.8e−12 |

- On the T005 path no support is acceptable for any of the four (its supports are the first
  31 points above).
- **The LASSO coefficients themselves** never come close to the 1e−8 target: their best
  validation error along each path is 7.8e−2 to 4.7e−1 (shrinkage). Only the OLS refits of
  the large supports are accurate.

**Reading:**
- **The original failure was a convergence limit, not a data problem.** With the relaxed
  settings, the KKT check passes at every point.
- **The path never isolates the exact support.** It admits spurious terms before the last
  true one, and acceptance at < 1e−8 then requires supersets of 54–74 terms (Figure 2). The
  single OLS + pruning pass recovers the exact reference supports.
- **The (ε^V, Δ) hypothesis is partly supported.** The true support is sparser (16 vs 24, and
  22 vs 39 terms). The selected supersets are smaller (54 vs 73), and only the ε^V basis
  reaches an acceptable support for the q⁴ coefficient of Re[F_xx]. But the condition
  numbers are slightly larger (7.0e5 vs 5.9e5, and 1.2e7 vs 8.5e6), and in neither basis does
  LASSO recover the exact support.

**Figures** (`phase2a_figures.py` → `figures/`, PNG and PDF):
- `library_size_condition`: kept library size and full-OLS condition number against the order
  of q, for each component (source `results/fit_n<n>.json`). Condition numbers rise from about
  1e2 at q⁰ to 5e8 at q⁴.
- `lasso_path_n3_xy_im` and `lasso_path_n4_xx`: support size along the path for both bases,
  with the reference sizes as lines. There are no KKT failures to mark. The T005 curves
  coincide with the first 31 points.

## 9. Methods paragraph for the midway report (facts with sources)

- **Labels.** The intraband correlator F^{VV}_ij[k, q] (manuscript Eqs. (3), (4), midpoint
  current) is a raw observable with two independent routes to its Taylor coefficients in q: a
  finite-q polynomial interpolation, and an exact Rayleigh–Schrödinger series. They agree to
  ≤ 2.5e−11 for orders ≤ 2 on H1–H6 (`label_checks.py`). Hermiticity, gauge invariance and
  the order-zero identity F_ij = v^V_i v^V_j hold to ≤ 9e−16.
- **Libraries.** Columns are generated by fixed rules from (energy factor) × (energy factor) ×
  (tangent geometric blocks up to order 6, including the new rank-5 forms ReQ5 and ImQ5). For
  q ∥ x there are 6–517 columns per target. A rank test on 34 development models removes exact
  linear relations, which leaves 6–390 kept columns (`library_rank.py`). The relations are the
  Λ̃ identity, the Λ antisymmetry, Leibniz relations for the rank-5 forms, and the two-band
  identities Ω_xy² = 4det[g] and X = 0. The libraries are frozen with a hash and a commit
  before any fit (`library_frozen.json`).
- **Learning.** The collaborator's unchanged sparse pipeline (LASSO path plus OLS refit,
  acceptance < 1e−8 per validation model) identifies the orders q⁰–q². At q³ and q⁴ the
  libraries are ill-conditioned (full-OLS condition numbers 4e4 to 5e8, Figure 1). There the
  default solver settings fail the KKT check, and relaxed settings converge but the path never
  isolates the exact support (§8.4). Those orders therefore use full OLS with the
  collaborator's `regress` plus one pruning pass (scaled weight < 1e−8 of the maximum).
- **Coefficients.** All identified coefficients are fractions with denominators 2^a·3^b ≤ 768,
  to ≤ 5.7e−11 (`results/formulas.md`). Δ^r control libraries put ≤ 1e−7 relative weight on
  r ≠ 0, so energy homogeneity is rediscovered.
- **Validation protocol.**
  - Development: 34 models (22 S2 + 12 general two-band), split by Hamiltonian into 20
    training and 14 validation models.
  - Fresh held-out: 6 general two-band models (two small-gap, C = ±1), generated and committed
    before evaluation and evaluated once at N = 256.
  - Held-out errors: ≤ 2.4e−14 (orders q⁰–q²), ≤ 3.6e−14 (q³), ≤ 5.7e−11 (q⁴), the last at
    the numerical floor set by conditioning (`fit_n<n>.json`).
  - The assembled q² coefficient of the intraband Hall integrand matches the exact Laurent
    coefficient pointwise to ≤ 7.5e−13 (`assemble.py`). Its closed form is a total ∂_x
    derivative (§8.3).
