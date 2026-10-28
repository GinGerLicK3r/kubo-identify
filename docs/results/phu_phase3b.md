# Phase 3b results: the pair-resolved interband correlator and conductivity integrand to the order-q¹ term

*Branch `feature/phu-phase3`, 2026-10-28. Exploratory work in the user's lane, not a ticket. macOS 15.2 (arm64),
Python 3.12.7, NumPy 2.5.4, mpmath 1.3.0. Code written with Claude Code (Opus 5.5) under the user's direction;
disclose as AI-tool use per the course rules. Notation: `docs/notes/CONVENTIONS.md` v10 and Appendix N of the Phase 3
specification. The torsion is 𝒯 (`\mathscr{T}`) throughout. Companion report (T1–T4, label checks):
`docs/results/phu_phase3b_connection.md`.*

**Blind rule.** Manuscript Eqs. (13), (15), (18) and (24) (including its q-linear part), the user's multiband hand
expansions, and Kozii et al., PRL 126, 156602 (2021), Supplemental Material Section I.C were not looked at,
reconstructed or used. Every result below comes from the labels of manuscript Eq. (23) and rule-generated libraries.

**Sources.** Scripts are in `studies/phu/interband/`. Abbreviations used only in this list:
- [G] `fit_words.py` → `results/fit_words.json`
- [Z] `library_freeze.py` → `library_frozen.json`, SHA-256 `d6c3fdf8…a5bd` (commit bec985d)
- [H] `fit_named.py` → `results/fit_named.json` and `formula_frozen.json`, SHA-256 `ff3f8670…edc8` (commit 7153a3b)
- [U] `universality.py` → `results/universality.json`
- [O] `heldout_eval.py` → `results/heldout.json` (commit aa9aed0)
- [J] `j_check.py` → `results/j_check.json`
- [W] `written_forms.py` → `results/written_forms.json`
- [T3], [T4] as in the companion report

**Label.** The (ν, γ) summand of manuscript Eq. (23) at fixed k, including its prefactor −i (e = ħ = 1):

  Y^{νγ}_{ij}[k, q] = −i (F^{νγ}_{ij}[k, q]/(ε^ν[k] − ε^γ[k + q])² − F^{νγ}_{ji}[k, −q]/(ε^ν[k] − ε^γ[k − q])²)
                    = Y^{νγ}_{ij} + Y^{νγ}_{ij,h} q^h + Y^{νγ}_{ij,hk} q^h q^k + …,

so that σ_ij[q] = (1/S) Σ_k Σ_{ν occ} Σ_{γ unocc} Y^{νγ}_{ij}[k, q].
- The order-q⁰ term is real and antisymmetric in ij.
- The order-q¹ term is purely imaginary and symmetric in ij. The results below are for Im[Y^{νγ}_{ij,h}].
- The order-q² term is real. It is stored for Phase 4 and not fitted.

## 1. The general result (n ≥ 4; it also holds for n = 3 and n = 2, Section 2)

Band sums are written out with their exclusions. Einstein summation applies to momentum indices only.
"+ (i ↔ j)" adds the same term with i and j exchanged. The triple is Tr[e^{νγ}_x e^{γμ}_y e^{μν}_z] =
A^{νγ}_x A^{γμ}_y A^{μν}_z (code name `triple`, no physical name).

### 1.1 Order-q⁰ term

  **Y^{νγ}_{ij} = −Ω^{νγ}_{ij}**,  and after the band sum  **Σ_{ν∈occ} Σ_{γ∉occ} Y^{νγ}_{ij} = −Σ_{ν∈occ} Ω^ν_{ij}**.

- The fit [H] has one term in each case, coefficient −1. The written forms reproduce the labels to ≤ 1.4e−15 for
  n = 2–5 [W].
- **The band sum** follows from I10: Σ_{γ≠ν} Ω^{νγ} = Ω^ν, and Ω^{ν′ν} = −Ω^{νν′} cancels the occupied pairs.
- **Classification.** Two-state and intrinsic; the band sum depends on the occupied bands only. The unoccupied-split
  test changes it by ≤ 4e−15 ([S] of the companion report).

### 1.2 Order-q¹ term, pair-resolved

  **Im[Y^{νγ}_{ij,h}]**
  = ∂_h g^{νγ}_{ij}
  + [(v^ν_i + v^γ_i) g^{νγ}_{hj} + (v^ν_j + v^γ_j) g^{νγ}_{hi} − 2(v^ν_h + v^γ_h) g^{νγ}_{ij}] / (ε^γ − ε^ν)
  + Re[𝒯^{νγ}_{i,jh} + 𝒯^{νγ}_{j,ih}]
  + Σ_{μ≠ν,γ} ((ε^μ − ε^ν)/(ε^γ − ε^ν)) Re[−i (Tr[e^{νγ}_i e^{γμ}_h e^{μν}_j] − Tr[e^{νγ}_i e^{γμ}_j e^{μν}_h]) + (i ↔ j)]
  + Re[Tr[P^ν ∂_iP^γ ∂_hP^γ ∂_jP^ν] + (i ↔ j)].

- **Status.** Exact: the written form matches the labels to ≤ 9.2e−16 for n = 2–5 [W]. The fitted columns are
  9 terms with integer coefficients ([H], `order q^1 pair inv_w2`).
- **The third-band term.** The Σ_{μ≠ν,γ} term is the energy-weighted third-band resolution (I11) of
  Re[𝒯^{γν}_{i,hj} + 𝒯^{γν}_{j,hi}]: each μ contributes its I11 term with weight (ε^μ − ε^ν)/(ε^γ − ε^ν).
- **Compact form of the torsion terms.** With unit weight, the third-band sum is Re[𝒯^{γν}_{i,hj}] =
  −Re[𝒯^{νγ}_{i,jh}] (I11, I2, antisymmetry in the last two indices). So the third and fourth lines together equal

    −Σ_{μ≠ν,γ} ((ε^γ − ε^μ)/(ε^γ − ε^ν)) Re[−i (Tr[e^{νγ}_i e^{γμ}_h e^{μν}_j] − Tr[e^{νγ}_i e^{γμ}_j e^{μν}_h]) + (i ↔ j)],

  checked to ≤ 9.3e−16 [W]. Both forms are given, as M4 asks. The first uses the named torsion 𝒯^{νγ}; the second is
  shorter.
- **The last line is not an invariant.** Re[Tr[P^ν ∂_iP^γ ∂_hP^γ ∂_jP^ν]] is the second word of C^{γν}_{i,hj}. By B.3.5
  it equals the unit-weight third-band sum Σ_{μ≠ν,γ} Im[Tr[e^{νγ}_i e^{γμ}_h e^{μν}_j]] (≤ 5e−14 [W]).
  - The pair-resolved order-q¹ term therefore **needs exactly one real function beyond the named invariants**
    ([T3]: residual 3e−2 without it, rank + 1, in span with it). The trace above supplies it.
  - **Alternative, with no enumerated third band:** a velocity-inserted word, ([H], `order q^1 pair inv_H`, 9
    terms). The term 2 Re[Tr[P^ν ∂_iP^γ P^γ ∂_hH ∂_jP^ν P^ν]]/(ε^γ − ε^ν) replaces the last line, and the
    coefficient of v^γ_h g^{νγ}_{ij}/(ε^γ − ε^ν) changes from −2 to −4. Not an invariant either.
- **The totally antisymmetric part of Re[𝒯]** (your named column) cannot enter any order-q¹ label. The label is
  symmetric in ij, and a totally antisymmetric tensor vanishes under ij symmetrization: its columns are ≤ 3.5e−18
  after symmetrization ([Z]; `library_freeze.py` log).
- **Energy dependence.** The third band enters only through ε^μ, linearly, as the ratio (ε^μ − ε^ν)/(ε^γ − ε^ν)
  (equivalently (ε^γ − ε^μ)/(ε^γ − ε^ν)), and through its projector. There are no third-band velocities and no
  powers of 1/(ε^γ − ε^ν) beyond the first.

### 1.3 Order-q¹ term, band-summed (the conductivity integrand)

  **Σ_{ν∈occ} Σ_{γ∉occ} Im[Y^{νγ}_{ij,h}]**
  = Σ_{ν∈occ} Σ_{γ∉occ} { ∂_h g^{νγ}_{ij}
      + [(v^ν_i + v^γ_i) g^{νγ}_{hj} + (v^ν_j + v^γ_j) g^{νγ}_{hi} − 2(v^ν_h + v^γ_h) g^{νγ}_{ij}] / (ε^γ − ε^ν)
      + Re[𝒯^{νγ}_{i,jh} + 𝒯^{νγ}_{j,ih}]
      + Σ_{μ≠ν,γ} ((ε^μ − ε^ν)/(ε^γ − ε^ν)) Re[−i (Tr[e^{νγ}_i e^{γμ}_h e^{μν}_j] − Tr[e^{νγ}_i e^{γμ}_j e^{μν}_h]) + (i ↔ j)] }
  + Σ_{ν<ν′∈occ} Re[𝒯^{νν′}_{i,jh} + 𝒯^{νν′}_{j,ih}].

- **Status.** Exact: ≤ 9.0e−16 for n = 2–5 and every M5 occupation pattern, including non-adjacent ones [W].
  - The fit with the main library (oriented inv) has 9 terms with integer coefficients, residual 8.3e−16 and
    validation residual 1.3e−15 ([H], `order q^1 summed oriented inv`).
  - The fitted columns use Re[Ξ^{νγ}], Re[Q^ν] and Re[Ξ^{νν′}]. The form above follows from them with I6 and the
    sum rule Σ_{ν∈occ} Σ_{γ∉occ} g^{νγ} = −Σ_ν g^ν − 2Σ_{ν<ν′} g^{νν′}.
- **What the band sum does.** It turns the non-invariant last line of 1.2 into the occupied-pair real torsion:

    Σ_{ν∈occ} Σ_{γ∉occ} Re[Tr[P^ν ∂_iP^γ ∂_hP^γ ∂_jP^ν] + (i ↔ j)] = Σ_{ν<ν′∈occ} Re[𝒯^{νν′}_{i,jh} + 𝒯^{νν′}_{j,ih}]

  (≤ 1.4e−14 [W], n = 3, 4, 5, every pattern). This is an identity of the same type as the partition identity I8. Here
  the doubled band is the unoccupied γ, the index placement differs, and the right side is the torsion of occupied
  pairs.
  - So **the band-summed integrand is invariant-expressible** with two-state invariants of the pairs (ν, γ), the
    energy-weighted third-band resolution of the torsion, and the torsion of occupied pairs.
  - It obeys your orientation rule: an unoccupied band appears only as the γ of an (occupied ν, unoccupied γ) pair.
    The third-band sum is internal to that pair and not split by occupation. No tensor carries two unoccupied
    labels.
- **The unrestricted library returns the same 9 terms.** The orientation costs nothing ([H],
  `order q^1 summed unrestricted inv` and `… all`).
- **Computational form of the third-band term, without an enumerated third band (I9; not an invariant).** For each
  pair,

    Σ_{μ≠ν,γ} (ε^μ − ε^ν) Re[−i (Tr[e^{νγ}_i e^{γμ}_h e^{μν}_j] − Tr[e^{νγ}_i e^{γμ}_j e^{μν}_h])]
    = Im[−i Tr[P^ν ∂_iP^γ P^γ ∂_hP^γ (𝕀 − P^ν − P^γ) ∂_jH] + i Tr[P^ν ∂_iP^γ P^γ ∂_jP^γ (𝕀 − P^ν − P^γ) ∂_hH]],

  divided by ε^γ − ε^ν in the formula above (band-summed, checked to ≤ 1.7e−14 [J]).
- **Intrinsic and extrinsic.**
  - The first two lines (g^{νγ}, its derivative and the velocities) are intrinsic.
  - The torsion lines are extrinsic: Re[𝒯] is not intrinsic for n ≥ 3 ([T4]).
  - Written this way, the integrand splits into an explicit intrinsic part and a torsion part. Whether this split is
    canonical, i.e. whether no combination of the torsion lines is intrinsic, was not tested (companion report, T4).

## 2. Reductions

**n = 3** (one third band μ for each pair) [U], [W].
- The general formulas hold unchanged: ≤ 1.6e−15 [U], [W].
- **Per pair:** the last line of 1.2 is the single triple Σ_{μ≠ν,γ} Im[Tr[e^{νγ}_i e^{γμ}_h e^{μν}_j] + (i ↔ j)] with one term,
  a three-state invariant. So for n = 3 the pair-resolved order-q¹ term **is** invariant-expressible.
- **The M5 n = 3 test** [U]. The order-q¹ term can be written with two-state invariants, the single third band's
  triple and the energy ratios (ε^μ − ε^ν)/(ε^γ − ε^ν), (ε^γ − ε^μ)/(ε^γ − ε^ν), **without any velocity insertion**:
  - per pair: in span, residual 4.6e−15;
  - band-summed: in span, residual 6.0e−15.

  It **cannot** be written with two-state invariants alone, without the triple: residual 4.6e−3 per pair, 9.9e−3
  band-summed.
- **Band-summed, n = 3:**
  - with one occupied band, the occupied-pair torsion is absent;
  - with two occupied bands, it is Re[𝒯^{νν′}_{i,jh} + 𝒯^{νν′}_{j,ih}] of the single occupied pair.

**n = 2** (no third band; 𝒯 = 0; g^{νγ} = −g^ν and Ω^{νγ} = Ω^ν by I7 and I10) [U], [W]:

  Y^{νγ}_{ij} = −Ω^ν_{ij},
  Im[Y^{νγ}_{ij,h}] = −∂_h g^ν_{ij} − [(v^ν_i + v^γ_i) g^ν_{hj} + (v^ν_j + v^γ_j) g^ν_{hi} − 2(v^ν_h + v^γ_h) g^ν_{ij}] / (ε^γ − ε^ν),

checked to ≤ 6.9e−16 [W]. Everything that survives is intrinsic.
- Both torsion lines vanish, because 𝒯 = 0 for n = 2 (I3).
- The non-invariant last line vanishes: with no third band it is an empty sum.
- What remains is the quantum metric of the valence band, its derivative and the band velocities.

## 3. Notable points
- **The order-q⁰ term per pair is just −Ω^{νγ}.** The band-summed static Hall response is −Σ_ν Ω^ν, a known result,
  here with the sign and factor of this label definition.
- **The one non-invariant direction cancels in the conductivity.** The pair-resolved order-q¹ integrand needs one
  non-invariant real function (the second word of C^{γν}). In the band sum over occupied ν and unoccupied γ, that
  function becomes the real torsion of occupied pairs.
- **What the order-q¹ term depends on.** It contains the metric of pairs, the real torsion of pairs, the third-band
  torsion resolution weighted by energy ratios, and occupied-pair torsion. It contains no Berry curvature, no Ξ, no
  T^{νγ} and no single-state skewness once written this way. Ξ appears in the fitted columns only through I6.
- **Unoccupied-band dependence** ([J], unoccupied-split test with the occupied bands kept).
  - The two occupied-band terms of the fitted form, Σ_ν Re[Q^ν] and Σ_{ν<ν′} Re[Ξ^{νν′}], are unchanged
    (≤ 3e−14).
  - Every term that carries γ changes: the velocity–metric terms through ε^γ and v^γ, Σ Re[Ξ^{νγ}] through its
    torsion part, and the three-state term by O(1).
  - So the order-q¹ conductivity integrand depends on the individual unoccupied bands, but only through
    (occupied ν, unoccupied γ) pair objects.

## 4. Methods
- **Labels (Task F).** Exact multivariate series from per-band jets. Independent 40-digit literal route ≤ 1.2e−14,
  gauge ≤ 1.1e−15 (companion report, Section 3).
- **Word level (Task G)** [G]: library of Appendix B.4 by rule; development n = 4 and 5, 2D and 3D, 80 random
  blocks per model.
  - Order q⁰: 80 columns, 76 identically zero. The fit has 3 two-state words with coefficients 2, 4, 2 (over
    (ε^γ − ε^ν)², with energies ε^ν, ε^γ). Residual 3.4e−15, validation 3.4e−15.
  - Order q¹: 480 columns (192 two-state, 240 three-state, 48 four-state), 407 identically zero, basis 32. The fit has
    **18 words: 14 two-state, 4 three-state, 0 four-state**, coefficients ±2 and ±4. Residual 3.9e−15, validation 3.1e−15.
  - The three-state words are third-band sums with energy ε^μ at one current vertex and ∂_i∂_hP^μ or ∂_jP^μ, i.e.
    a third band at exactly one vertex, as B.4 predicts.
- **Named level (Task H).**
  - **Library** (`geometry/band_library.py`, `named_library.py`): rule-generated per Appendix R and M5, with
    Re[𝒯] split into its totally antisymmetric part and the rest (your named column). 238 distinct columns at order
    q¹, 14 at order q⁰.
  - **Rank test and freeze** [Z]: basis by the M4 preference order, frozen and committed before any fit.

    | Library | Order q⁰ | Order q¹ |
    |---|---|---|
    | per pair: inv / inv_w2 / inv_H | 11 / 11 / 11 | 171 / 175 / 175 |
    | band-summed: oriented inv / unrestricted inv / unrestricted all | 10 / 13 / 13 | 134 / 184 / 186 |

  - **Fit:** least squares with one pruning pass (Phase 2b learner); fractions; disjoint validation rows; data n = 4
    and 5, 2D and 3D.
  - **Result:** at order q¹ the main library leaves residual 1.2e−2 per pair, the finding above. With w2 the per-pair
    fit is exact (9 terms); band-summed with the oriented inv library it is exact (9 terms).
  - **LASSO,** run once (`discover_formula`, unchanged, Phase 2a/2b options) on the band-summed order-q¹ fit: it
    selects 93 columns, contains the 9-term support, validation 5.2e−15. As in Phase 2, it does not isolate the
    exact support.
- **Universality (Task I)** [U]: on n = 5, one coefficient per third band (numbered by energy). Every
  per-third-band coefficient equals the tied one to ≤ 3.2e−14, for the pair-resolved and the band-summed order-q¹
  formulas.
- **Held-out (Task I)** [O]: run once, after the freeze (formula committed in 7153a3b). Every frozen formula on every
  model:

  | Set | Models | Worst relative error |
  |---|---|---|
  | PHU_H1–H10 | n = 3, 4; 2D and 3D; four small-gap | 2.4e−15 |
  | PHU_G1–G6 | n = 4, 5; 2D and 3D; normal, Chern, small gap | 2.0e−15 |

- **Band-summed check (Task J)** [J], insulators: the lowest n_occ = 1 … n − 1 bands occupied, every development
  model, fit grids 2D N = 24, 3D N = 8.
  - The pair-resolved formulas summed over (ν, γ), and the band-summed formula, agree with the summed exact labels to
    ≤ 3.2e−13 of max |label| pointwise. The largest values are on small-gap models.
  - Independent route through the literal finite-q full summand of B.1: ≤ 6.5e−14 at order q⁰ and ≤ 4.2e−10 at order
    q¹ (interpolation-limited).
  - **C2 tests on the fitted terms** after all band sums (development n = 4, 5, every M5 pattern; relative change of
    each band-summed term of the fitted form):

    | Term ([H], band-summed oriented inv) | Unoccupied split (occupied bands kept) | S4 (only P_occ kept) |
    |---|---|---|
    | v × g^{νγ}/(ε^γ − ε^ν) terms | 1.0 (through ε^γ, v^γ) | 1.0 |
    | Σ Re[Ξ^{νγ}] (= ½∂_hg^{νγ} + torsion, symmetrized) | 4.0e−3 | 6.2e−3 |
    | three-state term (both w1-weighted triple sums) | 2.8 | 3.6 |
    | Σ_{ν∈occ} Re[Q^ν] | 2.1e−14 | 26 |
    | Σ_{ν<ν′∈occ} Re[Ξ^{νν′}] | 3.0e−14 | 36 |

  - **The three-state term does not reduce** to two-state or single-state quantities after the band sums. It lies
    outside the span of every band-summed two-state and single-state column of the frozen library: rank 128 → 129,
    residual 0.66.
  - **It equals its computational form without an enumerated third band** (I9, velocity insertion) to 1.7e−14.
  - **Only the occupied-band terms survive S1–S4 unchanged,** and only under the unoccupied split. Under S4 (only
    P_occ kept) everything changes, because the occupied bands themselves change.
- **Checks:** all user tests pass, `python -m qgeom verify` passes, `scripts/check_core.py` 26/28 with the two known
  golden-test failures.
- **New files for the collaborator's review:** `src/qgeom/geometry/multistate_invariants.py`,
  `src/qgeom/geometry/band_library.py`, `src/qgeom/observables/interband_kernel.py`, `tests/test_phu_interband.py`.
  No existing shared file was edited.
- **Cached labels** (orders q⁰, q¹, q² of every development model, for Phase 4): `studies/phu/interband/cache/`,
  not committed. Hashes are in `results/labels_manifest_development.json`; `store_labels.py development` regenerates
  them.
