# Phase 3b results: the pair-resolved interband correlator and conductivity integrand to the order-q¹ term

## Conventions v14 note (2026-11-05)

Two-state scope: the projector traces define Q^{αβ} and C^{αβ} for every pair, α = β included. The rank-one form −A^{βα}A^{αβ}, the covariant forms −A^{βα}∇A^{αβ}, band exchange and −Tr[e^{βα}e^{αβ}] hold only for α ≠ β (conventions Section 3); read that restriction into every such statement here.

Every pair (ν, γ) here has distinct bands, and every third-band sum excludes the pair.

Every number in this file is unchanged (`docs/results/phu_conventions_v14_migration.md`). The text below is left as written.

*Branch `feature/phu-phase3`, 2026-10-28. Exploratory work in the user's lane, not a ticket. macOS 15.2 (arm64),
Python 3.12.7, NumPy 2.5.4, mpmath 1.3.0. Code written with Claude Code (Opus 5.5) under the user's direction;
disclose as AI-tool use per the course rules. Notation: `docs/notes/CONVENTIONS.md` v10 and Appendix N of the Phase 3
specification; building blocks per conventions v11. The torsion is 𝒯 (`\mathscr{T}`) throughout. Companion report (T1–T4, label checks):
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
- [D] `decomposed_forms.py` → `results/decomposed_forms.json` (decomposed forms against the frozen formula; development rows only)
- [T4c] `t4_complete.py` → `results/t4_complete.json` (T4 completion: labels per (n, d) against L1–L3, canonical split)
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

Every expression below is symmetrized in ij like the label, written as ½[ … + (i ↔ j)] or with explicit "+ (i ↔ j)".

**As fitted** (the invariants of the frozen library, composites included; [H], `order q^1 pair inv_w2`, 9 terms,
integer coefficients, residual 9.3e−16, validation 1.2e−15):

  Im[Y^{νγ}_{ij,h}] = ½[ −∂_h g^{νγ}_{ij}
    + 2(v^ν_i + v^γ_i) g^{νγ}_{hj}/(ε^γ − ε^ν) − 2(v^ν_h + v^γ_h) g^{νγ}_{ij}/(ε^γ − ε^ν)
    + 4 Re[Ξ^{νγ}_{i,hj}]
    + (2/(ε^γ − ε^ν)) Σ_{μ≠ν,γ} ( (ε^μ − ε^ν)(2 Im[Tr[e^{νγ}_i e^{γμ}_h e^{μν}_j]] − Im[Tr[e^{νγ}_i e^{γμ}_j e^{μν}_h]])
                                 + (ε^γ − ε^μ) Im[Tr[e^{νγ}_i e^{γμ}_h e^{μν}_j]] )
    + (i ↔ j) ].

**Decomposed** (conventions v11 building blocks: Γ, g, velocities, the torsion, and the three-state I11 terms; the
direct substitution Re[Ξ^{νγ}_{i,hj}] = Γ^{νγ}_{i,hj} − ½Re[𝒯^{νγ}_{h,ji} + 𝒯^{νγ}_{j,hi}] (I5) reproduces the frozen formula
to ≤ 1.4e−15, and after I6, I11 and I2 it simplifies to)

  **Im[Y^{νγ}_{ij,h}]**
  = Γ^{νγ}_{i,jh} + Γ^{νγ}_{j,ih}
  + [(v^ν_i + v^γ_i) g^{νγ}_{hj} + (v^ν_j + v^γ_j) g^{νγ}_{hi} − 2(v^ν_h + v^γ_h) g^{νγ}_{ij}] / (ε^γ − ε^ν)
  + Re[𝒯^{νγ}_{i,jh} + 𝒯^{νγ}_{j,ih}]
  + Σ_{μ≠ν,γ} ((ε^μ − ε^ν)/(ε^γ − ε^ν)) Re[−i (Tr[e^{νγ}_i e^{γμ}_h e^{μν}_j] − Tr[e^{νγ}_i e^{γμ}_j e^{μν}_h]) + (i ↔ j)]
  + Re[Tr[P^ν ∂_iP^γ ∂_hP^γ ∂_jP^ν] + (i ↔ j)].

- **Status.** Agrees with the frozen formula to ≤ 1.7e−15 on the development rows, n = 2–5 ([D]), and with the labels
  to ≤ 9.2e−16 ([W]). Γ^{νγ}_{i,jh} + Γ^{νγ}_{j,ih} = ∂_h g^{νγ}_{ij}.
- **With the contorsion** instead of the torsion (I12): the third line is −Re[𝒦^{νγ}_{h,ij} + 𝒦^{νγ}_{h,ji}] (≤ 1.7e−15
  against the frozen formula, [D]).
- **The third-band term** is the energy-weighted third-band resolution (I11) of Re[𝒯^{γν}_{i,hj} + 𝒯^{γν}_{j,hi}]:
  each μ contributes its I11 term with weight (ε^μ − ε^ν)/(ε^γ − ε^ν). Each such term is a three-state invariant.
- **Compact alternative for the two torsion lines.** With unit weight the third-band sum is Re[𝒯^{γν}_{i,hj}] =
  −Re[𝒯^{νγ}_{i,jh}] (I11, I2), so the third and fourth lines together equal
  −Σ_{μ≠ν,γ} ((ε^γ − ε^μ)/(ε^γ − ε^ν)) Re[−i (Tr[e^{νγ}_i e^{γμ}_h e^{μν}_j] − Tr[e^{νγ}_i e^{γμ}_j e^{μν}_h]) + (i ↔ j)]
  (≤ 9.3e−16 against the labels, [W]).
- **This (ν, γ) summand is expressible in invariants for every n** (your correction of 2026-10-28): two-state
  invariants plus third-band sums of three-state invariants. By B.3.5 the last line equals the unit-weight third-band
  sum Σ_{μ≠ν,γ} Im[Tr[e^{νγ}_i e^{γμ}_h e^{μν}_j] + (i ↔ j)] (≤ 5e−14, [W]), a combination of three-state invariants; it is
  used in that form. Written as the trace Re[Tr[P^ν ∂_iP^γ ∂_hP^γ ∂_jP^ν] + (i ↔ j)] (the second trace in the definition
  of C^{γν}_{i,hj}) it is not a building block and is not named (conventions v11).
- **It is not expressible with two-state invariants plus energy-weighted three-state terms alone.** The unit-weight sum
  carries exactly one independent real function beyond them ([T3]: residual 3e−2 without it, rank + 1 with it). A
  velocity-inserted trace can supply the same independent real function ([H], `order q^1 pair inv_H`); it is not an
  invariant.
- **The totally antisymmetric part of Re[𝒯]** cannot enter any order-q¹ label: the label is symmetric in ij, and a
  totally antisymmetric tensor vanishes under ij symmetrization (its columns are ≤ 3.5e−18 after symmetrization; [Z]).
- **Energy dependence.** The third band enters only through ε^μ, linearly, as (ε^μ − ε^ν)/(ε^γ − ε^ν), and through its
  projector. There are no third-band velocities and no powers of 1/(ε^γ − ε^ν) beyond the first.

### 1.3 Order-q¹ term, band-summed (the conductivity integrand)

**As fitted** ([H], `order q^1 summed oriented inv`, the main library: 9 terms, integer coefficients, residual
8.3e−16, validation 1.3e−15; the unrestricted libraries return the same 9 terms):

  Σ_{ν∈occ} Σ_{γ∉occ} Im[Y^{νγ}_{ij,h}] = ½[ Σ_{ν∈occ} Σ_{γ∉occ} { 2(v^ν_i + v^γ_i) g^{νγ}_{hj}/(ε^γ − ε^ν) − 2(v^ν_h + v^γ_h) g^{νγ}_{ij}/(ε^γ − ε^ν)
      + 4 Re[Ξ^{νγ}_{i,hj}]
      + (2/(ε^γ − ε^ν)) Σ_{μ≠ν,γ} (ε^μ − ε^ν)(Im[Tr[e^{νγ}_i e^{γμ}_h e^{μν}_j]] − Im[Tr[e^{νγ}_i e^{γμ}_j e^{μν}_h]]) }
    + 2 Σ_{ν∈occ} Re[Q^ν_{i,jh}] + 4 Σ_{ν<ν′∈occ} Re[Ξ^{νν′}_{i,jh}]
    + (i ↔ j) ].

**Decomposed** (Re[Q^ν] = Γ^ν, I5 for Re[Ξ]; direct substitution ≤ 1.7e−15 against the frozen formula, [D]; with I6
and the sum rule Σ_{ν∈occ} Σ_{γ∉occ} g^{νγ} = −Σ_ν g^ν − 2Σ_{ν<ν′} g^{νν′} it simplifies to)

  **Σ_{ν∈occ} Σ_{γ∉occ} Im[Y^{νγ}_{ij,h}]**
  = Σ_{ν∈occ} Σ_{γ∉occ} { Γ^{νγ}_{i,jh} + Γ^{νγ}_{j,ih}
      + [(v^ν_i + v^γ_i) g^{νγ}_{hj} + (v^ν_j + v^γ_j) g^{νγ}_{hi} − 2(v^ν_h + v^γ_h) g^{νγ}_{ij}] / (ε^γ − ε^ν)
      + Re[𝒯^{νγ}_{i,jh} + 𝒯^{νγ}_{j,ih}]
      + Σ_{μ≠ν,γ} ((ε^μ − ε^ν)/(ε^γ − ε^ν)) Re[−i (Tr[e^{νγ}_i e^{γμ}_h e^{μν}_j] − Tr[e^{νγ}_i e^{γμ}_j e^{μν}_h]) + (i ↔ j)] }
  + Σ_{ν<ν′∈occ} Re[𝒯^{νν′}_{i,jh} + 𝒯^{νν′}_{j,ih}].

- **Status.** ≤ 1.7e−15 against the frozen formula ([D]) and ≤ 9.0e−16 against the labels ([W]), n = 2–5, every M5
  occupation pattern including non-adjacent ones. With the contorsion: replace each Re[𝒯_{i,jh} + 𝒯_{j,ih}] by
  −Re[𝒦_{h,ij} + 𝒦_{h,ji}] (≤ 1.7e−15, [D]).
- **The unit-weight piece becomes the torsion of occupied pairs.** The last line of 1.2 becomes, after the band sum,
  the real torsion of occupied pairs, so no unit-weight three-state term remains:

    Σ_{ν∈occ} Σ_{γ∉occ} Re[Tr[P^ν ∂_iP^γ ∂_hP^γ ∂_jP^ν] + (i ↔ j)] = Σ_{ν<ν′∈occ} Re[𝒯^{νν′}_{i,jh} + 𝒯^{νν′}_{j,ih}]

  (≤ 1.4e−14 [W], n = 3, 4, 5, every pattern). This is an identity of the same type as the partition identity I8; here
  the doubled band is the unoccupied γ, the index placement differs, and the right side is the torsion of occupied pairs.
- **Orientation rule.** An unoccupied band appears only as the γ of an (occupied ν, unoccupied γ) pair; the third-band
  sum is internal to that pair and not split by occupation; no tensor carries two unoccupied labels.
- **Computational form of the third-band term, without an enumerated third band (I9; not an invariant).** For each pair,

    Σ_{μ≠ν,γ} (ε^μ − ε^ν) Re[−i (Tr[e^{νγ}_i e^{γμ}_h e^{μν}_j] − Tr[e^{νγ}_i e^{γμ}_j e^{μν}_h])]
    = Im[−i Tr[P^ν ∂_iP^γ P^γ ∂_hP^γ (𝕀 − P^ν − P^γ) ∂_jH] + i Tr[P^ν ∂_iP^γ P^γ ∂_jP^γ (𝕀 − P^ν − P^γ) ∂_hH]],

  divided by ε^γ − ε^ν in the formula above (band-summed, ≤ 1.7e−14 [J]).
- **Intrinsic and extrinsic split** (decomposed blocks):
  - intrinsic: Γ^{νγ}_{i,jh} + Γ^{νγ}_{j,ih} and the velocity–metric terms;
  - extrinsic: the three torsion lines (the real torsion of the pair, its energy-weighted third-band resolution, the
    real torsion of occupied pairs). Re[𝒯] is not intrinsic for n ≥ 3 ([T4]).
  - **This split is canonical** in the decomposed blocks: for every n ≥ 3 data set (2D and 3D), the intrinsic span
    (energy factors × g, Ω, Γ and their derivatives, plus inverse-metric contractions) meets the span of the decomposed
    extrinsic blocks (𝒯, T^{νγ}, the three-state terms) only in 0 ([T4c]). In the composite blocks of the fitted form it is
    not canonical: Ξ and Im[Q] contain intrinsic pieces (I5, I12), and the spans meet in 12–16 dimensions.
  - The same split holds for the (ν, γ) summand of 1.2, whose last line (n ≥ 4) is neither intrinsic nor an invariant.

## 2. Reductions

**n = 3** (one third band μ for each pair) [U], [W].
- The general formulas hold unchanged: ≤ 1.6e−15 [U], [W].
- **Per pair:** the last line of 1.2 equals Σ_{μ≠ν,γ} Im[Tr[e^{νγ}_i e^{γμ}_h e^{μν}_j] + (i ↔ j)] (B.3.5), which for n = 3 has
  one term: a single three-state invariant. So for n = 3 the (ν, γ) summand **is** invariant-expressible:

    Im[Y^{νγ}_{ij,h}] = Γ^{νγ}_{i,jh} + Γ^{νγ}_{j,ih} + [velocity–metric terms of 1.2]
      − ((ε^γ − ε^μ)/(ε^γ − ε^ν)) Re[−i (Tr[e^{νγ}_i e^{γμ}_h e^{μν}_j] − Tr[e^{νγ}_i e^{γμ}_j e^{μν}_h]) + (i ↔ j)]
      + Im[Tr[e^{νγ}_i e^{γμ}_h e^{μν}_j] + Tr[e^{νγ}_j e^{γμ}_h e^{μν}_i]],

  with μ the third band (the compact torsion form of 1.2; checked as part of [W], ≤ 8.6e−16 for n = 3).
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
  Im[Y^{νγ}_{ij,h}] = −Γ^ν_{i,jh} − Γ^ν_{j,ih} − [(v^ν_i + v^γ_i) g^ν_{hj} + (v^ν_j + v^γ_j) g^ν_{hi} − 2(v^ν_h + v^γ_h) g^ν_{ij}] / (ε^γ − ε^ν),

checked to ≤ 6.9e−16 [W]. Everything that survives is intrinsic.
- Both torsion lines vanish, because 𝒯 = 0 for n = 2 (I3).
- The unit-weight third-band line vanishes: with no third band it is an empty sum.
- What remains is the quantum metric of the valence band, its Christoffel symbols and the band velocities.
- Decomposed into intrinsic and extrinsic: all intrinsic (for n = 2 the whole of C^{αβ} is intrinsic, T4).

## 3. Notable points
- **The order-q⁰ term per pair is just −Ω^{νγ}.** The band-summed static Hall response is −Σ_ν Ω^ν, a known result,
  here with the sign and factor of this label definition.
- **The unit-weight third-band sum turns into occupied-pair torsion.** Every (ν, γ) order-q¹ summand is expressible in
  invariants: two-state invariants plus third-band sums of three-state invariants, among them one unit-weight sum (one
  independent real function beyond two-state invariants plus energy-weighted three-state terms). In the band sum over
  occupied ν and unoccupied γ that unit-weight piece becomes the real torsion of occupied pairs.
- **What the order-q¹ term depends on.** In decomposed blocks: Γ and g of pairs with velocities, the real torsion of
  pairs, its third-band resolution weighted by energy ratios, and occupied-pair real torsion. No Berry curvature, no Γ̃,
  no skewness tensor (T^{νγ}, T^ν) appears. Ξ and Re[Q] appear in the fitted form only through their real parts,
  which are Γ plus torsion (I5).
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
