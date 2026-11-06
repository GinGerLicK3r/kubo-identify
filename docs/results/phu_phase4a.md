# Phase 4a: the fourth-order multi-state geometry and the order-q² label at the trace level

## Conventions v14 note (2026-11-05)

In this file Λ_{a,ijk} (comma; code `Lambda`) means Re[Q_{a,ijk}] and Λ̃_{a,ijk} (code `Lambda_tilde`) means −2Im[Q_{a,ijk}]. Both names are retired in v14. The translation is Re[Q_{a,ijk}] = Λ_aijk + ¾(∂_(i ∂_j g_k)a − ∂_a ∂_(i g_jk)) and −2Im[Q_{a,ijk}] = −2(2∂_(a T_ijk) − ∂_a T_ijk + ¼∂_(i ∂_j Ω_k)a − 3g_(ij Ω_k)a), where Λ_aijk = Re[Q_(a,ijk)] is the kurtosis tensor (no comma).

Two-state scope: the projector traces define Q^{αβ} and C^{αβ} for every pair, α = β included. The rank-one form −A^{βα}A^{αβ}, the covariant forms −A^{βα}∇A^{αβ}, band exchange and −Tr[e^{βα}e^{αβ}] hold only for α ≠ β (conventions Section 3); read that restriction into every such statement here.

J1–J8 hold for distinct bands. Re[Q^ν_{a,ijk}] and Im[Q^ν_{a,ijk}] in the n = 2 limits are the full parts; they are not columns in new results. The span of layer L0 is unchanged by the renaming (tested in `tests/test_phu_v14.py`).

Every number in this file is unchanged (`docs/results/phu_conventions_v14_migration.md`). The text below is left as written.

*Branch `feature/phu-phase4`, 2026-10-29. Exploratory work in the user's lane, not a ticket. macOS 15.2 (arm64), Python
3.12.7, NumPy 2.5.4, mpmath 1.3.0. Code written with Claude Code (Opus 5.5) under the user's direction; disclose as AI-tool
use per the course rules. Notation: `docs/notes/CONVENTIONS.md` v12 (commit e14dc46) and Appendix N of the Phase 4a
specification. Checkpoints 2 and 3: `docs/results/phu_phase4a_checkpoint.md` (Task A tables, the I0–I12 re-check, the
census tables in full).*

**Blind rule.** Manuscript Eq. (24) (every part of it) and the equation following (23), the user's multiband hand
expansions, Kozii et al., PRL 126, 156602 (2021), Supplemental Material Section I.C, and manuscript Eqs. (13), (15), (18)
were not looked at, reconstructed or used. Tasks A–F use no label. Task G uses the labels of Phase 3b's response formula
(B.1) only. No named-form fit of the order-q² term was made (that is Phase 4b).

**Sources.** Every script is in `studies/phu/fourth_order/` and writes to `results/` there. Each number below carries a
tag [x]; §8 maps the tags to script → output file → commit.

## 0. Summary

1. **The fourth-order loops.** J3 and J4 (the two-point loop at second order) add 6 + 6 independent real functions in 3D
   (6 + 3 in 2D) beyond derivatives of the lower-order invariants, and these are the same functions for both. J6 (the
   three-point loop at first order) adds 46 + 46 (3D) beyond ∂(triple) and products. J7 (the four-point loop) adds
   69 + 69 (3D), none of them derivatives or products. Every identity of B.3 holds (worst 9.0e−15) [A, B].
2. **Census.** Every fourth-order trace (up to 5 factors) is spanned by named columns at layer L2 at the latest, for every
   group, n = 4, 5, 6, 2D and 3D. The inverse-metric layer L3 and the normal-frame layer L4 are not needed [C].
3. **The 2 leftover three-state functions of Phase 3a** are spanned at layer L1, by two placements of the J6 trace,
   with exact coefficients (−2, 4) and (4, −2) [C].
4. **The four-point projector invariant** first appears at fourth order. Each coefficient is a sum of two J7 traces [C].
5. **Normal-frame columns.** 74 of the 118 rule-generated columns survive. All 74 reduce frame-free to invariants
   (residual ≤ 1.1e−11), and every one needs the inverse metric. They add nothing to the census [D].
6. **Identities.** 2,311 exact linear relations among the named fourth-order columns (3D n = 6), all with rational
   coefficients and none of a new kind. There is no fourth-order analogue of the sum rule I7 without band sums.
   202 partition-type identities hold for every split of the bands (3D, n = 5 and 6) [E].
7. **Intrinsic or extrinsic.** For n ≥ 3, no fourth-order loop part is intrinsic, and J6, J7 and the band-summed loops
   are not even reached when the single-state extrinsic forms are added [F].
8. **The order-q² label.** An exact trace-level formula with 79 terms (49 two-state, 27 three-state, 3 four-state),
   residual 2.6e−15. It is universal (one coefficient per weight pattern, 1.3e−12), passes the band-summed check
   (≤ 5.8e−14) and the single held-out evaluation (PHU_V1–V9: ≤ 1.6e−14 pair-resolved, ≤ 2.1e−14 band-summed). Its
   count-4 traces need layer L2 (two-, three-state) and L1 (four-state). Every part changes when the unoccupied subspace
   is split differently [G].
9. **Proposed named basis (3D n = 5).** An irreducible spanning set for the label's count-4 traces: 147 two-state
   columns (∂∂Q^{νγ}, ∂C^{νγ}, J3/J4, band sums of J6, ∂(triple) and a double band sum of J7), 153 three-state (∂(triple),
   J6, fourth-band sums of J7), 5 four-state (J7). Four objects need names from the user (§7) [H].
10. **Process.** Two runs stalled for hours on 2026-10-29 because of a sizing error by Claude Code. This is recorded in
   §9 with proposed guardrails for future phase prompts.

---

## 1. The fourth-order geometry (Task B)

**Objects** (conventions v12, Section 3b; code `src/qgeom/geometry/dipole_loops.py`):
- the two-point loop at second order: Tr[e^{βα}_i ∂_a∂_b e^{αβ}_j] (J3, the covariant form
  A^{βα}_i ∇_b∇_aA^{αβ}_j plus (Q^α_{ba} + Q^β_{ab}) Q^{αβ}_ij) and Tr[∂_a e^{βα}_i ∂_b e^{αβ}_j] (J4);
- the three-point loop at first order: Tr[e^{αβ}_a e^{βλ}_i ∂_b e^{λα}_k] (J6) and its two other placements;
- the four-point loop: Tr[e^{αβ}_a e^{βλ}_i e^{λμ}_k e^{μα}_l] (J7). For distinct bands it equals the 5-factor trace
  Tr[P^α ∂_aP^β ∂_iP^λ ∂_kP^μ ∂_lP^α] (≤ 3.4e−15) [A].

**Independent real functions per loop** [B]. All components and band choices of one data set. Each entry is Re / Im.
"Beyond ∂" means beyond the derivatives of the lower-order invariants of the same bands (∂∂Q^{αβ}, ∂C^{αβ}, ∂(triple)).
"Beyond other loops" means beyond those plus products, band sums and the other loop traces.

| Loop | rank | beyond ∂ | beyond products | beyond band sums | beyond other loops |
|---|---|---|---|---|---|
| J3, 3D n = 4, 5, 6 | 12 / 12 | 6 / 6 | 6 / 6 | 6 / 6 | 0 / 0 |
| J4, 3D n = 4, 5, 6 | 11 / 12 | 6 / 6 | 6 / 6 | 6 / 6 | 0 / 0 |
| J6, 3D n = 4 | 69 / 69 | 46 / 46 | 46 / 46 | 46 / 46 | 37 / 40 |
| J6, 3D n = 5, 6 | 69 / 69 | 46 / 46 | 46 / 46 | 46 / 46 | 46 / 46 |
| J7, 3D n = 4 | 69 / 69 | 69 / 69 | 69 / 69 | 69 / 69 | 2 / 3 |
| J7, 3D n = 5 | 69 / 69 | 69 / 69 | 69 / 69 | 69 / 69 | 57 / 51 |
| J7, 3D n = 6 | 69 / 69 | 69 / 69 | 69 / 69 | 69 / 69 | 69 / 69 |
| J3, 2D n = 4, 5, 6 | 9 / 9 | 6 / 3 | 6 / 3 | 6 / 3 | 0 / 0 |
| J4, 2D n = 4, 5, 6 | 8 / 6 | 6 / 3 | 6 / 3 | 6 / 3 | 0 / 0 |
| J6, 2D n = 4 | 42 / 42 | 28 / 28 | 28 / 28 | 28 / 28 | 28 / 22 |
| J6, 2D n = 5, 6 | 42 / 42 | 28 / 28 | 28 / 28 | 28 / 28 | 28 / 28 |
| J7, 2D n = 4 / 5 / 6 | 42 / 42 | 42 / 42 | 42 / 42 | 42 / 42 | 2 / 3, 30 / 42, 42 / 42 |

Reading:
- **J3 and J4 carry the same new functions.** The "beyond other loops" column is 0 for both: once J4 is in, J3 adds
  nothing, and the converse. This is the Leibniz rule ∂_a of the J2 trace = J3 + J4 placements, read at fourth order.
  So one of the two suffices as a column.
- **J6 is new** beyond ∂(triple) for every n. For n = 4 a few of its functions are spanned by the J7 traces, because with
  no band outside the quadruple J7 is a single-term band sum of three-state traces.
- **J7 is entirely new** (no part is a derivative or a product). Most of it is spanned by lower loops at n = 4 (no fifth
  band), part of it at n = 5, and none of it at n = 6. The n-dependence is the same effect as in the census (§2).
- **Parts.** Each loop is also split into parts of definite symmetry (J3: symmetric in ab, then symmetric and
  antisymmetric in ij and under (i, j) ↔ (a, b); J4: the Hermitian-form structure in (a, i) ↔ (b, j); J6, J7: the
  cyclic structure and the S₄ isotypic parts [4], [3,1], [2,2], [2,1,1], [1⁴]). The rank of every part, every data set,
  is in `results/forms_parts_<d>D_n<n>.json`. Parts that vanish are reported as rank 0 (tested relative to the tensor's
  largest column norm, 1e−11).
- **J4 Hermitian check.** Re[J4] is symmetric and Im[J4] antisymmetric under (a, i) ↔ (b, j), to roundoff [B].

**Algebraic (nonlinear) identities** [B]. These hold to ≤ 5.1e−15 on every data set. As the specification asks, the
objects are kept as new columns in the census, because a quotient of products is not a polynomial in lower invariants.
- N1: ∇_aA^{γν}_i ∇_bA^{νγ}_j Q^{νγ}_{kc} = −C^{νγ}_{k,bj} (C^{νγ}_{c,ai})*;
- N2: A^{γν}_i ∇_b∇_aA^{νγ}_j Q^{νγ}_{kc} = A^{γν}_k ∇_b∇_aA^{νγ}_j Q^{νγ}_{ic};
- N3: Tr[e^{νγ}_a e^{γμ}_i ∂_j e^{μν}_k] (Tr[e^{νγ}_b e^{γμ}_c e^{μν}_d])* = −Q^{γν}_{ab} Q^{μγ}_{ic} (C^{νμ}_{d,jk})*;
- N4: Tr[e^{νγ}_a e^{γμ}_i e^{μλ}_j e^{λν}_k] (Tr[e^{νγ}_b e^{γμ}_c e^{μν}_d])* = Q^{γν}_{ab} Q^{μγ}_{ic} Tr[e^{μλ}_j e^{λν}_k e^{νμ}_d].

**The n = 2 limit** (two bands ν, γ; PHU_T1–T4 in 2D and two 3D models; exact fractions, residual ≤ 1.3e−15) [B]:
- Re[Tr[e^{γν}_i ∂_a∂_j e^{νγ}_k]] = Re[Q^ν_{i,ajk}] + 2 Re[Q^ν_{ai}] Re[Q^ν_{jk}] − 2 Im[Q^ν_{ai}] Im[Q^ν_{jk}];
- Im[Tr[e^{γν}_i ∂_a∂_j e^{νγ}_k]] = −¼ Im[Q^ν_{a,ijk}] − ¾ Im[Q^ν_{i,ajk}] − ¼ Im[∂_aQ^ν_{i,jk}] + ¼ Im[∂_iQ^ν_{a,jk}]
  + 2 Re[Q^ν_{ai}] Im[Q^ν_{jk}];
- Re[Tr[∂_a e^{γν}_i ∂_j e^{νγ}_k]] = Re[∂_aQ^ν_{i,jk}] − Re[Q^ν_{i,ajk}] − 2 Re[Q^ν_{ai}] Re[Q^ν_{jk}]
  + 2 Im[Q^ν_{ai}] Im[Q^ν_{jk}];
- Im[Tr[∂_a e^{γν}_i ∂_j e^{νγ}_k]] = ¼ Im[Q^ν_{a,ijk}] + ¾ Im[Q^ν_{i,ajk}] − ¾ Im[∂_aQ^ν_{i,jk}] − ¼ Im[∂_iQ^ν_{a,jk}]
  − 2 Re[Q^ν_{ai}] Im[Q^ν_{jk}].

So for two bands the two-point loop at second order is the quantum curvature, its derivatives and products of
quantum geometric tensors, with nothing new.

## 2. The census by state content (Task C)

**Counted** (checkpoint 3 gives the full definitions): traces Tr[∂^{I₁}P^{b₁} ⋯ ∂^{I_m}P^{b_m}] with m ≤ 5 factors and
total derivative count 4; bands from the group plus summed bands outside it; real and imaginary parts as separate
columns. The baseline B of a group is the lower groups plus products of second-order invariants. Layers L0 (derivatives
and products of named invariants through third order), L1 (+ J3, J4, J6, J7), L2 (+ unit-weight band sums).

Each entry: new independent real functions / remaining after L0, L1, L2 / rank added by lower-order products [C].

| Group | 2D n = 4 | 2D n = 5 (all 30 ordered splits) | 2D n = 6 | 3D n = 4 | 3D n = 5 | 3D n = 6 |
|---|---|---|---|---|---|---|
| single-state | 75 / 61, 61, **0** / +8 | 75 / 61, 61, **0** / +8 | 75 / 61, 61, **0** / +8 | 102 / 88, 88, **0** / +11 | 102 / 88, 88, **0** / +11 | 102 / 88, 88, **0** / +11 |
| two-state | 99 / 76, 67, **0** / +48 | 124 / 101, 92, **0** / +48 | 124 / 101, 92, **0** / +48 | 138 / 103, 91, **0** / +75 | 178 / 143, 131, **0** / +75 | 178 / 143, 131, **0** / +75 |
| three-state | 14 / 10, **0**, 0 / +11 | 102 / 74, 23, **0** / +84 | 138 / 110, 54, **0** / +84 | 17 / 10, **0**, 0 / +17 | 153 / 107, 26, **0** / +138 | 210 / 164, 72, **0** / +138 |
| four-state | 0 / — / +0 | 6* / 6, 1*, 1* / +2 | 49* / 49, 1*, 1* / +42 | 0 / — / +0 | 5 / 5, **0**, 0 / +2 | 81 / 81, **0**, 0 / +69 |

**Bold**: the first layer at which nothing remains. \*: one numerically borderline direction in the 2D four-state groups
(kept/dropped singular values 2e−9 / 5e−10). It is reported both as remaining and as "named outside the trace span",
which is impossible because J7 is itself a 5-factor trace, so it is an artifact: the counts are 5 and 48 to within one.

- **Layer L2 spans everything**, so L3 and L4 are not needed for any group. The single- and two-state groups need band
  sums of loops over the other bands (the fourth-order analogue of single-band content hidden in Σ_{σ≠ν} sums). The
  three-state group needs the unit-weight fourth-band sums of J7 for n ≥ 5. The four-state group is spanned by J7 alone.
- **The counts grow with n** in the three- and four-state groups between n = 5 and n = 6, so the n = 6 numbers are lower
  bounds for general n. "L2 spans everything" holds for every n tested.
- **2D against 3D.** The 2D counts are lower (three-index antisymmetrization vanishes in 2D). Per group at n = 6: 27, 54,
  72, 32 fewer.

**The 2 leftover three-state functions of Phase 3a (B.5)** [C, leftover]. `leftover.py` reproduces the Phase 3a setting
exactly (3D n = 5, PHU_F3, F4, grid N = 5, at most 4 factors): span ranks 1017 / 1155 / 1201 / 1303, then +2 from the
three-point expansion (singular values 0.078, 0.075, then 2.5e−13). They are spanned at layer L1 by two placements of
the J6 trace, modulo the Phase 3a span S_old (exact fractions, residual ≤ 6.1e−14):
- Im[Tr[∂_a∂_iP^ν ∂_j∂_kP^γ P^μ]] ≡ −2 Re[Tr[e^{νγ}_a e^{γμ}_i ∂_j e^{μν}_k]] + 4 Re[Tr[e^{νγ}_a e^{γμ}_j ∂_i e^{μν}_k]];
- Im[Tr[∂_a∂_jP^ν ∂_i∂_kP^γ P^μ]] ≡ 4 Re[Tr[e^{νγ}_a e^{γμ}_i ∂_j e^{μν}_k]] − 2 Re[Tr[e^{νγ}_a e^{γμ}_j ∂_i e^{μν}_k]].

The Phase 3a guess (four-state band sums) is not needed: the two functions are three-state loop content.

**The four-point projector invariant** [C, leftover part 2]. For distinct ν, γ, μ, λ, the Taylor expansion of
Tr[P^ν[k + x] P^γ[k + y] P^μ[k + z] P^λ[k + w]] vanishes through the order-three terms: the RMS sizes of the orders
zero to three are ≤ 2.5e−15 relative to the order-four term. **The first nonvanishing order is four.** All 360 nonzero
order-four coefficients are sums of two J7 traces with coefficients ±1 (residual ≤ 4.9e−15), for example
Re[Tr[∂_a∂_iP^ν ∂_jP^γ ∂_kP^μ P^λ]] = −Re[Tr[e^{νγ}_a e^{γμ}_j e^{μλ}_k e^{λν}_i]] − Re[Tr[e^{νγ}_i e^{γμ}_j e^{μλ}_k e^{λν}_a]].

## 3. Normal-frame contractions (Task D)

**Rule** (the user's decision, 2026-10-28): Σ_{a′} X^{μa′} Re[Tr[N^μ_{a′} Y]] and the same with Im, with X^{μa′} ∈
{K^{μa′}_{ik}, Ω̃^μ_{ha′}}, Y an open chain of one to three dipole operators with derivatives on the links, total
derivative count 3 or 4. Band patterns are canonical (μ = ν, the other bands named in order of first appearance).

**Counts** [D]: 59 patterns, 118 columns (Re and Im). **44 vanish identically** (rms ≤ 1.7e−18 against a typical size
5e−3). The band pattern alone does not decide which: of the 44, 18 have μ outside the chain of Y, and 26 have μ in the
chain. Of the 74 survivors, 14 have μ outside the chain. So the vanishing comes from cancellations inside the
contraction, not only from band selection.

**Survivors by content and type**: two-state 28 (8 with K, 20 with Ω̃), three-state 38 (6 with K, 32 with Ω̃),
four-state 8 (Ω̃). Counts 3 and 4 both occur.

**Check against an explicit normal frame** (geometry/normal_bundle.normal_frame, as in Phase 1b), every pattern, both
parts, at the points with cond(g^μ) < 1e4 [D]:

| | 2D n = 3 | 2D n = 4 | 2D n = 5 (all 30 ordered splits) | 3D n = 3 | 3D n = 4 | 3D n = 5 |
|---|---|---|---|---|---|---|
| worst relative difference | 8.8e−15 | 8.2e−15 | 7.4e−15 | 9.6e−14 | 1.0e−13 | 3.7e−14 |
| smallest eigenvalue of g^μ on the points used | 5.2e−5 | 6.1e−4 | 1.5e−3 | 7.2e−6 | 2.7e−4 | 3.4e−4 |
| fraction of points excluded (cond ≥ 1e4) | 0 | 0 | 0 | 0.26 % | 0 | 0 |

(Smallest eigenvalues: `g_metric_eigs.py` → `results/normal_frame_metric.json`, over every band and grid point of the
same models.)

**Reduction.** With P = P^μ, the B.4 lemma gives column = 2 [ ½Tr[X_off Z] − (g^μ)^{bc} ½Tr[∂_bP X_op] ½Tr[∂_cP Z] ].
- The polynomial part ½Tr[X_off Z] and the vector ½Tr[∂_cP Z] were fitted on invariant libraries of the group
  (single-state forms, two- and three-state invariants, loops, products, unit-weight band sums).
- **Every one of the 74 reduces exactly**: worst rational residual 1.1e−11 for the polynomial part, 8.6e−12 for the
  vector part (four-state patterns; the others ≤ 6.4e−13).
- **Every one needs the inverse metric** (flagged): the vector part is never identically zero.
- Short examples (exact fractions):
  - Σ_{a′} K^{νa′}_{ai} Re[Tr[N^ν_{a′} e^{νγ}_j]]: polynomial part −½ Im[∂_aQ^{νγ}_{ij}] + ½ Im[C^{νγ}_{i,aj}]
    − ½ Σ_{σ∉{ν,γ}} Re[Tr[e^{νγ}_j e^{γσ}_a e^{σν}_i]]; vector part ½ Im[Q^{νγ}_{jc}].
- For the larger libraries, a representation has up to about 1000 terms, because the library is far from independent
  (§4). The term count therefore does not measure complexity, and no readable form is given for those. Every
  representation is stored in `results/normal_frame.json`.
- **Content after reduction**: as listed above (two-, three-, four-state). **New functions in the census (layer L4):
  none**, because L2 already spans every group.

## 4. The identity catalogue (Task E)

**Verification.** J1–J8 and the two-point expansion hold (worst 9.0e−15; the 90-digit identities J5, J8 ≤ 1.8e−39) [A].
I0–I12 hold on the n = 6 models (worst 1.0e−14, I8) [E-verify]. Details in the checkpoint.

**Search: exact linear relations among the named fourth-order columns** (L0, L1, L2 and products; 3D n = 6; stable
pivots in the order band sums, loops, derivatives, products) [E-cat]. All relations have exact rational coefficients
(worst residual 1.1e−12); none failed the rational reconstruction:

| Group | columns | independent | relations | index symmetry, band exchange | Leibniz | products | sum rules | other |
|---|---|---|---|---|---|---|---|---|
| single-state | 1136 | 113 | 1023 | 83 | 30 | 14 | 896 | 0 |
| two-state | 1320 | 253 | 1067 | 279 | 139 | 60 | 589 | 0 |
| three-state | 1200 | 348 | 852 | 506 | 106 | 24 | 216 | 0 |
| four-state | 576 | 207 | 369 | 345 | 12 | 12 | 0 | 0 |

- **No relation of a new kind.** Every relation is index symmetry or band exchange, the Leibniz rule (∂C = J3 + J4
  type, ∂(triple) = sum of three J6 placements), products, or a relation involving a band sum. The sum-rule rows are
  mostly band sums of products related to each other.
- **2D-only relations** (2D nullity minus 3D nullity): 30, 81, 126, 81 for the four groups.
- **Small-n relations**: the 3D nullities for n = 4 and n = 5 equal those for n = 6 for these named columns, so no
  relation among them holds only for small n. (The small-n effects in §1 and §2 concern the trace span, not these
  columns.)
- Readable forms of every sum rule: `results/relations4.md` (1,701 lines).

**Sum rules tested explicitly** (3D n = 5; development models PHU_F3, F4, D6; grid N = 4) [E-sums]. ✱ = the
library contains the band-summed target itself, so the "0" is automatic and only the row above it carries information.

| Sum rule | compared against | functions left over | residual |
|---|---|---|---|
| SR1 Σ_{β≠α} of the J3, J4 traces | single-state fourth-order forms of α (Q^α_{a,ijk}, ∂Q^α, ∂∂Q^α, products) | **35** | 0.12 |
| | ✱ the same plus the census L2 of one band | 0 | 5.1e−15 |
| SR2 Σ_{λ∉{α,β}} of J6, λ in each position | two-state forms of the pair, no band sums | **94** | 0.81 |
| | ✱ the same plus band-summed loops | 0 | 9.2e−15 |
| SR3 Σ_{μ∉{λ,α}} J7, antisymmetric in (k, l) | J6, ∂(triple), products of the three bands | **0** | 1.4e−14 |
| SR3, symmetric in (k, l) | ✱ three-state forms with band sums | 0 | 1.2e−12 |
| SR4 Σ_{σ∉{λ,α}} (ε^σ − ε^ν) J7 | energy differences of the group × invariants of the group | **46** | 0.37 |
| | + the velocity-inserted traces below | 0 | 8.1e−15 |

- **SR1 and SR2: there is no fourth-order analogue of I7** that removes the band sum. Σ_{β≠α} of the J3 and J4 traces
  carries 35 independent real functions that are not single-state forms of α. Σ_λ of J6 carries 94 that are not
  two-state forms of the pair. The band sums are genuinely new columns, consistent with the census (L2 is needed).
- **SR3 antisymmetric part = J8**: exactly ½ Im[J6_{a,i,j,k}] − ½ Im[J6_{a,i,k,j}] (rational residual 1.5e−15).
- **SR3 symmetric part.** The ✱ test is automatic. The evidence that it is new is the census: the three-state group at
  n = 5 keeps 26 functions after L1, and only the fourth-band sums of J7 close them (§2).
- **SR4, energy weight.** With the split (ε^σ − ε^λ) + (ε^λ − ε^ν), the second piece is a constant times the
  unit-weight sum. The first is the computational form (an identity, holds to 2.2e−15; **not an invariant**, it has one
  velocity insertion ∂H):
  Σ_{σ∉{λ,α}} (ε^σ − ε^λ) Tr[e^{αβ}_a e^{βλ}_i e^{λσ}_k e^{σα}_l] = −Tr[e^{αβ}_a e^{βλ}_i P^λ ∂_kH (𝕀 − P^λ − P^α) ∂_lP^α P^α].
  The energy-weighted sum does **not** reduce to energy differences of the group times invariants (46 functions left).
  It does reduce once the velocity-inserted traces are allowed.
- **3D n = 6** (PHU_S6, the only 3D n = 6 development model without a small gap): the same picture, with the same counts
  as n = 5: SR1 leaves 35 (residual 0.063), SR2 leaves 94 (0.82), SR3 antisymmetric reduces to J6 (1.4e−14), SR4 leaves 46
  (0.38) and closes with the velocity-inserted traces (7.9e−15); the computational form holds to 2.1e−15. The
  three-state library has 1,446 independent columns of 8,568. So the counts do not change from n = 5 to n = 6.
- **2D n = 6** (06:32–07:29): the same structure with lower counts, as expected in 2D: SR1 leaves 23 (residual 0.083), SR2
  leaves 64 (0.72), SR3 antisymmetric reduces to J6 (5.0e−15), SR4 leaves 28 (0.19) and closes with the velocity-inserted
  traces (4.9e−15); the computational form holds to 2.2e−15. Three-state library: 987 independent columns of 8,568.

**Partition-type identities** [E-part]. For every split of all bands into 𝒜 and ℬ (non-adjacent splits included), cross
sums Σ_{α∈𝒜} Σ_{β∈ℬ} X^{αβ} of two-state fourth-order traces and invariants (internal third-band sums kept whole),
with one coefficient per X for all splits, compared with within-group sums (Σ over 𝒜 and over ℬ of single-, two-,
three- and four-state named forms).

| | cross columns | cross rank | within rank | identities (intersection) | worst rational residual |
|---|---|---|---|---|---|
| 3D n = 5 (all 30 ordered splits) | 8022 | 208 | 359 | **202** | 1.7e−13 |
| 3D n = 6 (all 62 ordered splits) | 8022 | 208 | 359 | **202** | 2.4e−13 |
| 2D n = 5 (all 30 ordered splits) | 8022 | 148 | 260 | **142** | 1.1e−13 |

- 202 of the 208 independent cross sums reduce to within-group invariants for every split, the same number for n = 5
  and n = 6. So **6 independent real functions of the fourth-order cross sums (3D) are not partition-reducible.**
- 188 of the 202 have a loop or a 5-factor trace on the cross side, and 14 involve only products of Q, C.
- Example (3D, exact): Σ_{α∈𝒜} Σ_{β∈ℬ} Σ_{σ∉{α,β}} Im[Tr[P^β ∂_a∂_iP^σ ∂_jP^α ∂_kP^σ]] equals a combination of
  within-group sums, among them Σ_{α∈𝒜} of products Re[Q^α] Im[Q^α], Σ_{α∈𝒜} Σ_{σ∉{α}} products of Q^{ασ} with Q^{ασ}
  and with Q^σ, the band-summed J4 trace Σ_{α∈𝒜} Σ_{σ∉{α}} Im[Tr[∂_a e^{σα}_i ∂_k e^{ασ}_j]] and double band sums of J6
  (full form in `results/identities4_partition.json`).
- The internal band sums Σ_{σ∉{α}} on the within side run over all other bands, as the user's rule allows (internal
  sums are never split by occupation).

## 5. Intrinsic versus extrinsic (Task F)

**Libraries** (conventions Section 3): L1 = ∂∂g^{αβ}, ∂∂Ω^{αβ}; L2 = L1 + products of second-order intrinsic forms +
inverse-metric contractions of Γ, Γ̃ (including the Christoffel symbols of the second kind); L3 = L2 + single-state
extrinsic forms (T^λ, Σ_{a′}Ω̃^λK^λ, Σ_{a′}K^λK^λ, Λ^λ, Λ̃^λ) and the third-order two-state extrinsic candidates times
one-derivative intrinsic forms.

**Controls** [F]: each entry is functions left over against L1 / L2 / L3 (residual against L2).

| Control | 2D n = 3, 4, 5 | 3D n = 3, 4, 5 | n = 2 |
|---|---|---|---|
| Gauss combination Σ_{a′}(K^{λa′}_{ac}K^{λa′}_{bd} − K^{λa′}_{ad}K^{λa′}_{bc}) | 2 / **0** / 0 (≤ 7.2e−15) | 2 / **0** / 0 (≤ 2.6e−14) | identically zero |
| Σ_{a′}K^{λa′}_{ai}K^{λa′}_{jk} (must not be in L2) | 3 / **1** / 0 (0.55–0.69) | 3 / **1** / 0 (0.68–0.86) | identically zero |

Both controls pass for n ≥ 3. For n = 2 both quantities vanish identically, so the control is empty (the residuals
printed for n = 2 are normalized roundoff).

**Targets**: functions left over against L1 / L2 / L3 (residual against L3).

| Target | 2D n = 3 | 2D n = 4, 5 | 3D n = 3 | 3D n = 4, 5 |
|---|---|---|---|---|
| J3 | 18 / 18 / **7** (0.10) | 18 / 18 / **9** (0.03–0.04) | 24 / 24 / **7** (0.05) | 24 / 24 / **12** (0.07–0.08) |
| J4 | 14 / 12 / **7** (0.10) | 14 / 14 / **9** (0.06–0.10) | 23 / 18 / **7** (0.06) | 23 / 23 / **12** (0.09–0.10) |
| Σ_σ J6 over a third band | 84 / 54 / 44 (0.67) | 126 / 110 / 100 (0.46–0.66) | 126 / 69 / 50 (0.66) | 195 / 161 / 142 (0.73–0.76) |
| J6 | 78 / 54 / 30 (0.64) | 84 / 84 / 84 (0.05–0.40) | 120 / 69 / 30 (0.62) | 138 / 138 / 138 (0.40–0.49) |
| Σ_μ J7 over a fourth band | — | 84 / 84 / 84 (0.09–0.47) | — | 138 / 138 / 138 (0.52–0.57) |
| J7 | — | 84 / 84 / 84 (0.14–0.59) | — | 138 / 138 / 138 (0.46–0.69) |

- **n = 2: J3 and J4 are in L3** (residual ≤ 4.7e−15), consistent with the n = 2 limit of §1: single-state extrinsic
  content (Λ, Λ̃) plus intrinsic forms.
- **n ≥ 3: no loop part is intrinsic.** J3 and J4 keep 7–12 functions beyond L3. J6, J7 and the band-summed loops are
  almost entirely outside L3. So the fourth-order multi-state geometry is extrinsic, and most of it is not reducible to
  single-state extrinsic content.
- **A canonical intrinsic/extrinsic split exists** only for J3, J4 at n = 2 (the part in L2 is the intrinsic part). For
  n ≥ 3, the part of each target inside L2 is a well-defined subspace, but the complement is not canonical.
- **Margin.** In the three- and four-state groups the L2 and L3 libraries reach about half the number of rows (for
  example rank 2598 of 5400 rows, 2D n = 4). The rank tests remain valid (rows > rank), but these rows are the tightest
  in the phase.
- **Not done:** the reduced Task D columns as Task F targets. Task D finished late, after the Task F runs. Because every
  Task D column reduces to loops and band sums that are themselves outside L3, they are expected to be outside L3 too,
  but this was not computed.

## 6. The order-q² label at the trace level (Task G)

**Re-validation** of the stored labels (25 development models, n = 4, 5, 6; 2D and 3D; normal, Chern, small gap) [G-lab]:
- stored hashes all match; the label is real (imaginary part ≤ 7.2e−16 of the absolute value) and antisymmetric in ij
  exactly;
- random-phase gauge change ≤ 1.1e−15;
- independent route (6 models; the literal summand of B.1 in 40 digits, second differences in q): ≤ 5.3e−15 for the
  orders zero, one and two in q;
- exact series against finite q, directional and by components: normal gaps ≤ 6.7e−11 / 1.4e−10; Chern ≤ 1.0e−7 /
  1.5e−7; small gaps ≤ 1.5e−4 / 4.1e−4. The finite-q route is limited by finite differences, worst where the gap is
  small, as expected for the order-q² coefficient.

**Exact trace-level fit** [G-fit]. Library generated by rule (B.4 type at total derivative count 4; energy factors:
energies, differences, velocities, accelerations; powers of 1/(ε^γ − ε^ν) up to 4; third- and fourth-band weights with
one tied coefficient per weight pattern; energy degree zero): 2960 columns (1184 two-state, 1480 three-state, 296
four-state), 2230 identically zero, 730 live, independent basis 161.
- **79 terms survive**: 49 two-state, 27 three-state, 3 four-state, all with exact rational coefficients.
- **Every term carries exactly (ε^γ − ε^ν)^−2**; no higher power is needed.
- Residual 2.6e−15 (fit), 3.3e−15 (independent validation draw).
- The formula was frozen in commit a1217b6 (`g_formula_frozen.json`) before any held-out evaluation.
- By trace derivative count: two-state 15 / 20 / 14 terms with counts 2 / 3 / 4, three-state 0 / 14 / 13, four-state 3
  at count 4. The count-2 and count-3 traces multiply velocities or accelerations.

**Universality** [G-univ]. With separate coefficients per summed band (third bands numbered by energy), the coefficients
agree with the tied ones to 2.9e−13 (n = 5, 7 models, 90 columns) and 1.3e−12 (n = 6, 5 models, 120 columns).

**Band-summed insulator check** [G-bs]. The frozen formula summed over ν ∈ occupied, γ ∉ occupied against the summed
exact labels, every occupation pattern with 1 … 3 occupied bands (non-adjacent included), 25 models n = 4, 5, 6:
worst pointwise error / largest summed label = 5.8e−14.

**Held-out** [G-ho], evaluated once on PHU_V1–V9 (n = 4, 5, 6; 2D and 3D; normal, Chern, small gap): pair-resolved
relative error ≤ 1.6e−14, band-summed ≤ 2.1e−14. PHU_V1–V9 are now exposed.

**State-content census of the label** (pair-resolved; 3D n = 5; count-4 traces of the formula's terms, every placement
of the letters) [G-cen]:

| Group | label trace columns | new functions beyond B | remaining after L0 | after L1 | after L2 |
|---|---|---|---|---|---|
| two-state | 236 | 109 | 74 | 62 | **0** |
| three-state | 244 | 113 | 96 | 26 | **0** |
| four-state | 60 | 5 | 5 | **0** | 0 |

- The label's count-4 traces need the band-summed loops (L2) in the two- and three-state groups, and J7 (L1) in the
  four-state group. Inverse-metric and normal-frame columns (L3, L4) are not needed.
- The count-2 and count-3 traces (the terms with velocity or acceleration factors) are third- and second-order traces;
  Phase 3a showed that named forms and band sums span all of them.
- **Not done: the band-summed version of this census.** The specification asks for the census pair-resolved and
  band-summed; only the pair-resolved census was run. The band-summed label is a linear image of the pair-resolved one,
  so its needs are at most those above, but the counts were not computed.

**Unoccupied-split test** [G-split]. For each band-summed part (Σ_{ν∈occ} Σ_{γ∉occ} of the terms of one content),
H′ = Σ_{ν∈occ} ε^ν P^ν + P^u M P^u + E₀P^u keeps every occupied P^ν[k] and ε^ν[k] and changes how the unoccupied subspace
splits into bands. 17 development models (n = 4, 5, 6), every occupation pattern with 1 … 3 occupied bands, three draws
of M each. Relative change between H and H′:

| Part | two-state terms | three-state terms | four-state terms | whole label |
|---|---|---|---|---|
| relative change, min … max | 0.098 … 88 | 0.47 … 330 | 0.75 … 1200 | 0.15 … 1.4 |

**Every part changes, and so does the whole label.** So the order-q² band-summed label is not expressible with
occupied-band quantities alone. It needs the individual unoccupied bands, which by the orientation rule (conventions
Section 5) may enter only through the single unoccupied γ of each (ν, γ) pair. Phase 4b must check that the named fit
respects this; the large changes of the separate parts (up to 1200) show that the parts are individually far from
split-invariant, and only their sum is moderate.

## 7. Proposed named basis for Phase 4b

**What was computed** [H]. For each group, the count-4 traces of the frozen formula's terms (pair-resolved; every
placement of the letters) beyond B, and a spanning set of named columns chosen in the preference order of Phase 3b M4
extended by the loops:
1. B: lower groups (single-state forms; g^{αβ}, Ω^{αβ}, Q^{αβ} and their derivatives) and products of second-order
   invariants;
2. L0: derivatives of the third-order named invariants (∂∂Q^{νγ}, ∂C^{νγ}, which contain Ξ, 𝒯, T^{νγ}; ∂(triple));
3. L1: the fourth-order loop traces (J3, J4, J6, J7);
4. L2: unit-weight band sums of those;
5. inverse-metric and normal-frame columns (flagged) and velocity-inserted traces: never reached.

Method (`named_basis.py`): an independent subset of the candidates in this order; the candidates with a nonzero
coefficient in the least-squares representation of the label traces; then pruning from the least preferred end. The
result is **irreducible** (no column can be removed without losing the span), but not proven to be of smallest size, and
it depends on the order within a layer. This is a span test: no coefficients are reported.

**Result, 3D n = 5** (`results/named_basis_3D_n5.json`; readable list `results/named_basis_3D_n5.md`):

| Group | label rank beyond B | columns in the set | L0 | L1 | L2 | residual |
|---|---|---|---|---|---|---|
| two-state | 109 | 147 | 35: ∂∂Q^{νγ}, ∂C^{νγ} (Re, Im, placements) | 12: J3 or J4 traces | 100 | 9.8e−15 |
| three-state | 113 | 153 | 46: ∂(triple) | 81: J6 placements | 26: Σ_{σ∉{ν,γ,μ}} of J7 | 5.7e−12 |
| four-state | 5 | 5 | — | 5: J7 traces | — | 5.4e−10 |

The 100 two-state band-sum columns are: 48 of Σ_{σ∉{ν,γ}} of J6 traces, 30 of the double sum Σ_{σ,τ∉{ν,γ}} of J7 traces,
10 of Σ_{σ∉{ν,γ}} of ∂(triple), and 12 of Σ_{σ∉{ν,γ}} of ∂C, ∂∂Q and products sharing σ. For 3D n = 4 the two-state
set is 138 columns (35 / 12 / 91), the three-state set 17 (7 / 10 / 0), and the four-state label traces lie in B.

Reading and caveats:
- **The two-state set has more columns (147) than the label needs functions (109).** Every one is needed (pruning
  removed none): the named columns are not aligned with the label's directions, so a combination of them carries
  components the label does not use. A smaller set may exist with columns from other placements; Phase 4b's fit will
  decide what survives with nonzero coefficients.
- The four-state residual 5.4e−10 is the largest in the table. The census gap for this group is clean (5 functions,
  §2), so it is accepted, but Phase 4b should recheck it on n = 6.
- **The count-2 and count-3 traces** of the terms with velocity or acceleration factors use the Phase 3 basis (Q^{νγ},
  C^{νγ} parts, triples and their band sums). Phase 3a showed these span all third-order traces.
- **Band-sum orientation.** The sets contain sums Σ_{σ∉{ν,γ}} and, in the two-state group, the double sum
  Σ_{σ,τ∉{ν,γ}} of J7. These are internal band sums of the pair over all other bands, which the user's rule allows
  (internal sums are never split by occupation). The split test (§6) shows that the band-summed label needs the
  individual unoccupied bands. Phase 4b must check that this enters only through the γ of each pair, and the user
  should confirm that the double internal sum is acceptable.
- Only 3D n = 5 and n = 4 were run (24 and 11 minutes, peak 12.3 and 7.0 GB). n = 6 was not run; given the census, it
  may need more three-state band sums.

**Objects that need a name or symbol from the user** (written as traces; no names are proposed):
1. The triple (third order, still unnamed): Tr[e^{αβ}_a e^{βλ}_i e^{λα}_k].
2. The two-point loop at second order: Tr[e^{βα}_i ∂_a∂_b e^{αβ}_j]. Modulo derivatives of C^{αβ} it is the negative of
   Tr[∂_a e^{βα}_i ∂_b e^{αβ}_j], so one name may cover both.
3. The three-point loop at first order: Tr[e^{αβ}_a e^{βλ}_i ∂_b e^{λα}_k] (three placements of the derivative; their sum
   is ∂_b of the triple).
4. The four-point loop: Tr[e^{αβ}_a e^{βλ}_i e^{λμ}_k e^{μα}_l] = Tr[P^α ∂_aP^β ∂_iP^λ ∂_kP^μ ∂_lP^α] (distinct bands).
5. Whether the band-summed forms Σ_{σ∉{ν,γ}} of items 3 and 4 (and the double sum of item 4) get their own names, or are
   always written as explicit sums.

Not needed for the label at this order: inverse-metric contractions, normal-frame columns (Task D), velocity-inserted
traces.

## 8. Methods and sources

Commits on `feature/phu-phase4` (from 4483471): e14dc46 conventions v12; aa1815f models PHU_S1–S7; 42b8f15 held-out
PHU_V1–V9; 3bc721d Task A, E verification, checkpoint 2; 99bf190 study code; a1217b6 frozen order-q² formula; ae137fe
census, checkpoint 3, Task B, G universality and band-summed check; 806fff7 held-out, leftover, split, Task F; e4210bd
Task D, catalogue, partition, 3D n = 5 sum rules, label census, incident record; the commit of this report: the n = 6 sum
rules, the redone relation list and the named basis.

| Tag | Script (in `studies/phu/fourth_order/`) | Output (in `results/`) |
|---|---|---|
| [M] | `make_models.py` | `../development_4a.json`, `../heldout_4a.json` |
| [A] | `loops_checks.py` | `loops_checks.json` |
| [E-verify] | `e_verify.py` (runs `studies/phu/interband/t1_identities.py` unchanged) | `e_verify.json` |
| [B] | `forms_parts.py` | `forms_parts_<d>D_n<n>.json`, `forms_parts_n2.json` |
| [C] | `census.py` (machinery `census_tools.py`) | `census_<d>D_n<n>.json`, logs `log_census_*.txt` |
| [C, leftover] | `leftover.py` | `leftover.json` |
| [D] | `normal_frame.py`; `g_metric_eigs.py` | `normal_frame.json`; `normal_frame_metric.json` |
| [E-cat] | `catalogue4.py`, then `catalogue4.py readable` (stable pivots, 3D n = 6) | `catalogue4.json`, `relations4.md` |
| [E-sums] | `identities4.py sums D n` | `identities4_sums_<D>D_n<n>.json` |
| [E-part] | `identities4.py partition` | `identities4_partition.json` |
| [F] | `intrinsic.py` | `intrinsic_<d>D_n<n>.json` |
| [G-lab] | `g_labels.py` | `g_labels.json`, `labels_manifest_4a.json` (cache not committed) |
| [G-fit] | `label_library.py`, `g_fit.py fit` | `g_fit.json`, `../g_formula_frozen.json` |
| [G-univ] | `g_fit.py universality` | `g_universality.json` |
| [G-bs] | `g_fit.py bandsum` | `g_bandsum.json` |
| [G-ho] | `g_post.py heldout` | `g_heldout.json` |
| [G-cen] | `g_post.py census` | `g_census.json` |
| [G-split] | `g_post.py split` | `log_g_split_part1.txt` (12 models), `g_split_rest.json` (5 models) |
| [H] | `named_basis.py D n` | `named_basis_<D>D_n<n>.json` |

- **Rank tests** use tensor-identity rows (model × band assignment × letter assignment × grid point). Zero tests are
  relative to the largest column norm (1e−10); ranks by block SVD with order-respecting selection (tolerance 1e−9).
  Every reported gap is clean (kept ≥ 1e−5, dropped ≤ 3e−10) except where stated.
- **Exact fractions** by rational reconstruction (denominators ≤ 48, then ≤ 1000), accepted only when the rational
  coefficients reproduce the relation to 1e−10.
- **Inverse-metric columns** are used only where cond(g^μ) < 1e4 and are flagged.
- **Corrections made during the phase** (all before the reported runs unless stated): the census zero test (median →
  largest column norm); the label-census restriction to count-4 traces; the band-summed and held-out normalization
  (per model, not per component); a contraction cache keyed by a unique block token; the order-q² target helper; the
  relation-list reduction (redone after the first version gave non-rational rows); the sum-rule library reduction
  (§9).
- **Not done** (listed in their sections): the band-summed label census (§6); Task F on the reduced Task D columns (§5).
- **Checks** (2026-10-29): the user's tests `python -m unittest discover -s tests -p 'test_phu_*.py'`: 89 tests, all
  pass. `python -m qgeom verify`: PASS (H7 8.0065e−4, H8 1.0070e−3, unchanged). `python scripts/check_core.py`: 26/28; the 2
  failures are the expected macOS golden tests (`test_01_golden_behavior_preserved`, `test_04_q1_and_mits_end_to_end`).
- **Files for the collaborator's review**: `src/qgeom/geometry/dipole_loops.py`, `tests/test_phu_dipole_loops.py`. No
  existing shared file was edited (apart from the conventions copy, commit e14dc46).

## 9. Process incident and proposed compute guardrails

On 2026-10-29 two runs stalled for hours because of a sizing error by Claude Code. The full record is in
`docs/results/phu_phase4a_checkpoint.md`, section "Process incident". In short:
- The Task E sum-rule run held 19.2 GB and produced nothing for 3 h 34 min. It weighted all 8,568 columns of the
  three-state library (only 1,377–1,446 are independent) and tested about 17,300 columns on 25,600 rows. It was stopped
  and rewritten. The rewritten run printed its first result after about 2 minutes, and 3D n = 5 finished in about 70
  minutes.
- The Task D run was starved of memory and printed nothing for over 2 hours. It finished on its own at 05:02, after
  about 4 hours in total, against an estimate of 30–40 minutes given without checking.
- After the fix, the 3D n = 6 sum rules still took about 2 hours (04:34–06:32, about 12 GB at peak). That is above
  the 1-hour threshold of guardrail 8 below; it was not sized before launch.
- A third, smaller error of the same kind: the first readable relation list had non-rational rows from an unstable
  reduction. It was found when reading the output and redone in 3.5 minutes.

**Proposed guardrails for the next phase prompt** (copy as hard rules):
1. Size every run before launching it: the largest matrices (rows × columns), their memory, the cost of the largest rank
   test, and the predicted peak memory and run time, in the plan.
2. Keep the peak memory of all simultaneous runs below half of physical memory (32 GB here). Check free memory and swap
   before launching.
3. Reduce a library to an independent spanning subset before weighting or multiplying it. Size rows at 3–4 times the
   column count.
4. Run the smallest data set first, measure time and peak memory, and report the extrapolation.
5. Print after every test and at least every 10 minutes; write results per data set.
6. If a run is silent for 30 minutes or twice its estimate, check CPU, memory and swap at once, stop it if it is
   swapping or stalled, and tell the user in the same turn.
7. Answer status questions with measured facts (time of last output, memory, swap), never a guessed remaining time.
8. Get the user's OK for any run predicted above 1 hour or 16 GB, and stop any run that exceeds twice its approved
   estimate.
