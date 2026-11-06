# Phase 4b in conventions v14: the order-q² interband integrand

*Branch `feature/phu-phase4`, 2026-11-05. Exploratory work in the user's lane, not a ticket. Code and text written with Claude Code (Opus 5.5) under the user's direction; disclose as AI-tool use per the course rules. Notation: `docs/notes/CONVENTIONS.md` v14 and Appendix N of the Phase 4b specification. Companion files: `docs/results/phu_phase4b.md` (the frozen result under v13) and `docs/results/phu_conventions_v14_migration.md` (the whole migration).*

**What this file is.** An exact rewriting of the frozen Phase 4b result in v14, with no fit, no elimination and no rebuilt library or census. Rank-4 single-state terms are replaced by the v14 decomposition and equal columns are added. Scripts: `studies/phu/v14/m10_restate.py` → `studies/phu/v14/results/m10_reduced.json`.

**Blind rule.** Manuscript Eq. (24) (every part of it) and the equation following (23), the user's hand expansions, Kozii et al. Supplemental Material Section I.C, and manuscript Eqs. (13), (15), (18) were not looked at, reconstructed or used.

## 0. Summary

1. **The general result does not change.** Its 76 terms contain no rank-4 form (no Re or Im of Q_{a,ijk}, old Λ, old Λ̃, or 𝓡), so the rewrite stops there: every term and coefficient of `phu_phase4b.md` §1 stands. §2 below repeats it.
2. **No two-state form with α = β occurs**, in any column or term, and no band sum includes a pair's own band (§1).
3. **The n = 2 form changes in appearance (finding).** It held one rank-4 term, −(1/16) Λ̃^ν_{i,hjk}. In v14 columns that term cancels ∂_iT^ν_{hjk} exactly and brings in g^ν Ω^ν products. So the statements "all in the symplectic sector" and "no quantum metric appears" (`phu_phase4b.md` §0 item 8 and §2) were statements about the v13 columns: **in v14 columns the two-band form contains the quantum metric** (§3.2). No number changes; the form is 21 terms instead of 20.
4. **n = 3:** the form to use, the 65-term restriction of the general form, has no rank-4 term and is unchanged. The longer forms from elimination on n = 3 data do contain Λ̃ and are restated in the stored file (§3.1).
5. **ML methods:** see §4; no count is recomputed.

## 1. Audit of Phase 4b

| Question | Answer | Evidence |
|---|---|---|
| Library columns with Re[Q_{a,ijk}], Im[Q_{a,ijk}], old Λ, old Λ̃ | The Task C and Task D lists hold old Λ and Λ̃ of each band of F, in the 4 blocks with four free letters (item 1 of C2). No separate Re or Im column. | `named_columns.py:73-74` |
| Which were kept by the elimination | 3D n = 6: Λ̃ 11 columns, old Λ none, in those 4 of 25 blocks. Old Λ cannot be kept there: the block is antisymmetric in i, j, so the totally symmetric Λ_aijk drops out and what is left of Re[Q_{a,ijk}] is ∂∂g, which comes earlier in the order. | `translate_3D_n6.json` |
| Terms of the final 76 with a rank-4 form | **None.** | `translate_3D_n6.json`, `c4_result.md` |
| Columns or terms with C_{ai,jk} (now 𝓡_{ai,jk}) | None. | search of `studies/phu/q2_named` |
| Two-state form with α = β | None. Pairs come from `itertools.combinations(F, 2)` of distinct block bands, and the evaluator assigns fixed bands with `permutations(range(n), f)`. Stored columns: no equal-label pair in `translate_*.json` or `g_reduced_*.json`. | M2 of the migration report |
| Rank-one, dipole or covariant form with α = β | None. Two-state columns are projector traces (`mi.two_state`). Loops J3, J4, J6, J7 and the triple are dipole traces of distinct adjacent bands. | `named_columns.py`, `dipole_loops.py` |
| Band exchange with α = β | None. One band order is kept as a column; where both orders are needed (Task D, C^{xy} and C^{yx}) each is built directly from its trace, not by conjugation. | `d_library.py` |
| A band sum Σ_β that includes β = α | None. Every sum has its exclusions: Σ_{μ∉{ν,γ}}, Σ_{λ∉{ν,γ,μ}}, Σ_{σ∉…}; in code `others` and `permutations` over the bands outside F. | `named_result.py:52,131`, `census_tools.py:186` |

**No term needs a two-state form with α = β, so nothing has to be written with the δ identities.**

## 2. The general result (unchanged)

The next three subsections are `phu_phase4b.md` §1.1–§1.3 word for word. No term uses a retired symbol, and none uses an index bracket, so the v14 bracket rule changes nothing in them. The option C computational forms (§2.2) are unchanged because they use no retired symbol. Conventions v14 adds only the scope statements: every two-state form here is taken for a pair of distinct bands.

### 2.1 Pair-resolved (the (ν, γ) summand of manuscript Eq. (23), order-q² term)

Letters i, j are the current indices; h, k are contracted with q^h q^k (the stored label is the symmetric tensor
Y^{νγ}_{ij,hk}). μ runs over the bands other than ν, γ; λ over the bands other than ν, γ, μ; σ, τ are internal sums with
their exclusions written out. Energy factors come first. "Tr[e e e]" is the triple and "Tr[e e e e]" the four-point loop
(no names yet; conventions Section 3b). Every term is real.

  **Y^{νγ}_{ij,hk} q^h q^k = { (1) + (2) + … + (7) } q^h q^k − (i ↔ j)**

(1) No energy factor:

  − (1/16) ∂_h∂_kΩ^{νγ}_{ij}
  − ⅛ g^ν_{hi} Ω^{νγ}_{jk} − ⅛ Ω^ν_{hi} g^{νγ}_{jk} + ⅛ g^γ_{hi} Ω^{νγ}_{jk} + ⅛ g^γ_{hk} Ω^{νγ}_{ij} − ⅜ Ω^γ_{hi} g^{νγ}_{jk}
  + ¼ Σ_{σ∉{ν,γ}} Re[∂_hTr[e^{νγ}_i e^{γσ}_j e^{σν}_k] − ∂_iTr[e^{νγ}_j e^{γσ}_h e^{σν}_k] − Tr[e^{νγ}_i e^{γσ}_h ∂_j e^{σν}_k]
        − Tr[e^{νσ}_h e^{σγ}_i ∂_k e^{γν}_j] + Tr[e^{νσ}_h e^{σγ}_k ∂_i e^{γν}_j]]
  − ⅛ Σ_{σ∉{ν,γ}} g^{νσ}_{hk} Ω^{γσ}_{ij}
  + ¼ Σ_{σ∉{ν,γ}} Σ_{τ∉{ν,γ,σ}} Im[Tr[e^{νσ}_h e^{σγ}_i e^{γτ}_j e^{τν}_k] − Tr[e^{νγ}_i e^{γσ}_h e^{στ}_j e^{τν}_k]]

(2) Energy factor (ε^μ − ε^ν)/(ε^γ − ε^ν):

  Σ_{μ∉{ν,γ}} ((ε^μ − ε^ν)/(ε^γ − ε^ν)) {
    ⅜ g^{νγ}_{hi} (Ω^{νμ}_{jk} + Ω^{γμ}_{jk}) − ⅛ Ω^{νγ}_{hi} (g^{νμ}_{jk} − g^{γμ}_{jk})
    + ¼ g^{νμ}_{hi} Ω^{γμ}_{jk} + ¼ g^{νμ}_{hk} Ω^{γμ}_{ij} − ¼ Ω^{νμ}_{hi} g^{γμ}_{jk}
    + Re[− ½ ∂_hTr[e^{νγ}_i e^{γμ}_j e^{μν}_k] + ¾ ∂_hTr[e^{νγ}_i e^{γμ}_k e^{μν}_j]
         − ¼ Tr[e^{νγ}_i e^{γμ}_h ∂_k e^{μν}_j] + ¼ Tr[e^{νγ}_i e^{γμ}_j ∂_h e^{μν}_k] + ¼ Tr[e^{νμ}_i e^{μγ}_h ∂_k e^{γν}_j]]
    + Σ_{σ∉{ν,γ,μ}} Im[− ½ Tr[e^{νγ}_i e^{γμ}_h e^{μσ}_j e^{σν}_k] + ¼ Tr[e^{νγ}_i e^{γμ}_j e^{μσ}_h e^{σν}_k]
         + ½ Tr[e^{νγ}_i e^{γσ}_h e^{σμ}_j e^{μν}_k] − ¼ Tr[e^{νγ}_i e^{γσ}_h e^{σμ}_k e^{μν}_j]
         − ½ Tr[e^{νμ}_h e^{μγ}_i e^{γσ}_j e^{σν}_k] + ½ Tr[e^{νμ}_i e^{μγ}_h e^{γσ}_j e^{σν}_k]] }

(3) Energy factor (ε^μ − ε^ν)²/(ε^γ − ε^ν)²:

  Σ_{μ∉{ν,γ}} ((ε^μ − ε^ν)²/(ε^γ − ε^ν)²) { − ¼ g^{νμ}_{hi} Ω^{γμ}_{jk} − ⅛ g^{νμ}_{hk} Ω^{γμ}_{ij} + ¼ Ω^{νμ}_{hi} g^{γμ}_{jk}
    + ⅛ Ω^{νμ}_{ij} g^{γμ}_{hk} }

(4) Energy factor (ε^μ − ε^ν)(ε^λ − ε^ν)/(ε^γ − ε^ν)² (the only four-state block):

  Σ_{μ∉{ν,γ}} Σ_{λ∉{ν,γ,μ}} ((ε^μ − ε^ν)(ε^λ − ε^ν)/(ε^γ − ε^ν)²) Im[¼ Tr[e^{νμ}_h e^{μγ}_i e^{γλ}_j e^{λν}_k]
    − ½ Tr[e^{νμ}_h e^{μγ}_i e^{γλ}_k e^{λν}_j] + ¼ Tr[e^{νμ}_i e^{μγ}_h e^{γλ}_k e^{λν}_j]]

(5) One velocity, on a q-index:

  ((v^ν_h + v^γ_h)/(ε^γ − ε^ν)) { ¼ ∂_kΩ^{νγ}_{ij} − Σ_{σ∉{ν,γ}} Re[Tr[e^{νγ}_i e^{γσ}_j e^{σν}_k]] } + ½ (v^ν_h/(ε^γ − ε^ν)) Im[𝒯^{νγ}_{i,jk}]
  + Σ_{μ∉{ν,γ}} (((v^ν_h + 3 v^γ_h)(ε^μ − ε^ν) − v^μ_h (ε^γ − ε^ν))/(2 (ε^γ − ε^ν)²)) Re[Tr[e^{νγ}_i e^{γμ}_j e^{μν}_k] − Tr[e^{νγ}_i e^{γμ}_k e^{μν}_j]]

(6) One velocity, on the current index i:

  ((v^ν_i + v^γ_i)/(ε^γ − ε^ν)) Σ_{σ∉{ν,γ}} Re[½ Tr[e^{νγ}_h e^{γσ}_j e^{σν}_k] − ¼ Tr[e^{νγ}_j e^{γσ}_h e^{σν}_k]]
  + ((2 v^ν_i + v^γ_i)/(6 (ε^γ − ε^ν))) ∂_hΩ^{νγ}_{jk} + ((v^γ_i − v^ν_i)/(ε^γ − ε^ν)) (¼ T^{νγ}_{hjk} − (1/12) Im[𝒯^{νγ}_{h,jk}])
  − Σ_{μ∉{ν,γ}} ((v^ν_i + v^γ_i)(ε^μ − ε^ν)/(2 (ε^γ − ε^ν)²)) Re[Tr[e^{νγ}_h e^{γμ}_j e^{μν}_k] − Tr[e^{νγ}_h e^{γμ}_k e^{μν}_j]]
  − Σ_{μ∉{ν,γ}} (v^μ_i/(2 (ε^γ − ε^ν))) Re[Tr[e^{νγ}_j e^{γμ}_h e^{μν}_k]]

(7) Two velocities or an acceleration:

  (1/(ε^γ − ε^ν)) { ¼ (∂_h∂_iε^ν + ∂_h∂_iε^γ) Ω^{νγ}_{jk} + (⅛ ∂_h∂_kε^ν + ⅜ ∂_h∂_kε^γ) Ω^{νγ}_{ij} }
  − (1/(ε^γ − ε^ν)²) { (¼ v^ν_h v^ν_i + ¾ v^γ_h v^ν_i + ¼ v^γ_i v^ν_h + ¾ v^γ_h v^γ_i) Ω^{νγ}_{jk}
        + (⅛ v^ν_h v^ν_k + ¾ v^γ_h v^ν_k + ⅝ v^γ_h v^γ_k) Ω^{νγ}_{ij} }

Status: this written expression, evaluated literally (raw traces, every (h, k), the explicit − (i ↔ j)), reproduces the label
contracted with random u^h u^k to ≤ 4.0e−15 (3D n = 5), 2.5e−15 (3D n = 6), 7.3e−15 (2D n = 6) [C4]. The groupings in (2),
(5)–(7) only collect equal geometric terms of different energy blocks. The canonical (ungrouped) form, 25 blocks: [C].

**Decomposed blocks (F1).** With Γ and Γ̃ placed before the plain derivatives in the order (conventions Section 5), the
elimination is again exact [F1]. Where it costs nothing: in (6), ((2 v^ν_i + v^γ_i)/(6 (ε^γ − ε^ν))) ∂_hΩ^{νγ}_{jk} =
((2 v^ν_i + v^γ_i)/(2 (ε^γ − ε^ν))) Γ̃^{νγ}_{h,jk} under the contraction with q^h q^k (one term each way). Elsewhere the decomposed
form is longer: −(1/16) ∂_h∂_kΩ^{νγ}_{ij} becomes (3/16)(∂_hΓ̃^{νγ}_{i,jk} − ∂_iΓ̃^{νγ}_{h,jk}), and each ¼ ∂_kΩ^{νγ}_{ij} of (5)
becomes −¾ Γ̃^{νγ}_{i,jk} + ¼ ∂_iΩ^{νγ}_{jk} (the totally antisymmetric part of ∂Ω^{νγ}, related to Im[𝒯^{νγ}] by the two-state
Bianchi identity, is not in Γ̃). The torsion appears as 𝒯 (no contorsion needed: only Im[𝒯] enters).

### 2.2 Computational forms of the internal sums (F2, option C; NOT invariants)

Every double internal sum, every single internal sum next to the weighted μ, the four-state λ sum with its weight, and every
energy-weighted triple has a collapsed form, from the band-selection rule
  Σ_{τ∉X} e^{aτ}_x e^{τb}_y = P^a ∂_xP^a (𝕀 − Σ_{c∈X} P^c) ∂_yP^b P^b,   Σ_{τ∉X} (ε^τ − ε^ν) e^{aτ}_x e^{τb}_y = P^a ∂_xP^a (𝕀 − Σ_{c∈X} P^c)(H − ε^ν) ∂_yP^b P^b
(X the excluded bands; the complement commutes with H). 25 forms, each checked to ≤ 3.5e−15 in 3D and 2D [F2]. Examples:
- (1), double sum: Σ_{τ∉{ν,γ,σ}} Tr[e^{νγ}_i e^{γσ}_h e^{στ}_j e^{τν}_k] = Tr[P^σ ∂_jP^σ (𝕀 − P^ν − P^γ − P^σ) ∂_kP^ν P^ν e^{νγ}_i e^{γσ}_h],
  and Σ_{τ∉{ν,γ,σ}} Tr[e^{νσ}_h e^{σγ}_i e^{γτ}_j e^{τν}_k] = Tr[P^γ ∂_jP^γ (𝕀 − P^ν − P^γ − P^σ) ∂_kP^ν P^ν e^{νσ}_h e^{σγ}_i];
- (2), next to the weighted μ: Σ_{σ∉{ν,γ,μ}} Tr[e^{νγ}_i e^{γμ}_h e^{μσ}_j e^{σν}_k] = Tr[P^μ ∂_jP^μ (𝕀 − P^ν − P^γ − P^μ) ∂_kP^ν P^ν e^{νγ}_i e^{γμ}_h];
- (4), the λ sum with its weight: Σ_{λ∉{ν,γ,μ}} (ε^λ − ε^ν) Tr[e^{νμ}_h e^{μγ}_i e^{γλ}_j e^{λν}_k]
  = Tr[P^γ ∂_jP^γ (𝕀 − P^ν − P^γ − P^μ)(H − ε^ν) ∂_kP^ν P^ν e^{νμ}_h e^{μγ}_i];
- (5), (6), weighted triples: Σ_{μ∉{ν,γ}} (ε^μ − ε^ν) Tr[e^{νγ}_i e^{γμ}_j e^{μν}_k] = Tr[P^γ ∂_jP^γ (𝕀 − P^ν − P^γ)(H − ε^ν) ∂_kP^ν P^ν e^{νγ}_i];
  unit weight: the same without (H − ε^ν).
The full list is in `results/f2_forms.json`. **No single-trace collapsed form** exists for (i) the energy-weighted sums of
∂(triple) and of J6 traces in (2) (the derivative acts on the summed projector, P^μ ∂P^μ), and (ii) the velocity-weighted
sums v^μ in (5), (6) (they would need Σ_μ P^μ ∂H P^μ). These stay as explicit internal sums. Unit-weight single sums of
∂(triple) are ∂ of the collapsed triple.

### 2.3 Band-summed (F3)

  The band-summed order-q² integrand: Σ_{ν∈occ} Σ_{γ∉occ} Y^{νγ}_{ij,hk} q^h q^k, with Y^{νγ} as in 1.1.

- **Orientation rule (conventions Section 5) holds term by term**: an unoccupied band enters only as the single γ of an
  (occupied ν, unoccupied γ) pair; μ, λ, σ, τ are internal sums of the pair over all other bands, regardless of occupation
  (option C). **No term needs a tensor of two explicitly enumerated unoccupied bands outside an internal sum.**
- Checked against the band-summed labels for every occupation pattern with 1 … 3 occupied bands (non-adjacent included):
  ≤ 3.1e−15 (development), ≤ 3.0e−15 (held-out) [E].
- The unoccupied bands enter individually (through γ and the internal sums): the energy-free part changes by 0.11 to 85
  (relative) when the unoccupied bands are redrawn (§3.3). So the band-summed result is not a function of occupied-band
  quantities alone, as already found at the trace level in Phase 4a.

## 3. Reductions in v14 columns

The v14 decomposition (conventions Section 2) of the imaginary part gives

  Λ̃_{i,hjk} = −2Im[Q_{i,hjk}] = −2(2∂_(i T_hjk) − ∂_i T_hjk + ¼ ∂_(h ∂_j Ω_k)i − 3 g_(hj Ω_k)i).

Every Λ̃ term of a reduced form sits in a block whose energy factor carries no index, so it is contracted with q^h q^k and antisymmetrized in i, j. There ∂_(i T_hjk) drops out, and writing the brackets out gives

  Λ̃_{i,hjk} q^h q^k − (i ↔ j) = { 2 ∂_iT_hjk − ⅓ ∂_h∂_iΩ_jk + (1/6) ∂_h∂_kΩ_ij + 4 g_hi Ω_jk − 2 g_hk Ω_ij } q^h q^k − (i ↔ j).

### 3.1 n = 3

- **The form to use is unchanged:** the 65-term restriction of the general form (`phu_phase4b.md` §2). It has no rank-4 term.
- **The forms from elimination on n = 3 data** (`g_reduced_2D_n3.json`, 66 terms; `g_reduced_3D_n3.json`, 94 terms) have 4 and 6 Λ̃ terms. Restated by the substitution above they have 74 and 99 terms; the term lists are in `studies/phu/v14/results/m10_reduced.json`. In three of the five changed blocks a ∂_iT term cancels exactly. The substitution adds columns here rather than removing them, so these forms are no shorter.

### 3.2 n = 2 (finding)

Only the first line changes. Under v13 it read (1/12) ∂_h∂_iΩ^ν_{jk} + ⅛ ∂_iT^ν_{hjk} − (1/16) Λ̃^ν_{i,hjk}. The ∂_iT^ν term cancels exactly: ⅛ − (1/16)·2 = 0. In v14:

  Y^{νγ}_{ij,hk} q^h q^k = { (5/48) ∂_h∂_iΩ^ν_{jk} − (1/96) ∂_h∂_kΩ^ν_{ij} − ¼ g^ν_{hi} Ω^ν_{jk} + ⅛ g^ν_{hk} Ω^ν_{ij}
    − ½ ((v^ν_h + v^γ_h)/(ε^γ − ε^ν)) ∂_iΩ^ν_{jk}
    + ((2 v^ν_i + v^γ_i)/(6 (ε^γ − ε^ν))) ∂_hΩ^ν_{jk} + ((v^γ_i − v^ν_i)/(ε^γ − ε^ν)) ¼ T^ν_{hjk}
    + (1/(ε^γ − ε^ν)) { ¼ (∂_h∂_iε^ν + ∂_h∂_iε^γ) Ω^ν_{jk} + (⅛ ∂_h∂_kε^ν + ⅜ ∂_h∂_kε^γ) Ω^ν_{ij} }
    − (1/(ε^γ − ε^ν)²) { (¼ v^ν_h v^ν_i + ¾ v^γ_h v^ν_i + ¼ v^γ_i v^ν_h + ¾ v^γ_h v^γ_i) Ω^ν_{jk}
          + (⅛ v^ν_h v^ν_k + ¾ v^γ_h v^ν_k + ⅝ v^γ_h v^γ_k) Ω^ν_{ij} } } q^h q^k − (i ↔ j)

(21 terms.) **What this changes in the reading.** `phu_phase4b.md` says the n = 2 form lies in the symplectic sector with no quantum metric. That holds only while Λ̃ counts as one column. Λ̃ contains the product g Ω, and that product is not a combination of ∂T and ∂∂Ω here: the elimination kept Λ̃ after those columns, so it was independent of them. So in v14 columns the form contains the quantum metric, through −¼ g^ν_{hi} Ω^ν_{jk} + ⅛ g^ν_{hk} Ω^ν_{ij}, and ∂T^ν no longer appears. T^ν itself remains, in the velocity term.

## 4. ML methods

The span of the column set is unchanged, since Re and Im of Q_{a,ijk} equal the v14 columns plus derivatives and products already in the basis. No column count was recomputed: the numbers of `phu_phase4b.md` §5 stand as the numbers of the v13 column list.

## 5. Checks

| Check | Model | Result |
|---|---|---|
| General result, new code against the code before the migration (same points) | PHU_M5, M12, D1, F3, S6 | identical; pair-resolved ≤ 2.1e−15, band-summed ≤ 2.3e−15 |
| n = 2: block substitution, pointwise | PHU_T1 | 1.4e−16 |
| n = 2: v14 form against the exact labels (frozen form: 4.7e−16) | PHU_T1 | 4.8e−16 |
| n = 3 (2D): block substitution, pointwise; v14 form against the labels | PHU_M1 | 9.6e−16; 1.9e−15 |
| n = 3 (3D): block substitution, pointwise; v14 form against the labels | PHU_M9 | 7.6e−14; 2.1e−15 |

Limit for the substitution: ≤ 1e−13. The 2D and 3D n = 2 forms are identical term by term, so they were checked on one model. The held-out set of Phase 4b is PHU_U1–U9 (the prompt's "PHU_W1–W9" is the Phase 2b name); the v14 form was **not** evaluated on it.
