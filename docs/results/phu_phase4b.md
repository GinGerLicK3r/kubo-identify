# Phase 4b: the order-q² interband integrand in named invariants

## Conventions v14 note (2026-11-05)

Written under v13. **The v14 statement of this result is `docs/results/phu_phase4b_v14.md`.** In this file Λ_{a,ijk} (comma; code `Lambda`) means Re[Q_{a,ijk}] and Λ̃_{a,ijk} (code `Lambda_tilde`) means −2Im[Q_{a,ijk}]. Both names are retired in v14. The translation is Re[Q_{a,ijk}] = Λ_aijk + ¾(∂_(i ∂_j g_k)a − ∂_a ∂_(i g_jk)) and −2Im[Q_{a,ijk}] = −2(2∂_(a T_ijk) − ∂_a T_ijk + ¼∂_(i ∂_j Ω_k)a − 3g_(ij Ω_k)a), where Λ_aijk = Re[Q_(a,ijk)] is the kurtosis tensor (no comma).

The general 76-term result has no rank-4 term and is unchanged, and no term uses a two-state form with α = β. **One reading changes:** "all in the symplectic sector" and "no quantum metric appears" (§0 item 8, §2) hold only for the v13 columns. In v14 columns Λ̃ is replaced by its decomposition, ∂_iT^ν cancels, and the n = 2 form contains −¼ g^ν_{hi} Ω^ν_{jk} + ⅛ g^ν_{hk} Ω^ν_{ij}.

Every number in this file is unchanged (`docs/results/phu_conventions_v14_migration.md`). The text below is left as written.

*Branch `feature/phu-phase4`, 2026-11-04/05. Exploratory work in the user's lane, not a ticket. macOS 15.2 (arm64), Python
3.12.7, NumPy 2.5.4. Code written with Claude Code (Opus 5.5) under the user's direction; disclose as AI-tool use per the
course rules. Notation: `docs/notes/CONVENTIONS.md` v13 (commit d47a5fa) and Appendix N of the Phase 4b specification.
Checkpoints 2 and 3: `docs/results/phu_phase4b_checkpoint.md`.*

**Blind rule.** Manuscript Eq. (24) (every part of it) and the equation following (23), the user's multiband hand
expansions, Kozii et al., PRL 126, 156602 (2021), Supplemental Material Section I.C, and manuscript Eqs. (13), (15), (18)
were not looked at, reconstructed or used. The result is an exact translation of the frozen Phase 4a trace formula
(`studies/phu/fourth_order/g_formula_frozen.json`, commit a1217b6), whose labels come from manuscript Eq. (23) directly.

**Sources.** Every script is in `studies/phu/q2_named/` and writes to `results/` there; §6 maps every number to its script,
output file and commit.

## 0. Summary

1. **The order-q² pair-resolved integrand in named invariants: 76 terms** (26 two-state, 39 three-state, 11 four-state),
   exact rational coefficients, obtained by translating the frozen 79-term trace formula block by block (no new fit). It
   holds on every data set tested: 3D n = 4–7, 2D n = 4–6, and reduces correctly to n = 3 and n = 2.
2. **What enters.** g and Ω of ν, γ and of the pairs, with ∂Ω^{νγ} and ∂∂Ω^{νγ}; of the parts of C^{νγ} only T^{νγ} and
   Im[𝒯^{νγ}] (each with a velocity); the triple, its derivative, the three-point loop J6 and the four-point loop J7, with
   single and double internal band sums. Not needed: single-state third- and fourth-order forms (T^ν, Λ, Λ̃), derivatives of
   g^{νγ} (hence Γ^{νγ}), the real torsion, the two-point loop at second order (J3, J4), inverse-metric, normal-frame and
   velocity-inserted columns.
3. **Validation.** Pointwise on 25 development models ≤ 2.3e−15 (pair-resolved) and ≤ 3.1e−15 (band-summed); the single
   held-out evaluation on PHU_U1–U9 ≤ 2.0e−15 and ≤ 3.0e−15; finite q ≤ 2.6e−8 (limited by the finite differences);
   universality per summed band 2.5e−12; every term real, ij-antisymmetric and hk-symmetric to ≤ 3.9e−16.
4. **The n = 6 label census:** layer L2 suffices for the label on n = 6, in 2D and 3D (checkpoint 2).
5. **One n-specific relation found and excluded:** at n = 5 the four-state block (3 J7 traces) equals 37 products of lower
   invariants; this fails at n = 6.
6. **Methods comparison (course report).** Preference-ordered elimination gives a unique, n-universal 76-term form.
   Least squares with pruning, fitted on one n (n = 5), gives 108 terms that are exact there but silently use the n = 5-only
   relation and fail on n = 6. LASSO (once) does not converge and selects 1,515 of 1,990 columns (residual 1.5e−3).
7. **Split test (named terms):** of the 14 terms with no energy factor, 3 are unchanged when the unoccupied bands are
   redrawn (−(1/16) ∂_h∂_kΩ^{νγ}_{ij}, −⅛ g^ν_{hi} Ω^{νγ}_{jk}, −⅛ Ω^ν_{hi} g^{νγ}_{jk}); the other 11 change.
8. **Two-band limit (n = 2):** 20 terms, all in single-state forms of ν, and all in the symplectic sector: Ω^ν, ∂Ω^ν,
   ∂∂Ω^ν, T^ν, ∂T^ν and the quantum symplectic curvature Λ̃^ν. No quantum metric appears.

---

## 1. The general result

### 1.1 Pair-resolved (the (ν, γ) summand of manuscript Eq. (23), order-q² term)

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

### 1.2 Computational forms of the internal sums (F2, option C; NOT invariants)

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

### 1.3 Band-summed (F3)

  The band-summed order-q² integrand: Σ_{ν∈occ} Σ_{γ∉occ} Y^{νγ}_{ij,hk} q^h q^k, with Y^{νγ} as in 1.1.

- **Orientation rule (conventions Section 5) holds term by term**: an unoccupied band enters only as the single γ of an
  (occupied ν, unoccupied γ) pair; μ, λ, σ, τ are internal sums of the pair over all other bands, regardless of occupation
  (option C). **No term needs a tensor of two explicitly enumerated unoccupied bands outside an internal sum.**
- Checked against the band-summed labels for every occupation pattern with 1 … 3 occupied bands (non-adjacent included):
  ≤ 3.1e−15 (development), ≤ 3.0e−15 (held-out) [E].
- The unoccupied bands enter individually (through γ and the internal sums): the energy-free part changes by 0.11 to 85
  (relative) when the unoccupied bands are redrawn (§3.3). So the band-summed result is not a function of occupied-band
  quantities alone, as already found at the trace level in Phase 4a.

## 2. Reductions (Task G)

**n = 3** (one band outside the pair): the general form holds as it stands (PHU_M1–M3, M9, M10: ≤ 1.5e−15 pair-resolved,
≤ 2.0e−15 band-summed) [G]. It simplifies because there is only one third band:
- the four-state block (4) is absent (no λ);
- the double internal sum of (1) and the Σ_{σ∉{ν,γ,μ}} sums of (2) are empty;
- every remaining sum Σ_{μ∉{ν,γ}} or Σ_{σ∉{ν,γ}} has the single term μ = σ = the third band.
65 of the 76 terms remain. Identities used: none beyond the empty sums. The canonical elimination on n = 3 data itself
finds a different, longer representation (94 terms in 3D): with a single third band, completeness P^ν + P^γ + P^μ = 𝕀 relates
the unit-weight and the weighted μ terms, and the earlier-preferred columns change. These are n = 3-specific relations;
the 65-term restriction of the general form is the one to use.

**n = 2** (no third band): every block with μ is absent and every internal sum is empty. The reduced canonical form, in
single-state forms of ν (the elimination prefers them; for n = 2, g^{νγ} = −g^ν, Ω^{νγ} = Ω^ν, g^γ = g^ν, Ω^γ = −Ω^ν,
T^{νγ} = T^ν, 𝒯^{νγ} = 0), is exact on PHU_T1–T4 and two 3D two-band models (≤ 1.2e−15; identical in 2D and 3D) [G]:

  Y^{νγ}_{ij,hk} q^h q^k = { (1/12) ∂_h∂_iΩ^ν_{jk} + ⅛ ∂_iT^ν_{hjk} − (1/16) Λ̃^ν_{i,hjk}
    − ½ ((v^ν_h + v^γ_h)/(ε^γ − ε^ν)) ∂_iΩ^ν_{jk}
    + ((2 v^ν_i + v^γ_i)/(6 (ε^γ − ε^ν))) ∂_hΩ^ν_{jk} + ((v^γ_i − v^ν_i)/(ε^γ − ε^ν)) ¼ T^ν_{hjk}
    + (1/(ε^γ − ε^ν)) { ¼ (∂_h∂_iε^ν + ∂_h∂_iε^γ) Ω^ν_{jk} + (⅛ ∂_h∂_kε^ν + ⅜ ∂_h∂_kε^γ) Ω^ν_{ij} }
    − (1/(ε^γ − ε^ν)²) { (¼ v^ν_h v^ν_i + ¾ v^γ_h v^ν_i + ¼ v^γ_i v^ν_h + ¾ v^γ_h v^γ_i) Ω^ν_{jk}
          + (⅛ v^ν_h v^ν_k + ¾ v^γ_h v^ν_k + ⅝ v^γ_h v^γ_k) Ω^ν_{ij} } } q^h q^k − (i ↔ j)

(20 terms.) Every term is in the symplectic sector: Ω^ν and its derivatives, the skewness tensor T^ν and its derivative,
and the quantum symplectic curvature Λ̃^ν; the quantum metric does not appear. The user compares this with the two-band
results in the Project chat.

## 3. Notable structure

### 3.1 State contents and loop traces
- By state content (distinct bands of a term, summed bands included): 26 two-state, 39 three-state, 11 four-state terms.
- By kind: 32 terms of g, Ω of bands and pairs (∂Ω^{νγ}, ∂∂Ω^{νγ}, products g Ω); 5 parts of C^{νγ} (T^{νγ}, Im[𝒯^{νγ}]); 13
  triples or their derivatives; 6 loop traces; 20 internal band sums (of triples, J6, J7 and of one product g^{νσ} Ω^{γσ}).
- Loop traces that enter: J6 (three-point loop at first order) and J7 (four-point loop). J3 and J4 (two-point loop at second
  order) do not survive.
- The four-state content is J7 alone: the four-state block (4) and the internal double sums of (1), (2).
- Velocity–Berry-curvature structure: every term with two velocities or an acceleration is Ω^{νγ} times energy factors (7);
  one velocity comes with ∂Ω^{νγ}, T^{νγ}, Im[𝒯^{νγ}] or real parts of triples (5), (6).

### 3.2 Intrinsic and extrinsic (F5, reduced)
Classification of each of the 76 terms against an intrinsic library built from g^{αβ}, Ω^{αβ} of all pairs and bands, their
derivatives, products and unit-weight internal sums [F5]. **Reduction (budget): at derivative count 4 the inverse-metric
contractions of the Phase 4a L2 library are left out** (they make L2 4,000–20,000 columns per group, about 25 min per data
set). At counts 2 and 3 nothing is left out.
- **33 terms are intrinsic** (residual ≤ 1e−10): every term made of g, Ω (all of (3), (7), the g Ω products of (1), (2),
  ∂Ω^{νγ}, ∂∂Ω^{νγ}, and Σ_{σ} g^{νσ} Ω^{γσ}).
- **43 terms are mixed** (partly in the library, residual 0.24–0.99): T^{νγ}, Im[𝒯^{νγ}] (its cyclic part is intrinsic, by
  the Bianchi identity), and every triple, J6 and J7 term. None is orthogonal to the library.
- **The split is canonical in every block**: the span of the intrinsic terms and the span of the other terms meet only in 0
  (no combination of non-intrinsic terms is intrinsic, within this library). The intrinsic part is then the sum of the 33
  intrinsic terms; the extrinsic part is the rest.
- Caveat: at count 4 a term classified "mixed" could have more of its content in the full L2 (with inverse-metric
  contractions). Phase 4a Task F found no loop part intrinsic for n ≥ 3 even against L3.

### 3.3 Split test on named terms (F4)
The terms with no unoccupied energy are those of (1) (every other block carries ε^γ − ε^ν). Band-summed over ν ∈ occ,
γ ∉ occ, with every occupied P^ν and ε^ν kept and the unoccupied bands redrawn (8 models, n = 4, 5, 6; every occupation with 1
or 2 occupied bands; 2 draws) [F4]:
- **unchanged** (≤ 4.7e−13): − (1/16) ∂_h∂_kΩ^{νγ}_{ij}, − ⅛ g^ν_{hi} Ω^{νγ}_{jk}, − ⅛ Ω^ν_{hi} g^{νγ}_{jk}. After the band sum they
  depend only on occupied bands (Σ_{γ∉occ} Ω^{νγ} = Ω^ν − Σ_{ν′∈occ} Ω^{νν′}, likewise g^{νγ}).
- **changed** (relative 0.17 to 840): the three terms with g^γ or Ω^γ, the five unit-weight sums of triples and J6, the
  product sum Σ_σ g^{νσ} Ω^{γσ}, and the two J7 double sums.
- The energy-free part as a whole changes by 0.11 to 85.

## 4. Validation (Task E)

| check | result | source |
|---|---|---|
| pointwise, 25 development models (n = 4, 5, 6; 2D, 3D; normal, Chern, small gap), every ordered pair | ≤ 2.3e−15 (worst / largest label) | [E-pw] |
| band-summed, every occupation pattern with 1 … 3 occupied bands | ≤ 3.1e−15 | [E-pw] |
| finite q, literal summand at q = ±t u, t = 0.04, 0.02, 0.01, two Richardson steps | 1.7e−10 (PHU_F3), 2.6e−8 (PHU_S3, Chern), 3.5e−10 (PHU_S6) | [E-fq] |
| universality: one coefficient per summed band (μ ranked by energy), n = 6, 144 columns | ≤ 2.5e−12 from the tied coefficients | [E-u] |
| reality, ij-antisymmetry, hk-symmetry of each term with its images | real by construction; ≤ 3.9e−16; no term fails | [E-s] |
| **held-out PHU_U1–U9, once**, after the result was frozen (425fcd4) | pair-resolved ≤ 2.0e−15, band-summed ≤ 3.0e−15 | [E-ho] |
| universality of the canonical form in n and d (block by block) | 3D n = 4–7, 2D n = 4–6: ≤ 2.0e−14 | [C-u] |
| n = 3, n = 2 | ≤ 2.0e−15 | [G] |

PHU_U1–U9 are now exposed.

## 5. ML methods (for the course report)

**5.1 The problem.** Express a known function, the pair-resolved order-q² label (exactly represented by the frozen 79-term
trace formula), in a preferred basis of named geometric invariants, uniquely and for every number of bands n.

**5.2 Energy-monomial blocking.** At fixed projectors the energy variables (differences from ε^ν, velocities, accelerations)
are free, so the label splits exactly into 25 geometric coefficients, one per energy monomial (C1). Each block is a separate,
small problem: the largest matrix in Task C was 7,296 rows × 2,073 columns (0.12 GB). Without the blocking, one joint fit of
all energy factors × named columns would have about 11,600 columns (the rule-generated Task D library before reduction),
about 40,000 rows at 3.5 rows per column (3.8 GB per copy) and a rank cost of order 5e12, against about 1e10 for the largest block.
The blocking also makes the geometric coefficients functions of projectors only, so the rows need no energy sampling.

**5.3 Library sizes.**

| library | columns | independent | relations |
|---|---|---|---|
| C2 ordered named columns, all 25 blocks, 3D n = 6 (after the stabilizer projection and removing duplicates) | 8,543 | 1,521 | 7,022 |
| the same, 2D n = 6 | 8,543 | 1,005 | 7,538 |
| the same, 3D n = 5 | 8,543 | 1,509 | 7,034 |
| largest block, (ε^μ − ε^ν)/(ε^γ − ε^ν), 3D n = 6 | 2,073 (294 zero) | 336 | 1,443 |
| Task D library (rule-generated, 63 energy factors, composite invariants) | 11,582 | 1,990 | 9,592 |
| Phase 4a trace-level library (for comparison) | 2,960 (730 live) | 161 | — |

**5.4 The relations that make the named representation non-unique** (between named columns, exact, rational):
- index symmetries and band exchange (Q^{βα} = (Q^{αβ})*, 𝒯^{βα} = (𝒯^{αβ})*, J4 a Hermitian form, cyclicity of loops);
- the Leibniz rule (∂ of the triple = the sum of the three J6 placements; ∂C relations);
- products and sum rules from completeness (Σ_α P^α = 𝕀; band sums of two-state forms);
- 2D-only relations (antisymmetrizing three indices vanishes in 2D): 516 more relations in 2D than in 3D (n = 6);
- **n-specific relations**: 12 more in 3D n = 5 than in n = 6, among them the four-state relation (3 J7 traces = 37 lower
  products at n = 5; fails at n = 6 with relative residual 8.7). At n = 4 four blocks have such relations.
These are the reason a least-squares or sparse fit has many equally good answers.

**5.5 Canonical elimination against least squares and LASSO (Task D).**

| method | data | terms | residual | valid on other n? |
|---|---|---|---|---|
| preference-ordered elimination (C), per block | 3D n = 4, 5, 6 separately; accepted form from n = 6 | 76 | rational ≤ 1.3e−13 per block | yes: 3D n = 4–7, 2D n = 4–6 |
| least squares, one pruning pass (Phase 3b learner) | 3D n = 5 labels, 6,976 rows × 1,990 columns | 108 | 2.5e−14 (validation 2.2e−14) | equals C on n = 5 (3.8e−13); **fails on n = 6 (2.1)** |
| LASSO once (collaborator's solver, λ = 1e−6 · max correlation) | the same | 1,515 selected | 1.5e−3 (validation 1.1e−2) | — (not converged: KKT 1e−5 after 20,000 sweeps) |

- The least-squares fit equals the canonical form in 24 of 25 blocks (as functions). It puts no term in the energy factors
  absent from the frozen formula. In two velocity blocks it uses 4 composite terms (C^{νγ}) where the canonical form has 5
  decomposed ones. In the four-state block it uses the n = 5-only relation (37 terms): a fit on one value of n cannot
  tell an n-specific identity from a universal one. The cross-n comparison of the elimination (C3) catches it.
- LASSO, on a library with about 9,600 exact relations, spreads the weight over most of the library and does not reach an
  exact answer, as in Phase 2 (where LASSO never isolated the exact support).
- So, for exact identification in an over-complete named basis: blocking + preference-ordered elimination + agreement
  across n gives a unique, short, universal answer; least squares gives an exact but non-unique and possibly n-specific
  answer; LASSO gives neither.

**5.6 Measured run times and peak memory against the plan** (`/usr/bin/time -l`, one job at a time; swap 7.7 GB of old swap
throughout, never growing):

| run | estimate in the plan | measured | peak memory |
|---|---|---|---|
| A: held-out draw; frozen-formula check | 10 min | 5.0 min; 19 s | 0.3 GB |
| B: label census 2D n = 6 (pilot), 3D n = 6 | 8–10 min each, 12–14 GB (corrected to 20–35 min during the pilot) | 28.8, 30.2 min | 5.1, 6.3 GB |
| C1 check | — | 5.9 min | 0.3 GB |
| C: translation 3D n = 4 (pilot), 5, 6; 2D n = 6 | 30–45 min, ≤ 3 GB | 5.0, 12.8, 19.8, 18.5 min | 2.4, 2.3, 2.6, 2.8 GB |
| C: universality check (incl. 3D n = 7) | — | 52 s | 1.5 GB |
| D: library build; fit + LASSO; comparison | 30–45 min, 8–10 GB | 10.1 min; 40.7 min; 16 s | 2.7; 2.9; 1.6 GB |
| E: pointwise, finite q, universality, symmetry; held-out | 30–40 min | 15.2, 5.3 min, 18 s, 6 s; 7.1 min | 1.7, 0.2, 0.3, 0.2; 2.3 GB |
| F: F1, F2, F4, F5 | 30–40 min | 6.7 min, 5 s, 18.4 min, 49 s | 2.5, 0.5, 1.1, 1.5 GB |
| G: reductions; n = 2 check | 15 min | 1.6 min; < 1 min | 1.0 GB |

Against the task budgets: A 10 min (used about 6), B 1 h (59 min), C 2 h (about 64 min), D 1 h (51 min), E 1 h (28 min),
F 30 min (26 min), G 30 min (2 min). Estimation errors: B (I read the 4a per-group log times as running totals; corrected
during the pilot, before 3D was launched); the memory of B and D was overestimated (by about 2 and 3 times). The Task D fit
printed nothing for 19.6 min while it built its first matrix: it should have printed after each energy block (guardrail 5);
it finished inside its estimate.

## 6. Methods and sources

Commits on `feature/phu-phase4` (on top of 4a, 2bc661e): d47a5fa conventions v13; 58fa3e3 held-out PHU_U1–U9; 8347e62 Tasks
A–B, checkpoint 2; ccc77f5 development model PHU_K1 (3D n = 7); 425fcd4 Task C, the frozen canonical result; 6745ec9 Task D
library (frozen), Task E development checks, F2; e6c1025 checkpoint 3; 35db51f Task D fit; 24b84bc Tasks F and G; 3d12931
held-out evaluation; the commit of this report.

| Tag | Script (in `studies/phu/q2_named/`) | Output (in `results/`) |
|---|---|---|
| [A] | `make_heldout.py`, `a_check.py` | `../heldout_4b.json`, `a_check.json` |
| [B] | `b_census.py d n` | `b_census_2D_n6.json`, `b_census_3D_n6.json` |
| [C1] | `blocks.py`, `c1_check.py` | `c1_check.json` |
| [C] | `named_columns.py`, `translate.py d n` | `translate_<d>D_n<n>.json` (canonical: `translate_3D_n6.json`, SHA-256 `6b579fe1…b932a8`) |
| [C-u] | `c_universal.py`, `c_compare.py` | `c_universal.json`, `c_compare.json`, `canonical_form.md` |
| [C4] | `c4_assemble.py` | `c4_result.md`, `c4_assemble.json` |
| [D] | `d_library.py`, `d_fit.py`, `d_compare.py` | `../d_library_frozen.json` (SHA-256 `ea7bee40…d7a5b755`), `d_fit.json`, `d_compare.json` |
| [E-pw], [E-fq], [E-u], [E-s], [E-ho] | `e_validate.py pointwise / finiteq / universality / symmetry / heldout` | `e_pointwise.json`, `e_finiteq.json`, `e_universality.json`, `e_symmetry.json`, `e_heldout.json` |
| [F1] | `f1_decomposed.py` | `f1_decomposed.json` |
| [F2] | `f2_forms.py` | `f2_forms.json` |
| [F4] | `f4_split.py` | `f4_split.json` |
| [F5] | `f5_intrinsic.py` | `f5_intrinsic.json` |
| [G] | `g_reductions.py`, `g_check_n2.py` | `g_reductions.json`, `g_reduced_<d>D_n<n>.json`, `g_check_n2.json` |

- **Rows** are tensor-identity rows (model × ordered band assignment × letter assignment × grid point), at 3.5 rows per
  column and at least 40 blocks; 2D grid N = 8 (or 6), 3D N = 4. Development models with normal or Chern gaps in rank tests.
- **Columns** are projected on the stabilizer of their energy monomial (the slot exchanges (ij), (hk), (ij)(hk) that leave
  it unchanged, with sign −1 per ij exchange) and, in the four-state block, on μ ↔ λ.
- **Elimination**: `census_tools.Span` (block Gram–Schmidt with reorthogonalization; a column is kept when its residual exceeds
  1e−9 of its norm; earlier columns first). Zero test: 1e−10 of the largest column norm.
- **Exact fractions**: denominators ≤ 1000 (Task C), ≤ 4000 (Task D learner), accepted only at ≤ 1e−11.
- **Labels**: `studies/phu/interband/labels.py` (manuscript Eq. (23), exact series), never the expanded formulas.
- **New files only**; no shared file was edited apart from the conventions copy (d47a5fa). Nothing for the collaborator's
  review in this phase (the study code imports `qgeom` and the 4a study code unchanged).
- **Not done or reduced**: F5 without the inverse-metric contractions at count 4 (§3.2); computational forms for the
  energy-weighted sums of ∂(triple) and J6 and for the velocity-weighted sums (no single-trace form exists, §1.2).
