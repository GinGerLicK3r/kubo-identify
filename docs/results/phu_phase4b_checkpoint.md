# Phase 4b checkpoint: setup (Task A) and the n = 6 label census (Task B)

## Conventions v14 note (2026-11-05)

In this file Λ_{a,ijk} (comma; code `Lambda`) means Re[Q_{a,ijk}] and Λ̃_{a,ijk} (code `Lambda_tilde`) means −2Im[Q_{a,ijk}]. Both names are retired in v14. The translation is Re[Q_{a,ijk}] = Λ_aijk + ¾(∂_(i ∂_j g_k)a − ∂_a ∂_(i g_jk)) and −2Im[Q_{a,ijk}] = −2(2∂_(a T_ijk) − ∂_a T_ijk + ¼∂_(i ∂_j Ω_k)a − 3g_(ij Ω_k)a), where Λ_aijk = Re[Q_(a,ijk)] is the kurtosis tensor (no comma).

The statement "no T^ν, Λ, Λ̃" about the general result stands. Pointer: `docs/results/phu_phase4b_v14.md`.

Every number in this file is unchanged (`docs/results/phu_conventions_v14_migration.md`). The text below is left as written.

*Branch `feature/phu-phase4`, 2026-11-04. Exploratory work in the user's lane, not a ticket. macOS 15.2 (arm64), Python
3.12.7, NumPy 2.5.4. Code written with Claude Code (Opus 5.5) under the user's direction; disclose as AI-tool use per the
course rules. Notation: `docs/notes/CONVENTIONS.md` v13 (commit d47a5fa) and Appendix N of the Phase 4b specification.*

**Blind rule.** Manuscript Eq. (24) (every part of it) and the equation following (23), the user's multiband hand
expansions, Kozii et al., PRL 126, 156602 (2021), Supplemental Material Section I.C, and manuscript Eqs. (13), (15), (18)
were not looked at, reconstructed or used.

**Sources.** Scripts are in `studies/phu/q2_named/` (new; it imports the Phase 4a study code in
`studies/phu/fourth_order/` unchanged) and write to `results/` there.

**Decisions taken at the plan stage (the user's OK, 2026-11-04).**
1. The fresh held-out set is named PHU_U1–U9 (PHU_W1–W6 already exist: the exposed Phase 2b held-out set).
2. Energy blocks (Task C1) use energies as differences from ε^ν: ε^γ − ε^ν, ε^μ − ε^ν, ε^λ − ε^ν, plus all velocities
   and accelerations.
3. Runs were launched with the old swap (7.7 GB, not growing; it belongs to other applications). Swap was checked before and
   watched during every run; it did not grow (7,731 MB → 7,723 MB).
4. Relations valid only for d ≤ 3 cannot be detected without 4D models; 3D-valid relations are accepted and the 2D-only ones
   reported.

## 1. Task A

| Item | Result | Source |
|---|---|---|
| Conventions v13 copied over `docs/notes/CONVENTIONS.md` | commit d47a5fa | — |
| Held-out PHU_U1–U9 | committed before any use (commit 58fa3e3); `heldout_4b.json`, SHA-256 `e2cb1483…f4181d215`. Only spectra and 2D lattice Chern numbers were computed. 5 min, 0.3 GB | `make_heldout.py` |
| Frozen formula (`fourth_order/g_formula_frozen.json`, commit a1217b6) against the stored labels | PHU_F3 (3D n = 5): 2.9e−15; PHU_S1 (2D n = 6): 5.3e−15 (worst pointwise error / largest label; 64 points, every ordered pair, every letter assignment). Cache files match their manifests. The formula was not changed | `a_check.py` → `results/a_check.json` |

**Held-out models** (adjacent gaps, minimum over the gap grid; 2D lattice Chern numbers):

| Model | d | n | Category | Adjacent gaps | Chern numbers |
|---|---|---|---|---|---|
| PHU_U1 | 2 | 4 | normal | 0.643, 0.684, 0.399 | (0, 0, 0, 0) |
| PHU_U2 | 2 | 5 | Chern | 0.389, 0.420, 0.407, 0.393 | (−1, 1, 0, 0, 0) |
| PHU_U3 | 2 | 6 | small gap | 0.065, 0.521, 0.658, 0.372, 0.849 | (0, 0, 0, 0, 0, 0) |
| PHU_U4 | 2 | 6 | Chern | 0.355, 0.350, 0.352, 0.571, 0.357 | (0, −1, 2, −1, 0, 0) |
| PHU_U5 | 3 | 4 | small gap | 0.344, 0.485, 0.095 | — |
| PHU_U6 | 3 | 5 | normal | 1.239, 1.452, 0.942, 0.733 | — |
| PHU_U7 | 3 | 5 | small gap | 0.203, 0.190, 0.051, 0.251 | — |
| PHU_U8 | 3 | 6 | normal | 1.187, 0.634, 0.827, 0.331, 1.059 | — |
| PHU_U9 | 3 | 6 | normal | 0.737, 0.487, 1.005, 0.913, 0.881 | — |

## 2. Task B: the n = 6 label census

**What is counted** (as in Phase 4a, Task G census). For each group, labeled by its fixed bands: the count-4 traces of the
frozen formula's terms, each summand taken before its band sums, with the summed bands as fixed group labels and every
placement of the letters. A group labeled by its fixed bands also contains traces with internal sums over the other bands.
Such sums depend on how the other bands split, so they are not two-state (or three-state) content of the fixed bands
(conventions v13 wording). These are compared with the census spaces of the same data set (`census.run_dataset`, unchanged):
B = the lower groups plus products of second-order invariants; layers L0 (derivatives and products of the named invariants
through third order), L1 (+ the loop traces J3, J4, J6, J7), L2 (+ unit-weight internal band sums). The numbers are
**independent real functions, counted as index templates** (tensor identities over every letter and band assignment).

Data: development models with normal or Chern gaps, 2D n = 6 PHU_S1–S3 (grid N = 8), 3D n = 6 PHU_S6 (the only 3D n = 6
development model without a small gap; grid N = 4). Rows: 12,000 to 40,000 per group.

Each entry: label trace columns / new independent real functions beyond B / remaining after L0, L1, L2. 3D n = 5 is the
Phase 4a result (`fourth_order/results/g_census.json`), for comparison.

| Group | 3D n = 5 (Phase 4a) | 2D n = 6 | 3D n = 6 |
|---|---|---|---|
| two-state | 236 / 109 / 74, 62, **0** | 236 / 82 / 59, 50, **0** | 236 / 109 / 74, 62, **0** |
| three-state | 244 / 113 / 96, 26, **0** | 244 / 82 / 82, 54, **0** | 244 / 118 / 118, 72, **0** |
| four-state | 60 / 5 / 5, **0**, 0 | 60 / 23 / 23, **0**, 0 | 60 / 35 / 35, **0**, 0 |

**Verdict: L2 suffices for the label on n = 6, in 2D and in 3D.** Nothing remains after L2 in any group, so Task C goes
ahead. Inverse-metric and normal-frame columns are not needed.

Reading:
- **Two-state:** the same counts for n = 5 and n = 6 (3D).
- **Three-state:** the label carries 118 functions beyond B for n = 6 against 113 for n = 5. After L1, 72 remain against 26:
  the label needs more of the fourth-band sums of J7 when there are more bands outside the triple. L2 still closes it.
- **Four-state:** 35 functions beyond B for n = 6 against 5 for n = 5, all spanned by the J7 traces (L1). The growth is the
  n-dependence seen in the 4a census: with only one band outside the quadruple (n = 5), most of J7's content is already in
  the lower groups' band sums.
- **The 2D counts are lower** in the two- and three-state groups (antisymmetrization over three indices vanishes in 2D).
- **One numerical artifact (2D four-state).** The label's four-state traces have one direction "outside the census trace
  span". That is impossible, because these traces are themselves census traces. It is the same borderline direction as in the
  4a 2D four-state census (kept and dropped singular values about 1e−9 and 6e−10; census remaining after L1 = 1). The label's
  own count after L1 is 0. In 3D every gap is clean.
- The census spaces reproduce Phase 4a exactly (3D n = 6: per-group ranks +11/+102, +75/+178, +138/+210, +69/+81).

**Runs** (measured with `/usr/bin/time -l`; one job at a time):

| Run | predicted (plan) | corrected before launch | measured time | peak memory (max resident) |
|---|---|---|---|---|
| `b_census.py 2 6` (pilot) | 8–10 min, 12–14 GB | 20–25 min | 28.8 min | 5.1 GB |
| `b_census.py 3 6` | 8–10 min, 12–14 GB | 30–35 min | 30.2 min | 6.3 GB |

The plan's time estimate was wrong: I read the 4a log times as running totals, but they are times per group. I corrected it
during the pilot. The memory estimate was too high (the 4a 12.3 GB figure was for a larger run). Task B took 59 min against its
1-hour budget. Outputs: `results/b_census_2D_n6.json`, `results/b_census_3D_n6.json`, logs `results/log_b_census_*.txt`, timing
`results/time_b_census_*.txt`.

## 3. Task C1, first check (already done)

The frozen formula splits exactly into energy blocks, one per monomial of the energy variables (ε^γ − ε^ν, ε^μ − ε^ν,
ε^λ − ε^ν, velocities, accelerations), over (ε^γ − ε^ν)²: 25 blocks (one representative per set of monomials related by
ij-antisymmetry and hk-symmetry). The 13 monomials that contain ε^ν drop out: the label does not change when every energy is
shifted by the same constant. Reassembled from the blocks, without ε^ν, the formula is reproduced to ≤ 5.8e−15 on one model
each of 2D and 3D, n = 4, 5, 6 (`c1_check.py` → `results/c1_check.json`).

---

# Checkpoint 3: the order-q² integrand in named invariants (Tasks C and E)

*Appended 2026-11-05. Scripts in `studies/phu/q2_named/`; the canonical result is `results/translate_3D_n6.json`
(SHA-256 `6b579fe1…b932a8`), frozen in commit 425fcd4 before any held-out evaluation. The held-out set PHU_U1–U9 has not been
read yet.*

## 1. How the result was obtained (Task C)

**C1, energy blocks.** At fixed projectors the energy variables ε^ν, ε^γ − ε^ν, ε^μ − ε^ν, ε^λ − ε^ν, every velocity
v^α_x = ∂_xε^α and every acceleration ∂_x∂_yε^α can be chosen freely. So the frozen 79-term trace formula splits exactly into
one geometric coefficient per energy monomial, over (ε^γ − ε^ν)²: 25 blocks (one representative per set of monomials related by
ij-antisymmetry and hk-symmetry). The 13 monomials containing ε^ν have zero coefficient, ratio ≤ 2.7e−16 (a common energy
shift does not change the label). Reassembled, the blocks reproduce the frozen formula to ≤ 5.8e−15 (`c1_check.py`).

**C2–C3, ordered elimination.** For each block, the named columns are listed in the preference order of the specification
(item 1 single-state forms; item 2 g^{xy}, Ω^{xy}, their derivatives and products of second-order invariants; item 3 T^{xy},
Re/Im 𝒯^{xy} and derivatives; item 4 the triple and its derivative; item 5 J4, J3, J6, J7; item 6 internal band sums, single
then double; within an item: object, bands in the order ν, γ, μ, λ, placements sorted, Re before Im; `named_columns.py`). Each
column is projected like the block (antisymmetric in ij, symmetric in hk where the monomial allows; μ ↔ λ for the four-state
block). A column is kept only if it is independent of the ones already kept (pivoted elimination in this fixed order), and the
block's coefficient is solved in the kept columns. That representation is unique for the order: the **canonical form**. Rows:
tensor-identity rows (model × band assignment × letter assignment × grid point), 3.5 rows per column, at least 40 blocks.
Rational reconstruction with denominators ≤ 1000, accepted at ≤ 1e−11. Every block on every data set was accepted (worst
rational residual 1.3e−13). No inverse-metric, normal-frame or velocity-inserted column was needed.

**Universality in n** (`c_compare.py`, `c_universal.py`):

| comparison | result |
|---|---|
| 3D n = 6 against 3D n = 5, term by term | identical in 24 of 25 blocks |
| the one exception: the four-state block (ε^μ − ε^ν)(ε^λ − ε^ν) | n = 5: 37 terms; n = 6: 3 J7 traces |
| the n = 6 form evaluated on 3D n = 4, 5, 6, 7 and 2D n = 4, 5, 6 | reproduces every block, worst 2.0e−14 (3D n = 7: PHU_K1, a development model added for this check, commit ccc77f5) |
| the n = 5 four-state form evaluated on n = 6 | fails (relative residual 8.7) |
| the n = 4 forms of the 4 blocks where n = 4 differs, evaluated on n = 6 | fail (0.010, 2.3, 20, 1.5) |

So the canonical form is the 3D n = 6 elimination, valid for every n tested. **The n-specific relation** at n = 5: with a
single band outside the quadruple, the three J7 traces of the four-state block equal a combination of 37 products of lower
invariants (g, Ω of pairs and bands, ∂Ω, ∂T^{νγ}, Im[∂𝒯^{νγ}], J4 and J6 traces). It does not hold for n ≥ 6. At n = 4 (two
bands outside the pair) four blocks have such extra relations. Neither is used.

**2D.** In 2D the four-state block and the (ε^μ − ε^ν)² block vanish identically (their coefficient is ≤ 6e−16 of the size of
its frozen terms), and the canonical form vanishes there too (≤ 1.1e−16). Every other block is reproduced to ≤ 5.1e−15.

## 2. The result (C4)

Letters i, j are the current indices; h, k are contracted with q^h q^k. The stored label is the symmetric tensor Y^{νγ}_{ij,hk}
(the (ν, γ) summand of manuscript Eq. (23), including −i; Y(q) contains Y^{νγ}_{ij,hk} q^h q^k). Band sums are explicit:
μ runs over the bands other than ν, γ; λ over the bands other than ν, γ, μ; σ, τ are internal sums. "Tr[e e e]" is the
triple and "Tr[e e e e]" the four-point loop J7 (no names yet; conventions Section 3b). Every term is real. The whole
expression is

  **Y^{νγ}_{ij,hk} q^h q^k = { the terms below } q^h q^k − (i ↔ j).**

(1) No energy factor (the block (ε^γ − ε^ν)²/(ε^γ − ε^ν)² = 1):

  − (1/16) ∂_h∂_kΩ^{νγ}_{ij}
  − ⅛ g^ν_{hi} Ω^{νγ}_{jk} − ⅛ Ω^ν_{hi} g^{νγ}_{jk} + ⅛ g^γ_{hi} Ω^{νγ}_{jk} + ⅛ g^γ_{hk} Ω^{νγ}_{ij} − ⅜ Ω^γ_{hi} g^{νγ}_{jk}
  + ¼ Σ_{σ∉{ν,γ}} Re[∂_hTr[e^{νγ}_i e^{γσ}_j e^{σν}_k] − ∂_iTr[e^{νγ}_j e^{γσ}_h e^{σν}_k] − Tr[e^{νγ}_i e^{γσ}_h ∂_j e^{σν}_k]
        − Tr[e^{νσ}_h e^{σγ}_i ∂_k e^{γν}_j] + Tr[e^{νσ}_h e^{σγ}_k ∂_i e^{γν}_j]]
  − ⅛ Σ_{σ∉{ν,γ}} g^{νσ}_{hk} Ω^{γσ}_{ij}
  + ¼ Σ_{σ∉{ν,γ}} Σ_{τ∉{ν,γ,σ}} Im[Tr[e^{νσ}_h e^{σγ}_i e^{γτ}_j e^{τν}_k] − Tr[e^{νγ}_i e^{γσ}_h e^{στ}_j e^{τν}_k]]

(2) Energy factor (ε^μ − ε^ν)/(ε^γ − ε^ν), summed over μ ∉ {ν, γ}:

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

(4) Energy factor (ε^μ − ε^ν)(ε^λ − ε^ν)/(ε^γ − ε^ν)², the only four-state block:

  Σ_{μ∉{ν,γ}} Σ_{λ∉{ν,γ,μ}} ((ε^μ − ε^ν)(ε^λ − ε^ν)/(ε^γ − ε^ν)²) Im[¼ Tr[e^{νμ}_h e^{μγ}_i e^{γλ}_j e^{λν}_k]
    − ½ Tr[e^{νμ}_h e^{μγ}_i e^{γλ}_k e^{λν}_j] + ¼ Tr[e^{νμ}_i e^{μγ}_h e^{γλ}_k e^{λν}_j]]

(5) One velocity, carrying a q-letter (h):

  ((v^ν_h + v^γ_h)/(ε^γ − ε^ν)) { ¼ ∂_kΩ^{νγ}_{ij} − Σ_{σ∉{ν,γ}} Re[Tr[e^{νγ}_i e^{γσ}_j e^{σν}_k]] }
  + ½ (v^ν_h/(ε^γ − ε^ν)) Im[𝒯^{νγ}_{i,jk}]
  + Σ_{μ∉{ν,γ}} (((v^ν_h + 3 v^γ_h)(ε^μ − ε^ν) − v^μ_h (ε^γ − ε^ν))/(2 (ε^γ − ε^ν)²))
        Re[Tr[e^{νγ}_i e^{γμ}_j e^{μν}_k] − Tr[e^{νγ}_i e^{γμ}_k e^{μν}_j]]

(6) One velocity, carrying the current index i:

  ((v^ν_i + v^γ_i)/(ε^γ − ε^ν)) Σ_{σ∉{ν,γ}} Re[½ Tr[e^{νγ}_h e^{γσ}_j e^{σν}_k] − ¼ Tr[e^{νγ}_j e^{γσ}_h e^{σν}_k]]
  + ((2 v^ν_i + v^γ_i)/(6 (ε^γ − ε^ν))) ∂_hΩ^{νγ}_{jk}
  + ((v^γ_i − v^ν_i)/(ε^γ − ε^ν)) (¼ T^{νγ}_{hjk} − (1/12) Im[𝒯^{νγ}_{h,jk}])
  − Σ_{μ∉{ν,γ}} ((v^ν_i + v^γ_i)(ε^μ − ε^ν)/(2 (ε^γ − ε^ν)²)) Re[Tr[e^{νγ}_h e^{γμ}_j e^{μν}_k] − Tr[e^{νγ}_h e^{γμ}_k e^{μν}_j]]
  − Σ_{μ∉{ν,γ}} (v^μ_i/(2 (ε^γ − ε^ν))) Re[Tr[e^{νγ}_j e^{γμ}_h e^{μν}_k]]

(7) Two velocities or an acceleration (every coefficient multiplies Ω^{νγ}):

  (1/(ε^γ − ε^ν)) { ¼ (∂_h∂_iε^ν + ∂_h∂_iε^γ) Ω^{νγ}_{jk} + (⅛ ∂_h∂_kε^ν + ⅜ ∂_h∂_kε^γ) Ω^{νγ}_{ij} }
  − (1/(ε^γ − ε^ν)²) { (¼ v^ν_h v^ν_i + ¾ v^γ_h v^ν_i + ¼ v^γ_i v^ν_h + ¾ v^γ_h v^γ_i) Ω^{νγ}_{jk}
        + (⅛ v^ν_h v^ν_k + ¾ v^γ_h v^ν_k + ⅝ v^γ_h v^γ_k) Ω^{νγ}_{ij} }

**Term counts** (`results/c_compare.json`): 76 terms in 25 blocks. By state content (distinct bands of a term, summed bands
included): 26 two-state, 39 three-state, 11 four-state. By item of the order: 32 g, Ω of pairs (with ∂Ω, ∂∂Ω and products of
g and Ω), 5 parts of C (T^{νγ}, Im[𝒯^{νγ}]), 13 triples or their derivatives, 6 loop traces, 20 internal band sums. Per
energy block: 14 (1), 18 ((ε^μ − ε^ν)/(ε^γ − ε^ν)), 4 ((ε^μ − ε^ν)²), 3 (four-state), 2–5 for each velocity block, 1 for each
block with two velocities or an acceleration.

**What enters, in words.** No single-state form of ν or γ beyond g^ν, Ω^ν, g^γ, Ω^γ (no T^ν, Λ, Λ̃). Of the parts of C^{νγ},
only T^{νγ} and Im[𝒯^{νγ}], and only with a velocity. No derivative of g^{νγ} (so no Γ^{νγ}) and no real torsion appear; the derivatives of Ω^{νγ} (∂Ω, ∂∂Ω) do. Every term with two
velocities or an acceleration is a velocity–Berry-curvature term of the pair. The three- and four-state content enters only
through the triple, its derivative, the J6 trace and the four-point loop J7; no J3 or J4 (the two-point loop at second order)
survives.

**The written form is checked literally**: the expression above (raw traces, every (h, k), the explicit − (i ↔ j)) against the
label contracted with random u^h u^k: ≤ 4.0e−15 (PHU_F3), 2.5e−15 (PHU_S6), 7.3e−15 (PHU_S3) (`c4_assemble.py` →
`results/c4_result.md`). The groupings (5)–(7) only collect equal geometric terms of different energy blocks.

## 3. Validation (Task E, development models)

| check | result | source |
|---|---|---|
| pointwise, 25 development models (n = 4, 5, 6; 2D and 3D; normal, Chern, small gap), every ordered pair | pair-resolved ≤ 2.3e−15 (worst pointwise / largest label), relative L2 ≤ 2.0e−15 | `e_validate.py pointwise` → `results/e_pointwise.json` |
| band-summed, every occupation pattern with 1 … 3 occupied bands (non-adjacent included) | ≤ 3.1e−15 | same |
| finite q: literal summand at q = ±t u (t = 0.04, 0.02, 0.01), two Richardson steps | PHU_F3 1.7e−10, PHU_S3 (Chern) 2.6e−8, PHU_S6 3.5e−10, limited by the finite differences | `e_finiteq.json` |
| universality: one coefficient per summed band (μ ranked by energy), n = 6, 144 columns | deviation from the tied coefficients ≤ 2.5e−12, residual 3.4e−15 | `e_universality.json` |
| reality and symmetry, each of the 76 terms with its images | real by construction; ij-antisymmetry and hk-symmetry ≤ 3.9e−16; no term fails | `e_symmetry.json` |
| held-out PHU_U1–U9 | not yet evaluated (after Task F, once) | — |

**Computational forms (F2, done early).** All 25 internal-sum terms that option C requires (both double internal sums, the six
single sums next to the weighted μ, the four-state λ sum with its weight, and the weighted triples) have a collapsed
computational form. Each is checked to ≤ 3.5e−15 in 3D and 2D (`f2_forms.py` → `results/f2_forms.json`). Example (not an
invariant):
  Σ_{τ∉{ν,γ,σ}} Tr[e^{νγ}_i e^{γσ}_h e^{στ}_j e^{τν}_k] = Tr[P^σ ∂_jP^σ (𝕀 − P^ν − P^γ − P^σ) ∂_kP^ν P^ν e^{νγ}_i e^{γσ}_h].
The energy-weighted sums of ∂(triple) and of J6 traces, and the velocity-weighted v^μ sums, have no single-trace collapsed form.

## 4. Runs (measured, `/usr/bin/time -l`)

| run | time | peak memory |
|---|---|---|
| `translate.py 3 4` (pilot) / 3D n = 5 / 3D n = 6 / 2D n = 6 | 5.0 / 12.8 / 19.8 / 18.5 min | 2.4 / 2.3 / 2.6 / 2.8 GB |
| `c_universal.py` | 52 s | 1.5 GB |
| `e_validate.py` pointwise / finiteq / universality / symmetry | 15.2 min / 5.3 min / 18 s / 6 s | 1.7 / 0.2 / 0.3 / 0.2 GB |

Task C took about 56 min of computing against its 2-hour budget; Task E so far about 21 min. Swap stayed at 7.7 GB throughout.
