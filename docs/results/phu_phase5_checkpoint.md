# Phase 5 checkpoint: setup (Task A), correction labels (Task B), energy blocks (Task C)

*Branch `feature/phu-phase5` (from d9947ab), 2026-11-22. Exploratory work in the user's lane, not a ticket. Code written with Claude Code (Opus 5.5) under the user's direction; disclose as AI-tool use per the course rules. Notation: `docs/notes/CONVENTIONS.md` v14 and Appendix N of the Phase 5 specification. Scripts: `studies/phu/phase5/`, outputs in `studies/phu/phase5/results/`.*

**Blind rule.** Manuscript Eq. (24) (every part of it) and the equation following (23), manuscript Eqs. (13), (15), (18), every two-band result for the conserved-current correction, the user's hand expansions, and Kozii et al. Supplemental Material Section I.C were not looked at, reconstructed or used. No such material was met in the repository.

**Decisions at the plan stage (the user's OK, 2026-11-22).**
1. Held-out prefix E (PHU_E1–E9): X belongs to Phase 0, and A B D F G H K M N P R S T U V W X Y Z are in use.
2. Swap rule as in Phase 4b: launch only when swap is not growing. Swap stayed at 8.9 GB (down from 13.2 GB after Pinta was closed) and did not grow during any run.
3. Overall constant: `studies/phu/interband/labels.py` computes exactly S_{νγ} of Appendix B2, including −i; (ε^ν − ε^γ[k+q])² = (ε^γ[k+q] − ε^ν)². Factor 1, no sign change.
4. Energy monomials as in Phase 4b (energies as differences from ε^ν; v^ν, v^γ, v^μ and ∂∂ε^ν, ∂∂ε^γ separately), so that the correction adds to the Phase 4b blocks term by term. The Appendix B4 prediction is tested in difference form.

## 1. Task A

| Item | Result | Source |
|---|---|---|
| Conventions | `docs/notes/CONVENTIONS.md` is v14 | — |
| Branch | `feature/phu-phase5` from d9947ab (the tip of `feature/phu-phase4`, equal to origin) | — |
| Held-out PHU_E1–E9 | committed before any use, fc6d795; `heldout_5.json`, SHA-256 `9f1efedf…6a346081`. Only spectra and 2D lattice Chern numbers were computed. 1.9 min, 0.3 GB | `make_heldout.py` → `results/log_make_heldout.txt` |
| Phase 4b label code against the stored labels | PHU_F3 (3D n = 5, 512 points) and PHU_S1 (2D n = 6, 576 points): every pair, the orders q⁰, q¹, q²: difference **0.0**; cache hashes match. 4 s | `a_recheck.py` → `results/a_recheck.json` |

**Held-out models** (adjacent gaps, minimum over the gap grid; 2D lattice Chern numbers):

| Model | d | n | Category | Adjacent gaps | Chern numbers |
|---|---|---|---|---|---|
| PHU_E1 | 2 | 4 | normal | 1.729, 1.531, 1.486 | (0, 0, 0, 0) |
| PHU_E2 | 2 | 5 | Chern | 0.618, 0.411, 0.462, 0.617 | (−1, 0, 1, 0, 0) |
| PHU_E3 | 2 | 6 | small gap | 0.433, 0.170, 0.232, 0.043, 0.167 | (0, −1, 1, 0, 0, 0) |
| PHU_E4 | 2 | 6 | Chern | 0.380, 0.359, 0.345, 0.308, 0.429 | (0, 0, 0, 0, −1, 1) |
| PHU_E5 | 3 | 4 | small gap | 0.048, 0.176, 0.193 | — |
| PHU_E6 | 3 | 5 | normal | 0.568, 0.648, 0.329, 1.021 | — |
| PHU_E7 | 3 | 5 | small gap | 0.449, 0.395, 0.471, 0.060 | — |
| PHU_E8 | 3 | 6 | normal | 0.679, 0.520, 0.753, 0.588, 0.587 | — |
| PHU_E9 | 3 | 6 | normal | 0.962, 0.405, 0.535, 0.324, 0.515 | — |

## 2. Task B: the correction label by three routes

**Definition.** The correction label is the order-q² term of S_{νγ}[k, q] with the conserved current j̃[k, q] = ∫₀¹ dλ ∂H[k + (1 − λ)q] at both vertices, minus the Phase 4b label (midpoint current ∂H[k + q/2]), stored as the tensor Y_{ij,hk} symmetric in h, k with Y_{ij,hk} q^h q^k = the order-q² term (the Phase 4b layout).

**Routes** (`correction.py`, `b_labels.py`):
- **B1, exact jets.** The exact series of `labels.py` with the current weight as a parameter. Expanded about k, the order-qⁿ term of the conserved current has weight 1/(n + 1) (from the λ integral), against (½)ⁿ for the midpoint current; in the series this is 1/((|A| + 1)(|C| + 1) A! B! C!) against (½)^{|A|+|C|}/(A! B! C!). The midpoint copy equals `labels.py` exactly (difference 0.0 on every model).
  - **Stored correction label:** the same series evaluated once with the weight difference (conserved minus midpoint). The summand is linear in F and F is linear in the weights, so this equals the difference of the two labels in exact arithmetic.
  - **Why:** the plain difference of the two labels loses digits where the label is much larger than the correction. On PHU_S4 (2D n = 6, Chern) the Phase 4b label reaches 28,822 against 7.4 for the correction, a factor 3,900. The plain difference then differs from B2 by 4.2e−13 (relative to the correction), above the 1e−13 tolerance, and has an imaginary part of 4.9e−13. That difference is 4.4e−16 of the label, i.e. roundoff. Both numbers are reported.
- **B2, closed form** of Appendix B3, both versions (the Im form with (ε^γ − ε^ν)^{−2} and the trace form with e^{γν}), evaluated independently from the H jets.
- **B3, finite q.** Literal summands with the conserved current (λ integral by 12-node Gauss–Legendre) and with the midpoint current, at q = ±t u with t = 0.04, 0.02, 0.01. The part of their difference even in q, divided by 2t², is extrapolated by two Richardson steps.

**Data:** 32 development models, n = 3–6, 2D (n = 3, 4, 5, 6: 4, 6, 5, 5 models) and 3D (3, 3, 4, 2 models); 64 points each (2D N = 8, 3D N = 4); every ordered pair (540 model-pairs: 346 in 2D, 194 in 3D); every (i, j) and every symmetric (h, k): **936,192 values**.

| Check (worst over the 32 models) | Result | Source |
|---|---|---|
| B1 against B2, Im form | **3.4e−15** (relative to the largest correction of the model) | `results/b_labels.json` |
| B1 against B2, trace form | ≤ 3.4e−15 | same |
| B2 Im form against trace form | ≤ 1e−15 | same |
| B1 as a plain difference of the two labels, against B1 | 4.2e−13 relative to the correction (PHU_S4); 4.4e−16 relative to the label | same |
| conserved and midpoint labels at the orders q⁰ and q¹ | identical (0.0), as Appendix B1 implies | same |
| reality of the correction (imaginary part / largest value) | ≤ 5.4e−16 | same |
| i, j antisymmetry | exact (0.0) | same |
| **B3 finite q against B1**, 3 points, every pair, 3 random directions | PHU_M1 (2D n = 3) **1.0e−9**, PHU_M12 (3D n = 4) **9.8e−11**, PHU_F3 (3D n = 5) **1.1e−9** | `results/b_finiteq.json` |
| quadrature: 12 against 24 nodes at t = 0.04 | ≤ 3.4e−16 absolute | same |

The B3 accuracy is what the extrapolation allows. The difference of the two finite-q summands is of order t² times the correction, and each summand carries roundoff of order 1e−16 times the label, which is amplified by 1/t² and by the Richardson weights. Phase 4b's same procedure on the full label gave 1.7e−10 to 2.6e−8.

**The three routes agree.** Run times: labels 22 s, finite q 7 s; peak 0.2 GB.

## 3. Task C: energy-monomial blocks

**Method** (`c_blocks.py`). At fixed projector jets, the energy jets of every band (ε^α, v^α_a = ∂_aε^α, ∂_a∂_bε^α, ∂_a∂_b∂_cε^α) are free variables. H jets are built from them, ∂^A H = Σ_α Σ (Leibniz splits of A) ∂^Bε^α ∂^C P^α, and the B1 series is evaluated on these jets.
- For each pair, one evaluation per variable gives its coefficient, assuming linearity.
- The block model is C = G_1 + Σ_{μ∉{ν,γ}} G_{ε^μ} (ε^μ − ε^ν)/(ε^γ − ε^ν) + Σ_v G_v x_v/(ε^γ − ε^ν), where v runs over every derivative variable of every band.
- It is then **validated at 12 random energy settings**, in which every variable of every band changes by order one and all energies are redrawn. Any quadratic dependence (two velocities, (ε^μ − ε^ν)², a velocity times an energy difference), any other power of ε^γ − ε^ν, or a broken invariance would leave a residual.
- A common scale of all energy jets, and a common shift of every band's energy by the same polynomial in k (which adds a multiple of 𝕀 to H), are checked separately.

**Data:** one model per (d, n), n = 4, 5, 6 (PHU_M5, F1, S1 in 2D; PHU_M12, F3, S6 in 3D), 16 random points each, every ordered pair. The model's own energy jets are the base point; there the synthetic H jets equal the model's to ≤ 1.9e−14, and the label equals the B1 label to ≤ 6.6e−15.

**Block norms** (RMS of the geometric coefficient over points, pairs and components, relative to the RMS of the label; each block summed over its letters and, for μ, over the summed band):

| Block | PHU_M5 | PHU_F1 | PHU_S1 | PHU_M12 | PHU_F3 | PHU_S6 | In the Appendix B4 list |
|---|---|---|---|---|---|---|---|
| 1 | 1.45 | 1.97 | 1.94 | 2.24 | 3.05 | 4.63 | yes |
| (ε^μ − ε^ν)/(ε^γ − ε^ν) | 0.162 | 0.329 | 0.544 | 0.328 | 0.309 | 0.199 | yes |
| v^ν/(ε^γ − ε^ν) | 1.68 | 2.14 | 2.43 | 2.24 | 2.28 | 1.84 | yes (difference form) |
| v^γ/(ε^γ − ε^ν) | 1.68 | 2.14 | 2.43 | 2.24 | 2.28 | 1.84 | yes |
| v^μ/(ε^γ − ε^ν) | 0.148 | 0.332 | 0.381 | 0.342 | 0.284 | 0.177 | yes |
| ∂∂ε^ν/(ε^γ − ε^ν) | 1.78 | 1.52 | 1.62 | 1.99 | 2.06 | 1.75 | yes (difference form) |
| ∂∂ε^γ/(ε^γ − ε^ν) | 1.78 | 1.52 | 1.62 | 1.99 | 2.06 | 1.75 | yes |
| ∂∂ε^μ/(ε^γ − ε^ν) | 7e−16 | 1e−15 | 2e−15 | 1e−15 | 1e−15 | 2e−15 | no: zero |
| ∂∂∂ε of any band | ≤ 8e−16 | ≤ 1e−15 | ≤ 2e−15 | ≤ 1e−15 | ≤ 1e−15 | ≤ 2e−15 | no: zero |

(The v^ν and v^γ norms are equal because the correction changes sign under ν ↔ γ, and so does ε^γ − ε^ν: over all ordered pairs the two blocks have the same norm. The same holds for ∂∂ε^ν and ∂∂ε^γ.)

| Check (worst over the six data sets) | Result |
|---|---|
| validation residual at random energies (block model against the label) | **8.4e−15** |
| common scale of all energy jets (×2, ×0.5) | 0.0 |
| common polynomial shift of all band energies | 4.4e−15 |
| velocity difference relation G_{v^ν} = −(G_{v^γ} + Σ_μ G_{v^μ}) | 2.5e−14 (relative to the largest velocity block) |
| acceleration difference relation G_{∂∂ε^ν} = −G_{∂∂ε^γ} | 1.7e−14 |
| imaginary part | ≤ 1.5e−16 |

**Comparison with Appendix B4: the prediction holds exactly.** The nonzero energy factors are 1, (ε^μ − ε^ν)/(ε^γ − ε^ν), (v^γ_a − v^ν_a)/(ε^γ − ε^ν), (v^μ_a − v^ν_a)/(ε^γ − ε^ν) and (∂_a∂_bε^γ − ∂_a∂_bε^ν)/(ε^γ − ε^ν). There is no factor (ε^γ − ε^ν)^{−2}, no product of two velocities, no ∂∂ε^μ and no third derivative of an energy. **No stop condition** (threshold 1e−10). The letter placement of each energy factor (on i, j, h or k) is resolved at the trace level in Task D.

Run times: pilot (PHU_M5) 0.6 s; all six data sets 33 s; peak 0.5 GB. Outputs: `results/c_blocks.json`; block coefficients in `cache/blocks_<case>.npz` (not committed; SHA-256 in `c_blocks.json`).

## 4. Runs (measured with `/usr/bin/time -l`, one job at a time)

| Run | Planned | Measured | Peak memory |
|---|---|---|---|
| `make_heldout.py` | 5 min, 0.3 GB | 1.9 min | 0.3 GB |
| `a_recheck.py` | 1–2 min | 4 s | 0.2 GB |
| `b_labels.py labels` (pilot PHU_M1 / all 32) | 10–20 min in total | 0.2 s / 22 s | 0.2 GB |
| `b_labels.py finiteq` | (in the above) | 7 s | < 0.1 GB |
| `c_blocks.py` (pilot / all 6) | 10–15 min | 0.6 s / 33 s | 0.5 GB |

The plan overestimated B and C by a large factor: the label code takes 2–5 ms per point (measured in `a_recheck.py`), and batching the energy settings over the point axis keeps C to one call per data set.


---

# Checkpoint 3: the correction in named invariants (Task E) and its validation on development models (Task G)

*Appended 2026-11-22. The canonical result is `studies/phu/phase5/results/translate_3D_n6.json` (SHA-256 `7120bd93…8133f4f7`), frozen in commit 75624c0 before any held-out evaluation. The held-out set PHU_E1–E9 has not been read yet (it is evaluated once, after the complete summand of Task H2 is frozen too).*

## 1. Task D in brief (the trace level, the input of Task E)

- **D1 (fit).** A rule-generated library per block of the B.4 trace shape Tr[P^ν ∂^T P^λ ∂^B P^γ ∂^{T′} P^{λ′}] (letters distributed in every way; energy letters in every placement): 648 / 810 / 864 / 864 / 1,080 / 432 / 432 columns for the blocks 1, (ε^μ − ε^ν), v^ν, v^γ, v^μ, ∂∂ε^ν, ∂∂ε^γ. Reduced to 33 / 36 / 18 / 18 / 12 / 3 / 3 independent columns (3,840–4,320 rows each), frozen (b0d1770, SHA-256 `07b61305…59934861`), then least squares with one pruning pass: 1 / 1 / 3 / 2 / 2 / 2 / 2 terms, residual ≤ 5.5e−15, validation ≤ 1.1e−14 (`d_trace.py library`, `fit` → `d1_library_frozen.json`, `results/d1_fit.json`).
- **D2 (exact).** From the trace form of Appendix B3 and the expansion of Appendix B4: the correction is −(1/6)/(ε^γ − ε^ν) times the projected trace Σ_α Σ_{S⊆{i,h,k}} ∂^Sε^α Im[Tr[P^ν ∂^T P^α P^γ ∂_jP^ν]] (T the letters of {i, h, k} not in S), using that the two terms of the trace form are each other's negative i, j images and are symmetric in h, k. Band selection removes P^ν P^α P^γ and P^ν ∂P^μ P^γ; completeness turns ε^γ, ε^μ into ε^γ − ε^ν, ε^μ − ε^ν. **12 terms**.
- **D1 against D2:** ≤ 2.5e−15 per block. The relations that map one onto the other are the product rule of P^ν P^γ = 0 (for example Tr[P^ν ∂_hP^ν P^γ ∂_jP^ν] = −Tr[P^ν ∂_jP^ν ∂_hP^γ P^ν] after projection, and Tr[P^ν ∂_h∂_kP^ν P^γ ∂_jP^ν] = Tr[P^ν ∂_jP^ν ∂_h∂_kP^γ P^ν] + 2 Tr[P^ν ∂_jP^ν ∂_hP^γ ∂_kP^ν]); `results/d_compare.json` lists every one.
- **Frozen** (7c18a07): `correction_trace_frozen.json`, SHA-256 `5ae7a312…514b63`, in the block form and in the raw-energy schema of `fourth_order/g_formula_frozen.json` (the input of the Phase 4b block code). Against the correction labels: block form ≤ 1.4e−14 on PHU_M1, M12, F3, S1, S6; **5.8e−13 on PHU_S4** (2D n = 6, Chern). There |∂³P| reaches 909 times the largest correction (75–115 times on the other models), so roundoff of the individual traces limits the agreement. The raw-energy schema loses more there (6.5e−11), because energies enter as products of raw energies that cancel by completeness; it is used only as symbolic input, never evaluated for a result.

## 2. Task E: translation into named invariants

**Method.** The frozen trace formula is split into energy blocks by the Phase 4b code (`q2_named/blocks.py`, Phase 4b monomials over (ε^γ − ε^ν)², unchanged). Each block's coefficient is expressed in the Phase 4b ordered named basis C2 (`q2_named/named_columns.py`, unchanged) by the Phase 4b preference-ordered elimination (`translate.translate_block`, unchanged): pivoted elimination in the fixed column order, rational reconstruction with denominators ≤ 1000, accepted at ≤ 1e−11 (`e_translate.py`; the Phase 4b code reads the Phase 5 formula through `frozen5.py`; no Phase 4b file is edited). The 13 monomials containing ε^ν vanish (ratio ≤ 1.0e−16).

| Data set | models | blocks accepted | terms | worst rational residual | time, peak |
|---|---|---|---|---|---|
| 3D n = 4 (pilot) | PHU_M12, M13 | 12/12 | 147 | 2.0e−14 | 2.3 min, 2.1 GB |
| 3D n = 5 | PHU_D6, F3, F4 | 12/12 | 47 | 3.0e−15 | 6.6 min, 2.2 GB |
| 3D n = 6 | PHU_S6 | 12/12 | **47** | 2.5e−15 | 11.4 min, 2.4 GB |

Largest blocks (3D n = 6): factor 1, 1,395 columns → 118 kept, 4,928 rows; (ε^μ − ε^ν), 2,073 → 336 kept, 7,296 rows.

**Universality in n** (`e_translate.py universal` → `results/e_universal.json`, 29 s):
- 3D n = 5 and 3D n = 6: **identical term by term in all 12 blocks**.
- 3D n = 4 differs in the two count-4 blocks (24 and 103 terms against 13 and 14). Those n = 4 forms fail on 3D n = 6 (relative residuals 0.0030 and 1.12): they use relations that hold only with two bands outside the pair. Not used.
- The canonical (3D n = 6) form reproduces every block on 3D n = 4, 5, 6 and 2D n = 4, 5, 6: worst 3.1e−15. No block vanishes in 2D.
- No block needed a column outside C2 (no inverse-metric, normal-frame or velocity-inserted column).

**Term counts** (canonical form, 47 terms; the commit message of 75624c0 says 43, which omitted the four acceleration terms): per block 13 (factor 1), 14 ((ε^μ − ε^ν)/(ε^γ − ε^ν)), 2 + 4 (v^γ), 2 + 1 (v^μ), 3 + 4 (v^ν), 1 + 1 + 1 + 1 (accelerations). By state content (distinct bands of a term, summed bands included): **20 two-state, 22 three-state, 5 four-state**. By item of the C2 order: 18 g, Ω of pairs and products (item 2), 5 parts of C (T^{νγ}, Im[𝒯^{νγ}]), 5 triples, 5 loop traces (J4, J6), 14 internal band sums.

## 3. The result, pair-resolved

The correction (conserved minus midpoint current) to the order-q² term of the (ν, γ) summand S_{νγ}, contracted with q^h q^k (Einstein sum over h, k), is **the sum of every term below, times q^h q^k**. ν is occupied, γ unoccupied; μ runs over the bands other than ν, γ; σ, τ are internal sums with their exclusions written out. Every i, j partner is written as its own term; a term whose partner equals minus itself is written once with twice the coefficient (6 cases). "Tr[e e e]" is the triple, "Tr[e e ∂e]" the three-point loop J6, "Tr[∂e ∂e]" the two-point loop J4, "Tr[e e e e]" the four-point loop J7 (no names yet; conventions Section 3b). Every term is real. Velocities and accelerations are grouped as differences (form (b) of `results/h1_written.md`); the per-monomial form (a), addable term by term to the Phase 4b blocks, is in the same file.

**Energy factor 1** (no energy factor)

  − 1/24 ∂_h∂_kΩ^{νγ}_{ij}
  − 1/24 g^ν_{hi} Ω^{νγ}_{jk}
  + 1/24 g^ν_{hj} Ω^{νγ}_{ik}
  − 1/12 g^ν_{hk} Ω^{νγ}_{ij}
  − 1/24 Ω^ν_{hi} g^{νγ}_{jk}
  + 1/24 Ω^ν_{hj} g^{νγ}_{ik}
  − 1/8 g^γ_{hi} Ω^{νγ}_{jk}
  + 1/8 g^γ_{hj} Ω^{νγ}_{ik}
  + 1/24 Ω^γ_{hi} g^{νγ}_{jk}
  − 1/24 Ω^γ_{hj} g^{νγ}_{ik}
  + 1/12 Im[Tr[∂_h e^{γν}_i ∂_k e^{νγ}_j]]
  − 1/12 Im[Tr[∂_h e^{γν}_j ∂_k e^{νγ}_i]]
  + 1/12 Σ_{σ∉{ν,γ}} Re[∂_hTr[e^{νγ}_i e^{γσ}_j e^{σν}_k]]
  − 1/12 Σ_{σ∉{ν,γ}} Re[∂_hTr[e^{νγ}_j e^{γσ}_i e^{σν}_k]]
  − 1/12 Σ_{σ∉{ν,γ}} Re[∂_iTr[e^{νγ}_j e^{γσ}_h e^{σν}_k]]
  + 1/12 Σ_{σ∉{ν,γ}} Re[∂_jTr[e^{νγ}_i e^{γσ}_h e^{σν}_k]]
  − 1/12 Σ_{σ∉{ν,γ}} Re[Tr[e^{νγ}_i e^{γσ}_h ∂_j e^{σν}_k]]
  + 1/12 Σ_{σ∉{ν,γ}} Re[Tr[e^{νγ}_j e^{γσ}_h ∂_i e^{σν}_k]]
  + 1/12 Σ_{σ∉{ν,γ}} Re[Tr[e^{νσ}_h e^{σγ}_i ∂_k e^{γν}_j]]
  − 1/12 Σ_{σ∉{ν,γ}} Re[Tr[e^{νσ}_h e^{σγ}_j ∂_k e^{γν}_i]]
  + 1/12 Σ_{σ∉{ν,γ}} Re[Tr[e^{νσ}_h e^{σγ}_k ∂_i e^{γν}_j]]
  − 1/12 Σ_{σ∉{ν,γ}} Re[Tr[e^{νσ}_h e^{σγ}_k ∂_j e^{γν}_i]]
  − 1/12 Σ_{σ∉{ν,γ}} Σ_{τ∉{ν,γ,σ}} Im[Tr[e^{νγ}_i e^{γσ}_h e^{στ}_j e^{τν}_k]]
  + 1/12 Σ_{σ∉{ν,γ}} Σ_{τ∉{ν,γ,σ}} Im[Tr[e^{νγ}_j e^{γσ}_h e^{στ}_i e^{τν}_k]]

**Energy factor (ε^μ − ε^ν)/(ε^γ − ε^ν)**, summed over μ ∉ {ν, γ}

  − 1/24 Σ_{μ∉{ν,γ}} ((ε^μ − ε^ν)/(ε^γ − ε^ν)) g^{νγ}_{hi} Ω^{νμ}_{jk}
  + 1/24 Σ_{μ∉{ν,γ}} ((ε^μ − ε^ν)/(ε^γ − ε^ν)) g^{νγ}_{hj} Ω^{νμ}_{ik}
  − 1/24 Σ_{μ∉{ν,γ}} ((ε^μ − ε^ν)/(ε^γ − ε^ν)) g^{νγ}_{hi} Ω^{γμ}_{jk}
  + 1/24 Σ_{μ∉{ν,γ}} ((ε^μ − ε^ν)/(ε^γ − ε^ν)) g^{νγ}_{hj} Ω^{γμ}_{ik}
  + 1/8 Σ_{μ∉{ν,γ}} ((ε^μ − ε^ν)/(ε^γ − ε^ν)) Ω^{νγ}_{hi} g^{νμ}_{jk}
  − 1/8 Σ_{μ∉{ν,γ}} ((ε^μ − ε^ν)/(ε^γ − ε^ν)) Ω^{νγ}_{hj} g^{νμ}_{ik}
  − 1/8 Σ_{μ∉{ν,γ}} ((ε^μ − ε^ν)/(ε^γ − ε^ν)) Ω^{νγ}_{hi} g^{γμ}_{jk}
  + 1/8 Σ_{μ∉{ν,γ}} ((ε^μ − ε^ν)/(ε^γ − ε^ν)) Ω^{νγ}_{hj} g^{γμ}_{ik}
  − 1/6 Σ_{μ∉{ν,γ}} ((ε^μ − ε^ν)/(ε^γ − ε^ν)) Re[∂_hTr[e^{νγ}_i e^{γμ}_j e^{μν}_k]]
  + 1/6 Σ_{μ∉{ν,γ}} ((ε^μ − ε^ν)/(ε^γ − ε^ν)) Re[∂_hTr[e^{νγ}_j e^{γμ}_i e^{μν}_k]]
  − 1/12 Σ_{μ∉{ν,γ}} ((ε^μ − ε^ν)/(ε^γ − ε^ν)) Re[∂_hTr[e^{νγ}_i e^{γμ}_k e^{μν}_j]]
  + 1/12 Σ_{μ∉{ν,γ}} ((ε^μ − ε^ν)/(ε^γ − ε^ν)) Re[∂_hTr[e^{νγ}_j e^{γμ}_k e^{μν}_i]]
  − 1/12 Σ_{μ∉{ν,γ}} ((ε^μ − ε^ν)/(ε^γ − ε^ν)) Re[Tr[e^{νγ}_i e^{γμ}_h ∂_k e^{μν}_j]]
  + 1/12 Σ_{μ∉{ν,γ}} ((ε^μ − ε^ν)/(ε^γ − ε^ν)) Re[Tr[e^{νγ}_j e^{γμ}_h ∂_k e^{μν}_i]]
  + 1/12 Σ_{μ∉{ν,γ}} ((ε^μ − ε^ν)/(ε^γ − ε^ν)) Re[Tr[e^{νγ}_i e^{γμ}_j ∂_h e^{μν}_k]]
  − 1/12 Σ_{μ∉{ν,γ}} ((ε^μ − ε^ν)/(ε^γ − ε^ν)) Re[Tr[e^{νγ}_j e^{γμ}_i ∂_h e^{μν}_k]]
  − 1/6 Σ_{μ∉{ν,γ}} ((ε^μ − ε^ν)/(ε^γ − ε^ν)) Re[Tr[e^{νμ}_h e^{μγ}_i ∂_k e^{γν}_j]]
  + 1/6 Σ_{μ∉{ν,γ}} ((ε^μ − ε^ν)/(ε^γ − ε^ν)) Re[Tr[e^{νμ}_h e^{μγ}_j ∂_k e^{γν}_i]]
  − 1/12 Σ_{μ∉{ν,γ}} ((ε^μ − ε^ν)/(ε^γ − ε^ν)) Re[Tr[e^{νμ}_i e^{μγ}_h ∂_k e^{γν}_j]]
  + 1/12 Σ_{μ∉{ν,γ}} ((ε^μ − ε^ν)/(ε^γ − ε^ν)) Re[Tr[e^{νμ}_j e^{μγ}_h ∂_k e^{γν}_i]]
  + 1/6 Σ_{μ∉{ν,γ}} ((ε^μ − ε^ν)/(ε^γ − ε^ν)) Σ_{σ∉{ν,γ,μ}} Im[Tr[e^{νγ}_i e^{γμ}_h e^{μσ}_j e^{σν}_k]]
  − 1/6 Σ_{μ∉{ν,γ}} ((ε^μ − ε^ν)/(ε^γ − ε^ν)) Σ_{σ∉{ν,γ,μ}} Im[Tr[e^{νγ}_j e^{γμ}_h e^{μσ}_i e^{σν}_k]]
  + 1/12 Σ_{μ∉{ν,γ}} ((ε^μ − ε^ν)/(ε^γ − ε^ν)) Σ_{σ∉{ν,γ,μ}} Im[Tr[e^{νγ}_i e^{γμ}_j e^{μσ}_h e^{σν}_k]]
  − 1/12 Σ_{μ∉{ν,γ}} ((ε^μ − ε^ν)/(ε^γ − ε^ν)) Σ_{σ∉{ν,γ,μ}} Im[Tr[e^{νγ}_j e^{γμ}_i e^{μσ}_h e^{σν}_k]]
  − 1/6 Σ_{μ∉{ν,γ}} ((ε^μ − ε^ν)/(ε^γ − ε^ν)) Σ_{σ∉{ν,γ,μ}} Im[Tr[e^{νγ}_i e^{γσ}_h e^{σμ}_j e^{μν}_k]]
  + 1/6 Σ_{μ∉{ν,γ}} ((ε^μ − ε^ν)/(ε^γ − ε^ν)) Σ_{σ∉{ν,γ,μ}} Im[Tr[e^{νγ}_j e^{γσ}_h e^{σμ}_i e^{μν}_k]]
  − 1/12 Σ_{μ∉{ν,γ}} ((ε^μ − ε^ν)/(ε^γ − ε^ν)) Σ_{σ∉{ν,γ,μ}} Im[Tr[e^{νγ}_i e^{γσ}_h e^{σμ}_k e^{μν}_j]]
  + 1/12 Σ_{μ∉{ν,γ}} ((ε^μ − ε^ν)/(ε^γ − ε^ν)) Σ_{σ∉{ν,γ,μ}} Im[Tr[e^{νγ}_j e^{γσ}_h e^{σμ}_k e^{μν}_i]]

**(v^γ_h − v^ν_h)/(ε^γ − ε^ν)**

  − 1/12 ((v^γ_h − v^ν_h)/(ε^γ − ε^ν)) ∂_kΩ^{νγ}_{ij}
  + 1/6 ((v^γ_h − v^ν_h)/(ε^γ − ε^ν)) Σ_{σ∉{ν,γ}} Re[Tr[e^{νγ}_i e^{γσ}_j e^{σν}_k]]
  − 1/6 ((v^γ_h − v^ν_h)/(ε^γ − ε^ν)) Σ_{σ∉{ν,γ}} Re[Tr[e^{νγ}_j e^{γσ}_i e^{σν}_k]]

**(v^γ_i − v^ν_i)/(ε^γ − ε^ν)**

  + 1/36 ((v^γ_i − v^ν_i)/(ε^γ − ε^ν)) ∂_hΩ^{νγ}_{jk}
  − 1/36 ((v^γ_j − v^ν_j)/(ε^γ − ε^ν)) ∂_hΩ^{νγ}_{ik}
  − 1/12 ((v^γ_i − v^ν_i)/(ε^γ − ε^ν)) T^{νγ}_{hjk}
  + 1/12 ((v^γ_j − v^ν_j)/(ε^γ − ε^ν)) T^{νγ}_{hik}
  + 1/36 ((v^γ_i − v^ν_i)/(ε^γ − ε^ν)) Im[𝒯^{νγ}_{h,jk}]
  − 1/36 ((v^γ_j − v^ν_j)/(ε^γ − ε^ν)) Im[𝒯^{νγ}_{h,ik}]
  − 1/12 ((v^γ_i − v^ν_i)/(ε^γ − ε^ν)) Σ_{σ∉{ν,γ}} Re[Tr[e^{νγ}_j e^{γσ}_h e^{σν}_k]]
  + 1/12 ((v^γ_j − v^ν_j)/(ε^γ − ε^ν)) Σ_{σ∉{ν,γ}} Re[Tr[e^{νγ}_i e^{γσ}_h e^{σν}_k]]

**(v^μ_h − v^ν_h)/(ε^γ − ε^ν)**

  − 1/6 Σ_{μ∉{ν,γ}} ((v^μ_h − v^ν_h)/(ε^γ − ε^ν)) Re[Tr[e^{νγ}_i e^{γμ}_j e^{μν}_k]]
  + 1/6 Σ_{μ∉{ν,γ}} ((v^μ_h − v^ν_h)/(ε^γ − ε^ν)) Re[Tr[e^{νγ}_j e^{γμ}_i e^{μν}_k]]
  − 1/6 Σ_{μ∉{ν,γ}} ((v^μ_h − v^ν_h)/(ε^γ − ε^ν)) Re[Tr[e^{νγ}_i e^{γμ}_k e^{μν}_j]]
  + 1/6 Σ_{μ∉{ν,γ}} ((v^μ_h − v^ν_h)/(ε^γ − ε^ν)) Re[Tr[e^{νγ}_j e^{γμ}_k e^{μν}_i]]

**(v^μ_i − v^ν_i)/(ε^γ − ε^ν)**

  + 1/6 Σ_{μ∉{ν,γ}} ((v^μ_i − v^ν_i)/(ε^γ − ε^ν)) Re[Tr[e^{νγ}_j e^{γμ}_h e^{μν}_k]]
  − 1/6 Σ_{μ∉{ν,γ}} ((v^μ_j − v^ν_j)/(ε^γ − ε^ν)) Re[Tr[e^{νγ}_i e^{γμ}_h e^{μν}_k]]

**(∂_h∂_iε^γ − ∂_h∂_iε^ν)/(ε^γ − ε^ν)**

  + 1/12 ((∂_h∂_iε^γ − ∂_h∂_iε^ν)/(ε^γ − ε^ν)) Ω^{νγ}_{jk}
  − 1/12 ((∂_h∂_jε^γ − ∂_h∂_jε^ν)/(ε^γ − ε^ν)) Ω^{νγ}_{ik}

**(∂_h∂_kε^γ − ∂_h∂_kε^ν)/(ε^γ − ε^ν)**

  − 1/12 ((∂_h∂_kε^γ − ∂_h∂_kε^ν)/(ε^γ − ε^ν)) Ω^{νγ}_{ij}

**Literal check** of exactly the terms above (raw traces, every (h, k)) against the correction labels contracted with random u^h u^k: PHU_F3 6.1e−15, PHU_S6 6.1e−15, PHU_S3 (2D n = 6, Chern) 9.7e−14; form (a): 9.3e−15, 6.6e−15, 1.6e−13 (`h1_present.py`). Form (b) holding confirms, for the named coefficients, the difference relations of Task C: the v^ν block equals minus the v^γ block minus the μ-sum of the v^μ blocks (the Im[𝒯^{νγ}] term of the v^ν_h block is absorbed by the three-band form of the torsion), and the ∂∂ε^ν blocks equal minus the ∂∂ε^γ blocks.

**What enters, in words.** Every term with an acceleration is Ω^{νγ} times (∂∂ε^γ − ∂∂ε^ν). One velocity comes with ∂Ω^{νγ}, T^{νγ}, Im[𝒯^{νγ}] or the real part of a triple (with a unit-weight σ sum for v^γ − v^ν, with the explicit μ for v^μ − v^ν). With no energy factor: ∂∂Ω^{νγ}, products of g and Ω of ν, γ and the pair, the two-point loop J4, unit-weight σ sums of ∂(triple) and J6 traces, and one double internal sum of J7. With (ε^μ − ε^ν)/(ε^γ − ε^ν): products of the pair forms g^{νγ}, Ω^{νγ} with g, Ω of the pairs (ν, μ) and (γ, μ), ∂(triple), J6 traces, and J7 with a σ sum. There is no single-state form beyond g, Ω (no T^ν, kurtosis tensor or 𝓡), no derivative of g^{νγ}, no real torsion and no product of two velocities.

**Computational forms (option C; NOT invariants)** (`h1_forms.py` → `results/h1_forms.json`; each checked as a complex trace, 12 random letter and band choices, PHU_S6 and PHU_S1: worst 6.2e−15):
- the double internal sum: Σ_{σ∉{ν,γ}} Σ_{τ∉{ν,γ,σ}} Tr[e^{νγ}_i e^{γσ}_h e^{στ}_j e^{τν}_k] = Σ_{σ∉{ν,γ}} Tr[e^{νγ}_i e^{γσ}_h P^σ ∂_jP^σ (𝕀 − P^ν − P^γ − P^σ) ∂_kP^ν P^ν];
- the σ sums next to the weighted μ: Σ_{σ∉{ν,γ,μ}} Tr[e^{νγ}_i e^{γμ}_h e^{μσ}_j e^{σν}_k] = Tr[e^{νγ}_i e^{γμ}_h P^μ ∂_jP^μ (𝕀 − P^ν − P^γ − P^μ) ∂_kP^ν P^ν], and Σ_{σ∉{ν,γ,μ}} Tr[e^{νγ}_i e^{γσ}_h e^{σμ}_j e^{μν}_k] = Tr[e^{νγ}_i P^γ ∂_hP^γ (𝕀 − P^ν − P^γ − P^μ) ∂_jP^μ P^μ e^{μν}_k];
- the energy-weighted μ sums: Σ_{μ∉{ν,γ}} (ε^μ − ε^ν) Q^{νμ}_{jk} = −Tr[P^ν ∂_kP^ν (𝕀 − P^ν − P^γ)(H − ε^ν) ∂_jP^ν P^ν], the same with γ in place of ν (g = Re[Q], Ω = −2 Im[Q]); Σ_{μ∉{ν,γ}} (ε^μ − ε^ν) Tr[e^{νμ}_h e^{μγ}_i ∂_k e^{γν}_j] = Tr[P^ν ∂_hP^ν (𝕀 − P^ν − P^γ)(H − ε^ν) ∂_iP^γ P^γ ∂_k e^{γν}_j], and the same with h and i exchanged;
- unit-weight single sums: Σ_{σ∉{ν,γ}} Tr[e^{νγ}_i e^{γσ}_j e^{σν}_k] = Tr[e^{νγ}_i P^γ ∂_jP^γ (𝕀 − P^ν − P^γ) ∂_kP^ν P^ν] (so ∂ of the triple sum is ∂ of this trace); Σ_{σ∉{ν,γ}} Tr[e^{νσ}_h e^{σγ}_i ∂_k e^{γν}_j] = Tr[P^ν ∂_hP^ν (𝕀 − P^ν − P^γ) ∂_iP^γ P^γ ∂_k e^{γν}_j].
- **No single-trace collapsed form** for the weighted sums of ∂(triple) and of J6 traces whose derivative sits on a link of μ (the derivative acts on P^μ), the unit-weight J6 sums with the derivative on the σ link, and the velocity-weighted v^μ sums (they would need Σ_μ P^μ ∂H P^μ). These stay as explicit internal sums.

**Band-summed.** Σ_{ν∈occ} Σ_{γ∉occ} of the pair-resolved correction, term by term. The orientation rule holds by construction: an unoccupied band enters only as the γ of an (occupied ν, unoccupied γ) pair; μ, σ, τ are internal sums over all other bands, regardless of occupation (option C).

## 4. Task G, development models

| Check | Result | Source |
|---|---|---|
| pointwise, 25 development models (n = 4, 5, 6; 2D, 3D; normal, Chern, small gap), every ordered pair, 12 random letter assignments, 16 random points | pair-resolved ≤ **1.8e−13** (worst PHU_D3, 2D n = 5, Chern; relative L2 ≤ 1.4e−13) | `results/g_pointwise_correction.json` |
| band-summed, every occupation pattern with 1–3 occupied bands (non-adjacent included) | ≤ **1.7e−13** | same |
| finite q (literal conserved minus midpoint summand, 12-node Gauss–Legendre; q = ±t u, t = 0.04, 0.02, 0.01; two Richardson steps) | PHU_F3 1.9e−10, PHU_S3 (Chern) 1.1e−8, PHU_S6 3.2e−10 (limited by the finite differences) | `results/g_finiteq_correction.json` |
| universality: one coefficient per summed band μ (ranked by energy), n = 6, 68 columns, 1,200 rows | deviation from the tied coefficients ≤ **9.3e−14**, residual 2.1e−15 | `results/g_universality_correction.json` |
| reality and symmetry, each of the 47 terms with its images | real by construction (Re or Im of each trace); i, j antisymmetry ≤ 3.8e−16, h, k symmetry ≤ 9.2e−16; **no term fails** (each i, j partner group is real and antisymmetric by itself) | `results/g_symmetry_correction.json` |
| held-out PHU_E1–E9 | not yet evaluated (once, after H2 is frozen) | — |

Run times: pointwise 8.3 min (2.0 GB), finite q 3.1 min, universality 9 s, symmetry 4 s, written form 11 s, computational forms 0.1 s. Swap stayed at 8.9 GB throughout.

## 5. H2 (the complete conserved-current summand) — status

The Phase 4b run and this run kept **the same pivot columns in all 12 shared blocks**, so the canonical form of (Phase 4b + correction) is their term-by-term sum (`h2_combine.py` → `results/h2_complete.json`, 0.1 s): **76 terms**. Of the 76 Phase 4b terms, **3 cancel**: ⅛ g^γ_{hi} Ω^{νγ}_{jk} (no energy factor) and the pair −⅛ ((ε^μ − ε^ν)/(ε^γ − ε^ν)) Ω^{νγ}_{hi} (g^{νμ}_{jk} − g^{γμ}_{jk}) (Phase 4b §1.1 written form); 41 change their coefficient, 32 are unchanged (including every Phase 4b block without a correction: the two-velocity blocks, (ε^μ − ε^ν)², the four-state block), and 3 terms are new. Against the labels with the conserved current at both vertices (B1, 25 development models, as the pointwise check above): pair-resolved ≤ **2.4e−15**, band-summed ≤ **2.7e−15** (`results/g_pointwise_complete.json`; 15.0 min, 1.9 GB). The complete summand is frozen with this commit; the single held-out evaluation of both results follows.
