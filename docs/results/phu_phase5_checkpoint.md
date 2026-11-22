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
