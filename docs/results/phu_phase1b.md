# Phase 1b results: normal frame, rank-4 identities, C = +1 coverage

## Conventions v14 note (2026-11-05)

In this file Λ_{a,ijk} (comma; code `Lambda`) means Re[Q_{a,ijk}] and Λ̃_{a,ijk} (code `Lambda_tilde`) means −2Im[Q_{a,ijk}]. Both names are retired in v14. The translation is Re[Q_{a,ijk}] = Λ_aijk + ¾(∂_(i ∂_j g_k)a − ∂_a ∂_(i g_jk)) and −2Im[Q_{a,ijk}] = −2(2∂_(a T_ijk) − ∂_a T_ijk + ¼∂_(i ∂_j Ω_k)a − 3g_(ij Ω_k)a), where Λ_aijk = Re[Q_(a,ijk)] is the kurtosis tensor (no comma).

C_{aijk} (written C_{ai,jk} in the conventions up to v13) is renamed 𝓡_{ai,jk}, the intrinsic ambient curvature, and g̃_{b′d′} is δ_{b′d′}.

Every number in this file is unchanged (`docs/results/phu_conventions_v14_migration.md`). The text below is left as written.

*Branch `feature/phu-phase1b`, 2026-10-22. Exploratory work in the user's lane, not a ticket.
macOS 15.2 (arm64), Python 3.12.7, NumPy 2.5.4. Code written with Claude Code (Opus 5.5)
under the user's direction; disclose as AI-tool use per the course rules. Notation follows
`docs/notes/CONVENTIONS.md` v3: square brackets only for function arguments, indices written out.*

**Scope.** Two-band systems and single-state (one-projector) quantum geometry. Checks with
one projector embedded in CP^{n−1} (the lowest band of a random n × n Hamiltonian, n = 3, 4)
are called **embedding checks**. The blind rule is unchanged: manuscript Eqs. (13), (15)
and (18) were not looked at, reconstructed or used.

**Sources.** Every number below names its script and output file. Scripts are in
`studies/phu/rank4/` unless stated otherwise:
- `identities.py` → `results/identities.json`, with the tables rendered by `summarize.py`
  into `results/summary.md`;
- `normal_frame_checks.py` → `results/normal_frame_checks.json`;
- `phase1_components.py` → `results/phase1_components.json`;
- `studies/phu/q2_hall/eval_chern_plus.py` → `studies/phu/q2_hall/results/chern_plus_eval.json`.

**Error measures.**
- For identities: relative L² error per component,
  ‖LHS − RHS‖/max(‖LHS‖, ‖RHS‖), over all grid points. Wherever g⁻¹ appears, only points
  with det[g] > 5% of its median are used (plus a rank floor, see §2), and the masked
  fraction is reported.
- An *independent component* is (a, ijk) with ijk sorted: 8 in 2D, 30 in 3D. For expressions
  whose right side is not manifestly symmetric in ijk, the maximum over all orderings is reported.
- Grids: 64 × 64 in 2D, 16³ in 3D. All objects come from exact projector jets; nothing is
  differentiated numerically. ∂_iΓ^b_jk = g^{bc}(∂_iΓ_{c,jk} − ∂_ig_{cd}Γ^d_jk).

## 1. Headline

- **The Λ̃ identity (I4) holds for every tested projector** (`identities.json`, `I4`). That
  covers two-band models in 2D and 3D and the CP² and CP³ embedding checks, to ≤ 3.7e−14
  per component:

  Λ̃_{a,ijk} = ∂_aT_ijk − (∂_iT_jka + ∂_jT_kia + ∂_kT_ija) + (1/6)(∂_i∂_jΩ_ak + ∂_j∂_kΩ_ai + ∂_k∂_iΩ_aj) − 2(g_ijΩ_ak + g_jkΩ_ai + g_kiΩ_aj).

  The eight Phase 1 Λ̃ relations are exactly its 2D components, with identical rational
  coefficients (`phase1_components.json`: all 8 `agree = true`).
- **The Λ identity (I1) holds for every tested projector,** to ≤ 1.7e−16:
  Λ_{a,ijk} = ∂_iΓ_{a,jk} − ½Tr[∂_a∂_iP ∂_j∂_kP]. So does the relation
  Λ_{a,ijk} − Λ_{i,ajk} = ∂_iΓ_{a,jk} − ∂_aΓ_{i,jk}, to ≤ 5.1e−16.
- **Manuscript Eq. (10), as printed, does not equal Λ_{a,ijk}** (residual of order 1).
  Adding −C_{aijk} closes it to ≤ 1.7e−15, for two bands and on the embedding checks.
- **Manuscript Eq. (11), as printed,** with K^{a′}_ic read in the last term, does not equal
  Λ̃_{a,ijk}.
  - Two bands: adding C̃_{a,ijk} closes it to ≤ 3.1e−13.
  - Embedding checks: further terms are needed. The derived form L11 holds everywhere, to ≤ 3.7e−14.
- **The two-band forms of Q.4 hold on all 14 two-band 2D models and fail on the embedding
  checks, as expected.** That includes the mask-free P1 and P2, and R_xyxy/det[g] = 4.
- **The frozen Phase 1 Hall q_x² formula holds on three fresh C = +1 models** (one small
  gap), with no refit: ≤ 1.3e−14.

## 2. Task A and new code

- **Conventions sheet** (`docs/notes/CONVENTIONS.md` v3, its own commit 027598c):
  - the bracket rule, applied to every formula;
  - citations written in words;
  - the normal-frame entries of manuscript Eqs. (7)–(9), including the mixed and normal
    Berry curvatures Ω̃_{aa′} and Ω^⊥_{a′b′};
  - the two-band statement W = {0}, with ∂_i∂_jP = Γ^b_ij∂_bP − 2g_ij(P − Q);
  - the inverse-metric masking rule.
- **The collaborator:** `git fetch` on 2026-10-22 showed no new commits on
  `feature/two-band-workflow`. A separate branch of his,
  `feature/framework-examples-2026-10-21`, exists; it was not merged.
- **`src/qgeom/geometry/normal_bundle.py`** (new). It provides:
  - the frame of the specification's Q.0. The |a′⟩ come from real orthonormalization
    (Householder QR, equivalent to Gram–Schmidt up to an O(2n − 4) rotation) of
    (Re[⟨e_m|w⟩], Im[⟨e_m|w⟩]) after u_x and u_y;
  - the trace-defined g̃_{a′b′}, K^{a′}_ij, Ω̃_{aa′} and Ω^⊥_{a′b′};
  - the frame sums F1–F6 and their frame-free forms;
  - F0, the block decomposition and B2.
- **Inverse metric.** `inverse_metric` masks det[g] ≤ 5% of the median. It also masks
  det[g] ≤ 1e−8 × (median Tr[g]/d)^d, so that a metric of deficient rank is never inverted.
  For two-band models in 3D, rank g ≤ 2 everywhere; the test
  `test_three_dimensional_two_band_metric_has_rank_two` checks this.

## 3. Normal frame checks (Task B)

Embedding checks on 64 × 64 grids (`normal_frame_checks.json`). Each row gives the maximum
over the four models (n = 3 seeds 31, 32; n = 4 seeds 41, 42); the masked fraction is
1.3–7.8%.

| Check | Result |
|---|---|
| Re[⟨a′\|b′⟩] − δ_{a′b′} (max abs) | ≤ 2.7e−15 |
| ⟨a′\|V⟩ (max abs) | ≤ 7.8e−16 |
| manuscript Eq. (9): Tr[N_{a′}∂_bP] (max abs) | ≤ 2.3e−15 |
| g̃_{a′b′} − δ_{a′b′} (max abs) | ≤ 3.8e−15 |
| F1, F2, F4, F5, F6: frame sum vs frame-free (max abs / max) | ≤ 1.4e−13 |
| F3: frame sum vs frame-free | ≤ 2.8e−12 (EMB_n4_s41, gap 0.064) |
| a′-sums under random eigenvector phases | ≤ 6.1e−15 |
| a′-sums under a random O(2n − 4) frame rotation | ≤ 2.5e−15 |
| F0 for a random off-diagonal Hermitian X | ≤ 5.5e−14 |
| block decomposition of ∂_i∂_jP | ≤ 6.2e−15 |
| **counter-test:** the states i\|a′⟩ satisfy manuscript Eq. (8) but Tr[N_{ia′}∂_bP] = Ω̃_{ba′} | agreement ≤ 1.0e−15; max\|Tr[N_{ia′}∂_bP]\| = 1.8–5.5 |

The counter-test shows that manuscript Eq. (9) is an independent condition: Eq. (8) alone
does not fix the frame.

**Two bands** (H1 and QWZ with m = 1). The frame is empty (W = {0}), and every frame-free
sum F1–F6 vanishes to ≤ 1.7e−14 of its natural scale. B2,
∂_i∂_jP = Γ^b_ij∂_bP − 2g_ij(P − Q), holds to ≤ 4.9e−15.

## 4. Identity verification (Task C)

**Models** (`identities.json`, `diagnostics`):
- **Two-band 2D:** H1–H6, PHU_X1–X6, PHU_P1 (fresh, C = +1) and Qi–Wu–Zhang at m = 1.
- **Two-band 3D:** two random models (seeds 301, 302).
- **Embedding checks, 2D:** CP² with seeds 31, 32; CP³ with seeds 41, 42.

### 4.1 Per component, 2D (maximum over models; `results/summary.md`)

**Two-band (14 models):**

| (a, ijk) | I4 | I1 | L10 | L11 | Eq. (10) printed | Eq. (10) − C | Eq. (11) printed | Eq. (11) + C̃ | Q.4 Λ form | Q.4 Λ̃ form |
|---|---|---|---|---|---|---|---|---|---|---|
| x,xxx | 6.7e−15 | 4.0e−17 | 2.6e−16 | 7.3e−15 | 5.1e−01 | 4.4e−16 | 2.3e−13 | 2.3e−13 | 4.4e−16 | 1.7e−12 |
| x,xxy | 5.2e−16 | 7.8e−17 | 3.3e−16 | 8.8e−16 | 5.5e−01 | 9.1e−16 | 1.4e+00 | 2.0e−14 | 9.1e−16 | 4.3e−14 |
| x,xyy | 5.8e−16 | 1.2e−16 | 1.0e−15 | 1.8e−15 | 1.4e+00 | 1.5e−15 | 6.3e−01 | 2.9e−14 | 1.5e−15 | 7.9e−14 |
| x,yyy | 3.3e−16 | 6.2e−17 | 2.7e−16 | 2.6e−16 | 3.4e−01 | 6.9e−16 | 4.6e−01 | 1.9e−14 | 6.9e−16 | 2.4e−14 |
| y,xxx | 3.6e−16 | 7.4e−17 | 2.8e−16 | 2.8e−16 | 3.5e−01 | 1.2e−15 | 4.4e−01 | 2.0e−14 | 1.2e−15 | 2.5e−14 |
| y,xxy | 4.1e−16 | 1.1e−16 | 1.0e−15 | 1.4e−15 | 1.3e+00 | 1.7e−15 | 6.3e−01 | 1.6e−14 | 1.7e−15 | 2.3e−13 |
| y,xyy | 5.4e−16 | 7.9e−17 | 3.4e−16 | 8.0e−16 | 5.5e−01 | 4.7e−16 | 1.5e+00 | 5.4e−14 | 4.7e−16 | 1.7e−13 |
| y,yyy | 6.9e−15 | 4.3e−17 | 2.5e−16 | 7.3e−15 | 4.6e−01 | 6.7e−16 | 3.1e−13 | 3.1e−13 | 6.7e−16 | 5.1e−13 |

**Embedding checks (4 models):**

| (a, ijk) | I4 | I1 | L10 | L11 | Eq. (10) printed | Eq. (10) − C | Eq. (11) printed | Eq. (11) + C̃ | Q.4 Λ form | Q.4 Λ̃ form |
|---|---|---|---|---|---|---|---|---|---|---|
| x,xxx | 8.1e−15 | 2.7e−17 | 3.9e−16 | 8.2e−15 | 5.3e−01 | 5.3e−16 | 5.1e−01 | 5.1e−01 | 1.6e−01 | 6.9e−01 |
| x,xxy | 5.2e−16 | 5.3e−17 | 2.4e−16 | 8.3e−16 | 3.4e−01 | 4.1e−16 | 1.6e+00 | 5.4e−01 | 6.5e−02 | 5.3e−01 |
| x,xyy | 4.5e−16 | 1.2e−16 | 6.2e−16 | 6.9e−16 | 8.8e−01 | 8.9e−16 | 6.0e−01 | 6.0e−01 | 2.6e−01 | 5.1e−01 |
| x,yyy | 4.2e−16 | 1.0e−16 | 2.4e−16 | 5.1e−16 | 3.5e−01 | 3.1e−16 | 3.5e−01 | 1.9e−01 | 4.4e−02 | 2.6e−01 |
| y,xxx | 4.6e−16 | 5.3e−17 | 2.1e−16 | 2.9e−16 | 6.1e−01 | 3.3e−16 | 5.3e−01 | 3.3e−01 | 4.9e−02 | 3.3e−01 |
| y,xxy | 6.7e−16 | 6.1e−17 | 6.5e−16 | 6.8e−16 | 1.2e+00 | 8.8e−16 | 6.7e−01 | 6.7e−01 | 3.2e−01 | 4.9e−01 |
| y,xyy | 9.9e−16 | 5.8e−17 | 2.5e−16 | 1.3e−15 | 3.4e−01 | 2.8e−16 | 1.1e+00 | 4.9e−01 | 6.2e−02 | 4.3e−01 |
| y,yyy | 3.7e−14 | 5.4e−17 | 3.0e−16 | 3.7e−14 | 3.5e−01 | 3.3e−16 | 5.9e−01 | 5.9e−01 | 1.1e−01 | 5.7e−01 |

**3D two-band models** (maximum over the 30 components): I4 ≤ 1.2e−15, I1 ≤ 1.7e−16, and
the Λ_{a,ijk} − Λ_{i,ajk} relation ≤ 1.4e−16. Every g⁻¹-containing form is **not
applicable** there: rank g ≤ 2 everywhere, so the masked fraction is 1.00.

### 4.2 Manuscript Eqs. (9)–(11) as printed: what holds, and under which condition

- **Eq. (9), Tr[N_{a′}∂_iP] = 0.**
  - It holds for the Q.0 frame, by construction; the measured maximum is 2.3e−15 (§3).
  - It is not implied by Eq. (8); see the counter-test in §3.
- **Eq. (10).** With Λ_{a,ijk} = ½Tr[∂_aP ∂_i∂_j∂_kP] (conventions sheet), the printed
  right side differs from Λ_{a,ijk} by exactly
  C_{aijk} = 2g_aig_jk + g_ijg_ak + g_ikg_aj − ¼(Ω_ijΩ_ka + Ω_ikΩ_ja).
  - Precisely: Λ_{a,ijk} = ∂_iΓ_{a,jk} − g_bdΓ^b_aiΓ^d_jk − Σ_{b′,d′}g̃_{b′d′}K^{b′}_aiK^{d′}_jk − C_{aijk}.
  - This is L10. It holds to ≤ 1.7e−15 for two bands and on the embedding checks, wherever
    det[g] ≠ 0 (the mask).
  - The printed form, without −C_{aijk}, has residuals 0.34–1.4 per component.
- **Eq. (11)** (last term read with K^{a′}_ic). Write its difference from the verified L11
  as six term groups:
  - G1 = ∂_iΩ_abΓ^b_jk;
  - G2 = −Ω_abΓ^b_icΓ^c_jk − Ω_cdΓ^c_iaΓ^d_jk;
  - G3 = −2Γ^c_ia F2_{c,jk};
  - G4 = Γ^c_jk F2_{c,ia} − F2_{a,ic}Γ^c_jk;
  - G5 = −F5_{ia,jk} + Ω_ab g^{bc} F3_{ic,jk};
  - G6 = C̃_{a,ijk}.

  Here F2_{c,jk} = Σ_{b′}Ω̃_{cb′}K^{b′}_jk, F3_{ic,jk} = Σ_{a′,b′}g̃_{a′b′}K^{a′}_icK^{b′}_jk
  and F5_{ia,jk} = Σ_{a′,b′}Ω^⊥_{a′b′}K^{a′}_iaK^{b′}_jk.

  Then Λ̃_{a,ijk} = (Eq. (11)) + G1 + … + G6 holds to ≤ 6.4e−16 in every model (`M11_difference.groups_close_M11`).

  - **Derivation:** G1 + G2 = Γ^b_jk ∇_iΩ_ab, with ∇_iΩ_ab = ∂_iΩ_ab − Γ^c_iaΩ_cb − Γ^c_ibΩ_ac
    the Levi-Civita derivative. Expand ∂_iΩ_ab Γ^b_jk with this definition and relabel
    b ↔ c in one term.
  - **Two bands:**
    - ∇_iΩ_ab = 0 holds numerically to ≤ 2.5e−15 relative to ‖∂_iΩ_ab‖ (`nabla_Omega_relative`),
      so G1 + G2 = 0;
    - G3, G4 and G5 are absent, since W = {0};
    - so Λ̃_{a,ijk} = (Eq. (11)) + C̃_{a,ijk}, to ≤ 3.1e−13.
  - **Embedding checks:**
    - ∇_iΩ_ab ≠ 0 (relative 3.5e−3 to 0.38), and G3–G5 do not vanish;
    - Eq. (11) + C̃ leaves per-component residuals of 0.19–0.67 (maximum over the four
      models, §4.1 table);
    - the full L11 holds to ≤ 3.7e−14.

Eq. (11) term-group norms relative to ‖Λ̃‖ (masked; `results/summary.md`):

| Model | Eq. (11) residual | G1 | G2 | G3 | G4 | G5 | G6 = C̃ |
|---|---|---|---|---|---|---|---|
| H1 | 0.10 | 2.52 | 2.52 | 0 | 0 | 0 | 0.10 |
| PHU_X3 (gap 0.20) | 0.38 | 0.28 | 0.28 | 0 | 0 | 0 | 0.38 |
| PHU_P1 (C = +1) | 0.52 | 0.60 | 0.60 | 0 | 0 | 0 | 0.52 |
| QWZ, m = 1 | 0.48 | 0.92 | 0.92 | 0 | 0 | 0 | 0.48 |
| EMB_n3_s31 | 0.45 | 0.78 | 0.60 | 0.33 | 0.29 | 0.29 | 0.24 |
| EMB_n3_s32 | 0.41 | 0.44 | 0.44 | 0.01 | 0.02 | 0.02 | 0.41 |
| EMB_n4_s41 | 0.53 | 0.51 | 0.51 | 0.00 | 0.00 | 0.00 | 0.53 |
| EMB_n4_s42 | 0.38 | 0.59 | 0.54 | 0.12 | 0.11 | 0.11 | 0.36 |

(The other 10 two-band models are in `results/summary.md` and show the same pattern:
G1 = G2 in norm, G3–G5 = 0.)

### 4.3 Two-band forms (Q.4)

| Form | Two-band 2D (14 models) | Embedding checks (4 models) |
|---|---|---|
| Λ_{a,ijk} = ∂_iΓ_{a,jk} − g_bdΓ^b_aiΓ^d_jk − 4g_aig_jk (masked) | ≤ 1.7e−15 | 4.4e−2 to 3.2e−1 per component |
| Λ̃_{a,ijk} = Ω_ab∂_iΓ^b_jk + Ω_abΓ^b_icΓ^c_jk − 4Ω_aig_jk (masked) | ≤ 1.7e−12 | 0.26–0.69 |
| T_aij = −⅙(Ω_abΓ^b_ij + Ω_ibΓ^b_ja + Ω_jbΓ^b_ai) (masked) | ≤ 2.6e−14 | 0.30–0.51 |
| P1, full grid, no mask | ≤ 1.5e−14 | 4.5e−3 to 0.17 |
| P2, full grid, no mask | ≤ 4.8e−15 | 0.069–0.32 |
| max\|R_xyxy/det[g] − 4\|/4 (masked) | ≤ 1.0e−8 (PHU_X4; ≤ 1.6e−10 for gaps ≥ 1.3) | 97–690 |

The larger R_xyxy value on the small-gap models comes from dividing by det[g] near the
mask threshold; the identity itself is exact. Source: `identities.json`, keys `Q4a`, `Q4b`,
`Q4c`, `P1`, `P2` and `R_over_det_minus_4`.

### 4.4 Diagnostics per model (`identities.json`, `diagnostics`)

| Model | Min gap | C_xy (lattice) | Ω_xy changes sign | min\|Ω_xy\|/max\|Ω_xy\| | Masked | ρ median (min, max) | ‖E‖/‖T‖ |
|---|---|---|---|---|---|---|---|
| H1–H6, PHU_X1, X2 | 2.88–5.52 | 0 | yes | 4.4e−6 to 8.7e−5 | 0.105–0.154 | 1.000 (1.000, 1.000) | — |
| PHU_X3, X4 | 0.204, 0.292 | 0 | yes | 1.2e−6, 2.1e−8 | 0.122, 0.123 | 1.000 | — |
| PHU_X5, X6 | 1.883, 1.400 | −1 | yes | 1.8e−4, 2.9e−4 | 0.104, 0.068 | 1.000 | — |
| PHU_P1 | 1.306 | +1 | yes | 6.6e−5 | 0.085 | 1.000 | — |
| QWZ, m = 1 | 2.000 | −1 | yes | 3.8e−17 | 0.086 | 1.000 | — |
| 3D two-band s301, s302 | 2.695, 1.458 | 0 (all planes) | yes | 1.7e−5, 1.6e−5 | 1.00 (rank g ≤ 2) | — | — |
| EMB_n3_s31 | 0.654 | 0 | yes | 3.0e−7 | 0.078 | 0.320 (0.000, 1.000) | 0.48 |
| EMB_n3_s32 | 0.413 | 0 | yes | 5.2e−7 | 0.027 | 0.516 (0.000, 1.000) | 0.30 |
| EMB_n4_s41 | 0.064 | +1 | yes | 1.7e−8 | 0.013 | 0.304 (0.000, 1.000) | 0.067 |
| EMB_n4_s42 | 0.533 | 0 | yes | 5.4e−7 | 0.015 | 0.302 (0.000, 0.993) | 0.46 |

- **ρ = Ω_xy²/(4det[g])** equals 1 at every unmasked point of every two-band model
  (det[g] = Ω_xy²/4), and lies in [0, 1] on the embedding checks.
- **E_aij** = −⅙Σ_{a′}(Ω̃_{aa′}K^{a′}_ij + Ω̃_{ia′}K^{a′}_ja + Ω̃_{ja′}K^{a′}_ai) is the normal
  part of T. On the embedding checks it is 7–48% of T in L² norm.
- **Chern numbers** use the Fukui–Hatsugai–Suzuki lattice method. The plain grid sum of Ω_xy
  is also stored (`C_xy_riemann_sum`), but it under-resolves small gaps on 64 × 64: it gives
  0.58 for EMB_n4_s41, whose lattice value is +1.
- **Sign changes:** Ω_xy changes sign in every two-band model, consistent with the covering
  argument in the specification.

## 5. Task D1: C = +1 coverage of the Phase 1 formula

- **Models:** three fresh S2 models with C = +1, generated by the exact orientation reversal
  (t_x, u) → (−t_x, −u) and committed before any evaluation (commit c8f2e13,
  `studies/phu/q2_hall/chern_plus.json`, seed 20261024).
- **Evaluation:** the frozen Phase 1 formula, once, at N = 256, with no refit
  (`chern_plus_eval.json`).

| Model | Min gap | Frozen 20-term selection | Frozen 11-term diagnostic |
|---|---|---|---|
| PHU_P1 | 1.306 | 1.3e−14 | 8.7e−15 |
| PHU_P2 | 1.530 | 1.0e−14 | 7.0e−15 |
| PHU_P3 | 0.195 | 7.5e−15 | 8.4e−15 |

PHU_P1 was also used in the Task C identity checks, after this evaluation, which did not
involve the formula.

## 6. Tests added

- `tests/test_phu_normal_bundle.py` (8 tests). It covers:
  - the frame conditions and manuscript Eq. (9);
  - trace forms equal to inner-product forms;
  - F1–F6, gauge invariance and frame-rotation invariance;
  - F0 and the block decomposition;
  - the i|a′⟩ counter-test;
  - two-band W = {0} with B2.
- `tests/test_phu_rank4_identities.py` (8 tests). It covers:
  - I4, I1 and the Λ antisymmetry relation, on two-band 2D and 3D models and embedding checks;
  - L10, L11 and Eq. (10) − C;
  - Eq. (11) + C̃ together with ∇_iΩ_ab = 0 for two bands, and Eq. (11) + C̃ failing on
    the embedding checks;
  - the Q.4 forms, P1, P2 and R_xyxy/det[g] = 4 for two bands, and their failure on the
    embedding checks;
  - rank g = 2 for 3D two-band models.
- All user tests pass (46 in total). `python -m qgeom verify` passes, and
  `scripts/check_core.py` is still 26/28 with the same two known roundoff failures.

## 7. Open points for the user

- **The C_{aijk} correction to manuscript Eq. (10).** Λ_{a,ijk} equals the printed right side
  minus C_{aijk}, for every tested n. Whether C_{aijk} belongs in Eq. (10), or reflects a
  different definition of one of its terms, is the user's call.
- **Eq. (11).** For two bands, the printed form needs + C̃_{a,ijk}. With n ≥ 3 it also needs
  G1–G5, where G1 + G2 = Γ^b_jk∇_iΩ_ab; L11 supplies all of them.
- **Optional tasks not started:** D2 (noise robustness), D3 (other q² components) and E
  (conserved current). They are waiting for the user's go-ahead.
