# Conventions v14 migration and audit

*Branch `feature/phu-phase4`, 2026-11-05. Written with Claude Code (Opus 5.5) under the user's direction. Scripts: `studies/phu/v14/`; tests: `tests/test_phu_v14.py`. Notation: Appendix N of the Phase 4b specification, with the v14 bracket rule.*

**Blind rule.** Manuscript Eqs. (13), (15), (18), (24) (every part) and the equation following (23), the user's hand expansions, and Kozii et al. Supplemental Material Section I.C were not looked at, reconstructed or used.

## 0. Summary

- **No computed number changed.** No phase was re-run, nothing was refitted, no library or census was rebuilt, and no held-out model was evaluated.
- **No fit used a wrong definition.** No column builder or label passes equal band labels to a two-state function, or builds a two-state form from the rank-one, covariant or dipole form (§1).
- **The code already used the v14 definitions.** The two-state functions were projector traces. The changes are guards, docstrings and new names (§4).
- **The Project chat's C4 coefficients are confirmed:** −1/192 → −1/384 and +5/768 → +1/256 (§6).
- **One finding on Phase 4b:** the general 76-term result has no rank-4 term and stands. The n = 2 form does change in appearance: in v14 columns ∂T^ν cancels and the quantum metric appears, so "no quantum metric appears" was a statement about the v13 columns (§7).
- **One note on the sheet:** the compact-orbital value T_aij = ⟨δr_aδr_iδr_j⟩ holds for u_s = √p_s exp(+ik·τ_s); with the opposite sign of the exponent, T changes sign (§3).

## 1. Audit (M2)

Method: the source was parsed, not run. All 363 calls in the lane to a two-state, three-state, dipole or loop function were listed with their band arguments; none repeats a band literally. The loop or generator binding each band variable was then read, and the stored column names were searched for equal-label pairs.

| Function | Formula | Callable with α = β before v14? | Returned | Now |
|---|---|---|---|---|
| `multistate_forms.terms`, `form` (Q2_ab, g_ab, Omega_ab, C_ab, Torsion_ab) | projector trace | yes | the single-band form (tested in M3) | unchanged, every pair |
| `multistate_invariants.two_state` (also Xi_ab, Gamma_ab, Gamma_tilde_ab, T_ab, Torsion_A_ab, Contorsion_ab) | projector trace | yes | the single-band form; 𝒯^{αα} = 𝒦^{αα} = 0, T^{αα} = T^α | unchanged, every pair |
| `dipole_loops.Q_pair` | projector trace, through `two_state` | yes | Q^α | unchanged |
| `multistate_forms.e_dip` | dipole, the definition | yes | 0 (v14 states this; the δ identities need it) | unchanged, documented |
| `multistate_forms.triple`, `multistate_invariants.three_state` | dipole trace | yes, unguarded | 0 up to roundoff | raises `ValueError` |
| `multistate_forms.wilson` | dipole trace | yes, unguarded | 0 up to roundoff | raises `ValueError` |
| `multistate_forms._connection`, `cycle`, `energy_weighted_triple*` | A from the velocity (covariant side) | yes, unguarded | **non-finite** | raises `ValueError` |
| `dipole_loops.e_op`, every loop, `A_nab2A`, `nabA_nabA`, `AA_nabA` | dipole trace | stopped by `assert` only | – | raises `ValueError` |
| band exchange | no function existed; one band order is kept as a column | – | – | new helper `exchanged`, refuses α = β |

**Call sites.**

| Kind of site | Where | α = β possible? |
|---|---|---|
| Labels | `interband/labels.py`, `fourth_order/g_labels.py`, `intraband*/labels.py` | no two-state function is called: labels come from H and the projectors |
| Column builders | `band_library.py` (PAIRS (n,g), (n,m), (g,m)); `fourth_order/census.py`, `forms_parts.py`, `intrinsic.py`, `normal_frame.py`; `q2_named/named_columns.py`, `d_library.py`; `multistate/words_rank.py`, `three_point.py`; `interband/t2_rank.py`, `t3_*.py`, `t4_*.py` | no: `combinations`/`permutations` of distinct block bands; a summed band runs outside the block |
| Evaluation of columns | `census_tools.py:62,186` | no: fixed bands from `permutations(range(n), f)`; summed bands distinct and outside the fixed bands |
| Fits and frozen formulas | `formula_eval.py`, `g_fit.py`, `named_result.py` | no: ν occupied, γ unoccupied, or ordered distinct pairs |
| Band sums | `band_library.py:240`, `decomposed_forms.py:71,112`, `named_result.py:52,131`, `c4_assemble.py:64`, `others()` | no: each excludes the pair's own bands |
| Identity checks with α = β | `multistate/identities.py:55` (velocity identity, explicit `a == b` branch); `interband/t1_identities.py:214` (diagonal connection for ∇) | yes, handled correctly, feeds no result |
| Band-exchange shortcuts | one band order per column; `d_library.py` builds C^{xy} and C^{yx} each from its trace; conjugation appears only in identity checks (`forms_parts.py:340-362`) and as a separate column (`three_point.py:255`) | no shortcut builds a column of one band order from the other |

**Committed results depending on an α = β call: none.** Stored columns have no equal-label pair (`translate_*.json`, `g_reduced_*.json`, `interband/library_frozen.json`, `interband/formula_frozen.json`, `fourth_order/g_formula_frozen.json`). `q2_named/d_library_frozen.json` stores column indices, so this search says nothing about it; its builder was read instead.

**Rank-4 code.** `Lambda` (½Tr[∂_aP ∂_i∂_j∂_kP]) and `Lambda_tilde` (iTr[P(∂_aP ∂_i∂_j∂_kP − ∂_i∂_j∂_kP ∂_aP)]) are defined in `hermitian_forms.py` and equal Re[Q_{a,ijk}] and −2Im[Q_{a,ijk}] (tested). `fourth_order/census.py` and `forms_parts.py` take Re and Im of `Q4` directly (the L0 columns of Phase 4a), which are the same functions. `Lambda` and `Lambda_tilde` are used by the libraries `library_generator.py`, `intraband_library.py`, `index_library.py`; by `multistate/identities.py`, `q2_named/named_columns.py`, `fourth_order/intrinsic.py`; and by the rank studies in `rank4/`, `q2_hall/`, `intraband/`, `intraband_index/`. C_{ai,jk} exists in code only as a right-hand side in `rank4/identities.py`, and in text only in `phu_phase1b.md` (as C_{aijk}).

## 2. Phase-by-phase checklist (M2b)

| Phase | Affected | What | Action | Evidence that numbers are unchanged |
|---|---|---|---|---|
| 0 | code names only | `Lambda`, `Lambda_tilde` defined here; the kickoff formula equals −2Im[Q_{a,ijk}]. They live in `hermitian_forms.py`, written in this lane and not on `feature/two-band-workflow`. `phu_phase0.md` has no such symbol. | aliases kept; no note needed | M3 `test_named_codes`; tests pass |
| 1 | symbols | Library columns Λ_{x,xxy}, Λ_{y,xxx}, Λ̃_{x,xxy}, Λ̃_{y,xxx}; only Λ_{x,xxy} survives in the 36 reduced columns. The final formula (20 terms, pruned 11) has **none**. The relation list names Λ and Λ̃. | note | §5 Phase 1 row |
| 1b | symbols | Rank-4 identities; C_{aijk} → 𝓡_{ai,jk}, g̃ → δ. No two-state statement. | note | M3 Gauss form and 𝓡 tests |
| 2 | symbols, form of the order-q⁴ terms | Λ_{x,xxx}, Λ_{x,xxy} in F^(4) xx, xy, yy (22 terms) | translated, §6 | §6: ≤ 1.2e-15; §5 |
| 2a | symbols | `Lambda_xxxx`-type names in `formulas_epsV.md`; same translation. No separate check: the same functions in another energy basis. | covered by the Phase 2 note | not re-evaluated, listed in §5 |
| 2c | – | did not run | – | – |
| 2b | symbols, form of C4 | 4 kinds of Λ column in C4. Relation counts by old columns (C2 3; C3 24: Λ̃ 9, Λ 6, Bianchi 9; C4 75: Λ̃ 53, Λ 22) stand as counts of the v13 list. C1–C3: no rank-4 form. | restated, §6 | §6: ≤ 1.6e-15 |
| 3a | wording | Rank-one form (B.3.2) and connection statements written without α ≠ β; checks ran on `permutations`, so distinct bands. Single-state Λ row. Rank-4 columns of the fourth-order span: see 4a. | note | I0–I12 identical |
| 3b | wording | Same statements; libraries and labels on distinct pairs; no band-exchange shortcut in the builder (one order per column). | notes (both files) | I0–I12 identical; §5 |
| 4a | wording, symbols | L0 rank-4 columns: span unchanged (`test_span_of_the_single_state_columns_is_unchanged`, 2D and 3D n = 4, single-state part). The n = 2 limits use Re, Im of Q^ν_{a,ijk}: values unchanged, read as full parts. J1–J8 on distinct bands. | notes (both files) | J1–J8 identical; §5 |
| 4b | see §7 | n = 2 reading; general result unchanged | `phu_phase4b_v14.md`, notes | §5, §7 |

## 3. New tests (M3)

`tests/test_phu_v14.py`: 23 tests, n = 2, 3, 4, 6 in 2D and 3D, exact jets, all pass (24 s). All `test_phu_*` together: 112 pass (89 old + 23 new).

- **Two-state:** traces for every pair (Q^{αα} = Q^α, C^{αα}_{a,ij} = Q^α_{a,ij}); both δ dipole identities; e^{αα} = 0; completeness over all α and Σ_{α≠β} Q^{αβ} = −Q^β; compatibility and both decompositions of C for every pair; 𝒯^{αα} = 𝒦^{αα} = 0, T^{αα} = T^α, the Bianchi identity at α = β; band exchange for α ≠ β, and its failure by order one at α = β; 12 refusals; the connection sum rule over α ≠ β and including α = β. Tolerance 1e−12 relative.
- **Rank 4:** decomposition of Q_{a,ijk}, real and imaginary parts, with the cyclic brackets as the sheet writes them; the Gauss form of Re[Q_{a,ijk}] with a frame-free normal contraction; Λ_aijk totally symmetric and its closed form; 𝓡 from its trace and in g, Ω, its antisymmetric part, 𝓡_a(i,jk) = 4g_a(i g_jk), and 𝓡 = 4g_ai g_jk for n = 2; the Gauss equation with the Riemann tensor of g (tolerance 1e−10; skipped for n = 2 in 3D, where the metric is singular); span test of the single-state columns; compact orbital; zone integrals ∫Re[Q] = ∫Λ and ∫Im[Q] = −3∫g_(ij Ω_k)a.
- **Fourth cumulant against the generating function** (periodic 2D model, n = 3, N = 96): the grid mean of ln Tr[P(k)P(k + q)] against −q^iq^j∫g_ij + (1/12)q^aq^iq^jq^k∫(−Λ_aijk − 6g_a(i g_jk)). The order-four coefficient agrees to 6.5e−11 along x and 1.9e−11 along (0.6, 0.8); order two to all 12 printed digits.
- **Note on the sheet (no change made).** With u_s(k) = √p_s exp(i s k·τ_s), s = ±1, the test gives T_aij = s⟨δr_aδr_iδr_j⟩, and g, Ω, Λ do not depend on s. So the sheet's T_aij = ⟨δr_aδr_iδr_j⟩ is the case s = +1. The usual periodic part u_k = e^{−ik·r}ψ_k is s = −1. This fits the sheet's "up to sign" for the third cumulant; the user may want to fix the convention there.

## 4. Code changes (M4)

- `hermitian_forms.py`: new `ReQ4`, `ImQ4`, `Kurtosis` (Λ_aijk), `R_amb` (**the code name chosen for 𝓡_{ai,jk}**, as in the sheet). `Lambda`, `Lambda_tilde` stay as deprecated aliases with their old meaning, with a note; no run-time warning, because they are called inside hot loops and frozen libraries use them by name.
- `multistate_invariants.py`: `single` handles `Kurtosis`; new `exchanged` (band exchange, refuses α = β); `three_state` refuses repeated bands; docstrings state the scope.
- `multistate_forms.py`: `_distinct` guard on `triple`, `wilson`, `_connection`, and so `cycle` and the energy-weighted triples; docstrings state the scope.
- `dipole_loops.py`: `e_op` raises `ValueError` in place of `assert`, so every loop does too.
- **`e_dip` does not raise.** The sheet defines it for every pair (zero for α = β), and the δ identities need that value. The form that must not be used at α = β is −Tr[e^{βα}e^{αβ}] as a definition of Q; no function computes that.
- No two-state formula was edited: they already were the v14 definitions. No collaborator code was edited. `index_library.py`, `intraband_library.py` and `library_generator.py` keep the old names because the frozen libraries depend on them.

## 5. Re-verification (M5)

"Before" is the source of commit 828c29a, "after" the source with M4, with the same seeds and points. Every before/after pair is identical in all stored digits unless a row says otherwise.

| Item | Before | After | Same? |
|---|---|---|---|
| `tests/test_phu_*.py` | 89 pass | 112 pass (89 + 23 new) | old tests unchanged |
| `python -m qgeom verify` | PASS; H7 8.0065e−4, H8 1.0070e−3 | same | yes |
| `scripts/check_core.py` | 26/28, 2 golden fails (documented) | same output | yes |
| I0–I12 (33 entries) | stored `t1_identities.json`, worst 1.29e-14 | rerun | identical to the stored summary |
| J1–J8 (29 entries) | stored `loops_checks.json` | rerun | identical to the stored summary |
| Label hash, PHU_M1 (Phase 3b cache) | 0b3d065b3976bbc6… | 0b3d065b3976bbc6… | yes |
| Label hash, PHU_S1 (Phase 4a cache; also Phase 4b's labels) | 81e742c6798df3d3… | 81e742c6798df3d3… | yes |
| Phase 1 (1b) formula, primary and pruned, N = 128 | H1 3.77e-14, 1.33e-14; PHU_R1 3.79e-14, 1.33e-14 | same | yes |
| Phase 2 F^(n), pruned and primary (H1, H2) | stored `assembly_check.json` | largest difference 0.0 | yes |
| Phase 2b C1–C3 and integrand | stored record | PHU_A1, PHU_B1: identical before and after; identical to the stored `assembly_check.json` record: {'PHU_A1': True, 'PHU_B1': True} (392 s) | see left |
| Phase 3b formulas, all 5 (PHU_M5, M12) | worst 1.68e-15 | same | yes |
| Phase 4a 79-term formula (PHU_F3, S1) | 2.86e-15, 5.27e-15 | same | yes; identical to stored `a_check.json`: True |
| Phase 4b named result (PHU_M5, M12, D1, F3, S6) | pair-resolved ≤ 2.10e-15, band-summed ≤ 2.28e-15 | same | yes |

**Skipped or reduced, with the reason.**
- Phase 4b on 5 of 25 development models: all 25 took 909 s and the points are drawn in sequence, so the stored per-model values cannot be reproduced exactly from a subset; the comparison is old code against new code on the same points, and the level matches the stored ≤ 2.3e−15.
- Phases 1, 1b, 2, 2b have no stored label hashes; there the labels are recomputed inside the evaluations above.
- Phase 2a ε^V predictors: not re-evaluated (same span as Phase 2 in another energy basis).
- Phase 0 is outside the requested range. Its fit and label code were not touched; the tests pass.

## 6. Restated C4 and Phase 2 (M6)

**C4.** Only the four old-Λ terms and two ∂³g coefficients change. Identities: Re[Q_{h,klm}]q^hq^kq^lq^m = Λ_hklm q^hq^kq^lq^m and Re[Q_{k,lmj}]q^kq^lq^m = (Λ_klmj + ¼(∂_j∂_l g_mk − ∂_l∂_m g_jk))q^kq^lq^m.

C4_{ij,hklm}q^hq^kq^lq^m = ( − (1/8) Δ² Ω_hi Ω_kj g_lm + (1/192) Δ² (Ω_hi ∂_k∂_l Ω_mj + Ω_hj ∂_k∂_l Ω_mi)
 + (1/32) Δ² (Ω_hi ∂_k T_lmj + Ω_hj ∂_k T_lmi) − (1/96) Δ² (Ω_hi ∂_j T_klm + Ω_hj ∂_i T_klm)
 + (1/16) Δ² ∂_h g_ki ∂_l g_mj − (1/32) Δ² (∂_h g_ki ∂_j g_lm + ∂_h g_kj ∂_i g_lm) + (1/64) Δ² ∂_i g_hk ∂_j g_lm
 + (1/16) Δ (∂_iΔ Ω_hj + ∂_jΔ Ω_hi) T_klm + (1/16) Δ (∂_iΔ g_hk ∂_l g_mj + ∂_jΔ g_hk ∂_l g_mi)
 − (1/32) Δ (∂_iΔ g_hk ∂_j g_lm + ∂_jΔ g_hk ∂_i g_lm)
 − (1/96) Δ (v^V_i ∂_h Λ_klmj + v^V_j ∂_h Λ_klmi) + (1/384) Δ (v^V_i ∂_j Λ_hklm + v^V_j ∂_i Λ_hklm)
 + (1/16) Δ (v^V_i Ω_hj + v^V_j Ω_hi) T_klm + (1/8) Δ (v^V_i g_hk ∂_l g_mj + v^V_j g_hk ∂_l g_mi)
 − (1/16) Δ (v^V_i g_hk ∂_j g_lm + v^V_j g_hk ∂_i g_lm) − (1/16) Δ (v^V_i g_hj + v^V_j g_hi) ∂_k g_lm
 − (1/384) Δ (v^V_i ∂_h∂_k∂_l g_mj + v^V_j ∂_h∂_k∂_l g_mi) + (1/256) Δ (v^V_i ∂_h∂_k∂_j g_lm + v^V_j ∂_h∂_k∂_i g_lm)
 + (1/16) ∂_iΔ ∂_jΔ g_hk g_lm − (7/192) (∂_iΔ v^V_j + ∂_jΔ v^V_i) Λ_hklm
 + (1/128) (∂_iΔ v^V_j + ∂_jΔ v^V_i) ∂_h∂_k g_lm − (1/12) v^V_i v^V_j Λ_hklm ) q^hq^kq^lq^m

**The expected coefficients are confirmed.** Everything comes from −(1/96) Δ v^V_i ∂_h Re[Q_{k,lmj}]:
- Δ(v^V_i ∂_h∂_k∂_l g_mj + (i ↔ j)): −1/192 + 1/384 = **−1/384**.
- Δ(v^V_i ∂_h∂_k∂_j g_lm + (i ↔ j)): +5/768 − 1/384 = **+1/256**.

Numerical check, all 18 development models: restated against frozen ≤ 1.6e-15 with the frozen floating-point coefficients, ≤ 8.9e-14 with exact fractions (limit 1e−13). Frozen against the label: ≤ 5.9e-14.

**C1–C3 and the conductivity through the order-q² term:** the fits contain no rank-4 form, and the assembly uses only C1–C3, so they are unchanged.

**Phase 2 (F^(4), q along x).** Λ_{x,xxx} → Λ_xxxx, its x and y derivatives likewise; Λ_{x,xxy} occurs only as ∂_xΛ_{x,xxy} → ∂_xΛ_xxxy + ¼(∂_x∂_x∂_y g_xx − ∂_x∂_x∂_x g_xy). No other Λ form occurs in the pruned fits, and F^(0)–F^(3) contain none.

| Target | Column | Frozen | Restated |
|---|---|---|---|
| xx | none | – | – |
| xy | Δ ∂_xε^C ∂_x∂_x∂_y g_xx | 17/768 | 5/256 |
| xy | Δ ∂_xε^C ∂_x∂_x∂_x g_xy | −7/192 | −13/384 |
| xy | Δ ∂_xΔ, the same two columns | −17/768, 7/192 | −5/256, 13/384 |
| yy | Δ ∂_yε^C ∂_x∂_x∂_y g_xx | 17/384 | 5/128 |
| yy | Δ ∂_yε^C ∂_x∂_x∂_x g_xy | −7/96 | −13/192 |
| yy | Δ ∂_yΔ, the same two columns | −17/384, 7/96 | −5/128, 13/192 |

Restated against frozen on 6 development models (H1–H6): ≤ 1.2e-15.

## 7. Phase 4b (M10)

Full text: `docs/results/phu_phase4b_v14.md`.

- **Audit:** old Λ and Λ̃ columns exist in the lists of the 4 blocks with four free letters. In 3D n = 6 the elimination kept 11 Λ̃ columns and no old Λ. **The 76 final terms contain no rank-4 form**, so the rewrite stops there, as specified. No C_{ai,jk}; no two-state, rank-one, dipole, covariant or band-exchange use with α = β; no Σ_β including β = α. Nothing needs the δ identities.
- **Comparison with the frozen result:** the general form is the same list of terms; §5 shows the evaluation unchanged.
- **Reductions, by substitution only:**

| Form | Terms | Substitution, pointwise | Against the labels (frozen → v14) | Model |
|---|---|---|---|---|
| n = 2 | 20 → 21 | 1.4e-16 | 4.7e-16 → 4.8e-16 | PHU_T1 |
| n = 3 from elimination, 2D | 66 → 74 | 9.6e-16 | 1.7e-15 → 1.9e-15 | PHU_M1 |
| n = 3 from elimination, 3D | 94 → 99 | 7.6e-14 | 2.4e-15 → 2.1e-15 | PHU_M9 |

The 65-term n = 3 restriction has no rank-4 term and is unchanged. The label comparison above used the existing `e_validate.compare_model`; it evaluates the restated form only, not the pipeline.

- **Finding.** In the n = 2 form, −(1/16) Λ̃^ν_{i,hjk} cancels ⅛ ∂_iT^ν_{hjk} exactly and gives (1/48) ∂_h∂_iΩ^ν_{jk} − (1/96) ∂_h∂_kΩ^ν_{ij} − ¼ g^ν_{hi} Ω^ν_{jk} + ⅛ g^ν_{hk} Ω^ν_{ij}. So "all in the symplectic sector, no quantum metric" holds only with Λ̃ as a column. The user may want to look at this against the two-band results in the Project chat.
- **Held-out:** PHU_U1–U9 is the Phase 4b set (the prompt's PHU_W1–W9 is the Phase 2b name). The v14 form was not evaluated there.

## 8. Errata notes (M7)

Section "Conventions v14 note (2026-11-05)" added after the title; original text untouched (92 lines added, 0 removed): `phu_phase1.md`, `phu_phase1b.md`, `phu_phase2.md`, `phu_phase2b.md`, `phu_phase3a.md`, `phu_phase3b.md`, `phu_phase3b_connection.md`, `phu_phase4a.md`, `phu_phase4a_checkpoint.md`, `phu_phase4b.md`, `phu_phase4b_checkpoint.md`. No note in `phu_phase0.md`: it has none of the symbols.

## 9. Git (M8)

Commits on `feature/phu-phase4`, on top of 828c29a, nothing pushed: 7625c7d conventions v14; 5a0e995 v14 tests; 7b7b4ac v14 code names; d6e26e4 test fix; ee91717 Phase 2b restated in v14; 8b32367 v14 errata notes; d855c00 Phase 4b restated in v14; and the commit that adds this report with the M5 scripts and results.

- **Pushed files that now carry a note** (their note reaches origin only when this branch is pushed): `phu_phase1.md`, `phu_phase1b.md`, `phu_phase2.md`, `phu_phase2b.md`, `phu_phase3a.md`, `phu_phase3b.md`, `phu_phase3b_connection.md`, `phu_phase4a.md`, `phu_phase4a_checkpoint.md`. Phase 4b's own 11 commits are not on origin, so "everything is pushed" holds for Phases 0–4a only.
- **Draft note for the collaborator:** "I issued conventions v14: the two-state forms are now scoped (traces for every pair; rank-one, covariant and band-exchange forms for α ≠ β only), and Λ_{a,ijk}, Λ̃_{a,ijk} are retired in favor of the kurtosis tensor Λ_aijk, with `Lambda` and `Lambda_tilde` kept as deprecated aliases. No number in any result changed, and none of your code or tickets was touched; my write-ups on the `feature/phu-*` branches carry an errata note at the top."
- **Collaborator files using Λ, Λ̃, C_{ai,jk} or unrestricted two-state forms: none found.** Six files match the word "Lambda" (`scripts/package_mits_dc_tomography.py`, three copies of it under `workflow/outbox/MITS_DC_T003R*`, and `workflow/outbox/MITS_DC_T003R/code_changes.diff`, `report.md`). In the script and the report it is a regularization parameter; the other four were matched by name only and not opened. None was edited.
- **Report only, not edited:** `docs/PROJECT_BRIEF.md` (2 lines) and `docs/design/phu_geometry_derivatives.md` (6 lines) still name Λ, Λ̃.

## 10. Run times

| Step | Time | Peak memory |
|---|---|---|
| New tests / all `test_phu_*` | 24 s / 32 s | 1.0 GB |
| `verify`, `check_core` | 0.3 s, 1.5 s | < 0.1 GB |
| I0–I12 | 16 s | 0.1 GB |
| J1–J8 | 149 s | 0.4 GB |
| Formulas: Phase 1, 2, 3b, 4a, 4b (each of before, after) | 2, 15, 3, 20, 139 s | < 2 GB |
| Formulas: Phase 2b | 392 s | < 2 GB |
| Label hashes | 2 s | small |
| M6: C4 on 18 models, F^(4) on 6 | 65 s, 17 s | < 1 GB |
| M10 substitution | 13 s | < 1 GB |

No step reached 10 minutes.

## 11. Incidents

- **Probe stopped at the user's request.** Before the updated prompt, a recording probe was started that would have run 48 study scripts in a throw-away copy, including 15 Phase 4b scripts, capped at 90 s each. The user stopped it. It had started 9 jobs (8 multistate, 1 interband) and no Phase 4b script; nothing it produced is used, and its files were deleted. The M2 audit was then done statically.
- **Two commits made with failing tests.** 5a0e995 and 7b7b4ac were committed by a command that did not check the test result; 4 subtests failed. The cause was the test, not the code: a ratio of two roundoff numbers at n = 2, where 𝒯 and 𝒦 vanish (absolute difference ≤ 2e−20). Fixed in the next commit d6e26e4. History was not rewritten.
- **Label check race.** Two runs shared a scratch file, so one hashed an empty file (e3b0c442…). Rerun with separate files: both match the manifests.
- **Caps.** Phase 2b reached the 280 s cap on the first try and was rerun with a 540 s cap, under the 10-minute limit; it finished in 392 s.
