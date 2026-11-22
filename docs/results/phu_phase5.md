# Phase 5: the conserved-current correction to the multiband order-q² interband summand

*Branch `feature/phu-phase5` (from d9947ab), 2026-11-22. Exploratory work in the user's lane, not a ticket. macOS 15.2 (arm64), Python 3.12.7, NumPy 2.5.4. Code and text written with Claude Code (Opus 5.5) under the user's direction; disclose as AI-tool use per the course rules. Notation: `docs/notes/CONVENTIONS.md` v14 and Appendix N of the Phase 5 specification. Checkpoints 2 and 3: `docs/results/phu_phase5_checkpoint.md` (labels, energy blocks, the D and E details).*

**Blind rule.** Manuscript Eq. (24) (every part of it) and the equation following (23), manuscript Eqs. (13), (15), (18), every two-band result for the conserved-current correction (manuscript Eq. (18) and its later versions, any rank-4 report, manuscript Section VII), the user's hand expansions, and Kozii et al. Supplemental Material Section I.C were not looked at, reconstructed or used. No such material was met in the repository. The labels come from the summand of Appendix B2 directly (exact jets of H, the λ weights of the conserved current).

**Scope.** The paramagnetic (current–current) correlator with the conserved current j̃_i[k, q] = ∫₀¹ dλ ∂_iH[k + (1 − λ)q] at both vertices, interband summand, order-q² term: the change against the midpoint current (Phase 4b). The diamagnetic response is not computed, fitted or checked (user decision, 22 November). Intraband terms, higher orders and the topology task are out of scope; the Phase 4b result is not changed.

## 0. Summary

1. **The correction, pair-resolved: 47 named terms** in 12 energy blocks, exact rational coefficients, universal in n (the 3D n = 5 and n = 6 eliminations are identical term by term; valid on 3D and 2D n = 4–6; 20 two-state, 22 three-state, 5 four-state terms). Written out with every i, j partner, 92 terms (§1.1).
2. **Energy factors.** Exactly those predicted by Appendix B4: 1, (ε^μ − ε^ν)/(ε^γ − ε^ν), (v^γ − v^ν)/(ε^γ − ε^ν), (v^μ − v^ν)/(ε^γ − ε^ν), (∂∂ε^γ − ∂∂ε^ν)/(ε^γ − ε^ν). No (ε^γ − ε^ν)^{−2}, no product of two velocities (Task C, exact). In named form the velocities and accelerations appear **only as differences** (checked at the named level).
3. **What enters.** g, Ω of ν, γ and of the pairs, with ∂Ω^{νγ}, ∂∂Ω^{νγ}; T^{νγ} and Im[𝒯^{νγ}] (each with a velocity difference); the triple, ∂(triple), the three-point loop J6, the four-point loop J7, and **the two-point loop at second order J4** (one trace, no energy factor). Every acceleration term is Ω^{νγ} times (∂∂ε^γ − ∂∂ε^ν). No rank-4 single-state form (no kurtosis tensor, no 𝓡), no derivative of g^{νγ}, no real torsion.
4. **Complete conserved-current summand (H2, done): 76 terms.** Phase 4b result plus correction, canonical because the two eliminations kept the same pivot columns in every block. Of the Phase 4b terms, 3 cancel, 41 change, 32 are unchanged; 3 terms are new (§1.4).
5. **Labels by three routes** agree: exact jets against the closed form ≤ 3.4e−15 on 32 models (936,192 values); finite q 1e−9 (extrapolation limit).
6. **Validation.** Development models (25): pair-resolved ≤ 1.8e−13, band-summed ≤ 1.7e−13 (correction); ≤ 2.4e−15 (complete summand). **Held-out PHU_E1–E9, once**: ≤ 3.7e−14 (correction), ≤ 2.9e−15 (complete). Universality per summed band 9.3e−14; every term real, i, j antisymmetric and h, k symmetric.
7. **Two bands (n = 2):** 17 written terms in single-state forms of ν (v14 columns): ∂T^ν, ∂∂Ω^ν, g^ν Ω^ν products, and velocity differences with ∂Ω^ν and T^ν, accelerations with Ω^ν (§2.2). The user compares with known two-band results in the Project chat.
8. **Methods (course report).** Energy blocking turned one joint problem into 12 small ones; the trace formula by fit (13 terms) and by derivation (12 terms) agree to 2.5e−15; the named-level least-squares fit equals the canonical form term by term; LASSO (once) selects 651 of 655 columns and does not converge.

---

## 1. The general result

### 1.1 Pair-resolved correction (named invariants; velocities and accelerations as differences)

The correction (conserved minus midpoint current) to the order-q² term of the (ν, γ) summand S_{νγ} of Appendix B2 (the convention of the Phase 4b label, factor 1), contracted with q^h q^k, is **the sum of every term below, times q^h q^k** (Einstein sum over h, k). i, j are the current letters; h, k are contracted with q^h q^k. ν is occupied, γ unoccupied; μ runs over the bands other than ν, γ; σ, τ are internal sums with their exclusions written out. Energy factors come first. "Tr[e e e]" is the triple, "Tr[e e ∂e]" the three-point loop J6, "Tr[∂e ∂e]" the two-point loop J4, "Tr[e e e e]" the four-point loop J7 (no names yet; conventions Section 3b). Every i, j partner is written as its own term; a term whose partner equals minus itself is written once with twice the coefficient. Total-derivative terms are kept. Every term is real.

**(1) No energy factor**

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

**(2) Energy factor (ε^μ − ε^ν)/(ε^γ − ε^ν)**, summed over μ ∉ {ν, γ}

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

**(3) One velocity difference, on a q-letter: (v^γ_h − v^ν_h)/(ε^γ − ε^ν)**

  − 1/12 ((v^γ_h − v^ν_h)/(ε^γ − ε^ν)) ∂_kΩ^{νγ}_{ij}
  + 1/6 ((v^γ_h − v^ν_h)/(ε^γ − ε^ν)) Σ_{σ∉{ν,γ}} Re[Tr[e^{νγ}_i e^{γσ}_j e^{σν}_k]]
  − 1/6 ((v^γ_h − v^ν_h)/(ε^γ − ε^ν)) Σ_{σ∉{ν,γ}} Re[Tr[e^{νγ}_j e^{γσ}_i e^{σν}_k]]

**(4) One velocity difference, on a current letter: (v^γ_i − v^ν_i)/(ε^γ − ε^ν), (v^γ_j − v^ν_j)/(ε^γ − ε^ν)**

  + 1/36 ((v^γ_i − v^ν_i)/(ε^γ − ε^ν)) ∂_hΩ^{νγ}_{jk}
  − 1/36 ((v^γ_j − v^ν_j)/(ε^γ − ε^ν)) ∂_hΩ^{νγ}_{ik}
  − 1/12 ((v^γ_i − v^ν_i)/(ε^γ − ε^ν)) T^{νγ}_{hjk}
  + 1/12 ((v^γ_j − v^ν_j)/(ε^γ − ε^ν)) T^{νγ}_{hik}
  + 1/36 ((v^γ_i − v^ν_i)/(ε^γ − ε^ν)) Im[𝒯^{νγ}_{h,jk}]
  − 1/36 ((v^γ_j − v^ν_j)/(ε^γ − ε^ν)) Im[𝒯^{νγ}_{h,ik}]
  − 1/12 ((v^γ_i − v^ν_i)/(ε^γ − ε^ν)) Σ_{σ∉{ν,γ}} Re[Tr[e^{νγ}_j e^{γσ}_h e^{σν}_k]]
  + 1/12 ((v^γ_j − v^ν_j)/(ε^γ − ε^ν)) Σ_{σ∉{ν,γ}} Re[Tr[e^{νγ}_i e^{γσ}_h e^{σν}_k]]

**(5) Third-band velocity difference, on a q-letter: (v^μ_h − v^ν_h)/(ε^γ − ε^ν)**, summed over μ ∉ {ν, γ}

  − 1/6 Σ_{μ∉{ν,γ}} ((v^μ_h − v^ν_h)/(ε^γ − ε^ν)) Re[Tr[e^{νγ}_i e^{γμ}_j e^{μν}_k]]
  + 1/6 Σ_{μ∉{ν,γ}} ((v^μ_h − v^ν_h)/(ε^γ − ε^ν)) Re[Tr[e^{νγ}_j e^{γμ}_i e^{μν}_k]]
  − 1/6 Σ_{μ∉{ν,γ}} ((v^μ_h − v^ν_h)/(ε^γ − ε^ν)) Re[Tr[e^{νγ}_i e^{γμ}_k e^{μν}_j]]
  + 1/6 Σ_{μ∉{ν,γ}} ((v^μ_h − v^ν_h)/(ε^γ − ε^ν)) Re[Tr[e^{νγ}_j e^{γμ}_k e^{μν}_i]]

**(6) Third-band velocity difference, on a current letter**, summed over μ ∉ {ν, γ}

  + 1/6 Σ_{μ∉{ν,γ}} ((v^μ_i − v^ν_i)/(ε^γ − ε^ν)) Re[Tr[e^{νγ}_j e^{γμ}_h e^{μν}_k]]
  − 1/6 Σ_{μ∉{ν,γ}} ((v^μ_j − v^ν_j)/(ε^γ − ε^ν)) Re[Tr[e^{νγ}_i e^{γμ}_h e^{μν}_k]]

**(7) Acceleration differences**

  + 1/12 ((∂_h∂_iε^γ − ∂_h∂_iε^ν)/(ε^γ − ε^ν)) Ω^{νγ}_{jk}
  − 1/12 ((∂_h∂_jε^γ − ∂_h∂_jε^ν)/(ε^γ − ε^ν)) Ω^{νγ}_{ik}

  − 1/12 ((∂_h∂_kε^γ − ∂_h∂_kε^ν)/(ε^γ − ε^ν)) Ω^{νγ}_{ij}

Checked literally (exactly these terms, raw traces, every (h, k)) against the correction labels contracted with random u^h u^k: PHU_F3 6.1e−15, PHU_S6 6.1e−15, PHU_S3 (2D n = 6, Chern) 9.7e−14 (`h1_present.py` → `results/h1_written.md`, `results/h1_present.json`).

**Per-monomial form (addable term by term to Phase 4b).** The same result with v^ν, v^γ, v^μ and ∂∂ε^ν, ∂∂ε^γ as separate factors (the Phase 4b blocks, over (ε^γ − ε^ν)²) is form (a) of `results/h1_written.md` (88 written terms; literal check 9.3e−15, 6.6e−15, 1.6e−13). The difference form above follows from it because, for the named coefficients, the v^ν block equals minus (the v^γ block plus the μ-sum of the v^μ block) — the Im[𝒯^{νγ}_{i,jk}] term of the v^ν_h block is absorbed by the three-band form of the torsion — and the ∂∂ε^ν blocks equal minus the ∂∂ε^γ blocks. The canonical coefficients (one per pivot column, 47) are in `results/translate_3D_n6.json` (frozen 75624c0).

### 1.2 Computational forms of the internal sums (option C; NOT invariants)

From band selection, Σ_{τ∉X} e^{aτ}_x e^{τb}_y = P^a ∂_xP^a (𝕀 − Σ_{c∈X} P^c) ∂_yP^b P^b and, with an energy weight, (H − ε^ν) inserted next to the complement. Each form checked as a complex trace (12 random letter and band choices, PHU_S6 and PHU_S1; worst 6.2e−15; `h1_forms.py` → `results/h1_forms.json`):
- double internal sum of (1): Σ_{σ∉{ν,γ}} Σ_{τ∉{ν,γ,σ}} Tr[e^{νγ}_i e^{γσ}_h e^{στ}_j e^{τν}_k] = Σ_{σ∉{ν,γ}} Tr[e^{νγ}_i e^{γσ}_h P^σ ∂_jP^σ (𝕀 − P^ν − P^γ − P^σ) ∂_kP^ν P^ν], and Σ_{σ∉{ν,γ}} Σ_{τ∉{ν,γ,σ}} Tr[e^{νγ}_j e^{γσ}_h e^{στ}_i e^{τν}_k] = Σ_{σ∉{ν,γ}} Tr[e^{νγ}_j e^{γσ}_h P^σ ∂_iP^σ (𝕀 − P^ν − P^γ − P^σ) ∂_kP^ν P^ν] (the two double sums of (1));
- σ sums of (2), next to the weighted μ: Σ_{σ∉{ν,γ,μ}} Tr[e^{νγ}_i e^{γμ}_h e^{μσ}_j e^{σν}_k] = Tr[e^{νγ}_i e^{γμ}_h P^μ ∂_jP^μ (𝕀 − P^ν − P^γ − P^μ) ∂_kP^ν P^ν]; Σ_{σ∉{ν,γ,μ}} Tr[e^{νγ}_i e^{γσ}_h e^{σμ}_j e^{μν}_k] = Tr[e^{νγ}_i P^γ ∂_hP^γ (𝕀 − P^ν − P^γ − P^μ) ∂_jP^μ P^μ e^{μν}_k] (the other letter placements of (2) follow by renaming the letters in the same identity);
- energy-weighted μ sums of (2): Σ_{μ∉{ν,γ}} (ε^μ − ε^ν) Q^{νμ}_{jk} = −Tr[P^ν ∂_kP^ν (𝕀 − P^ν − P^γ)(H − ε^ν) ∂_jP^ν P^ν]; Σ_{μ∉{ν,γ}} (ε^μ − ε^ν) Q^{γμ}_{jk} = −Tr[P^γ ∂_kP^γ (𝕀 − P^ν − P^γ)(H − ε^ν) ∂_jP^γ P^γ] (g = Re[Q], Ω = −2 Im[Q]); Σ_{μ∉{ν,γ}} (ε^μ − ε^ν) Tr[e^{νμ}_h e^{μγ}_i ∂_k e^{γν}_j] = Tr[P^ν ∂_hP^ν (𝕀 − P^ν − P^γ)(H − ε^ν) ∂_iP^γ P^γ ∂_k e^{γν}_j]; Σ_{μ∉{ν,γ}} (ε^μ − ε^ν) Tr[e^{νμ}_i e^{μγ}_h ∂_k e^{γν}_j] = Tr[P^ν ∂_iP^ν (𝕀 − P^ν − P^γ)(H − ε^ν) ∂_hP^γ P^γ ∂_k e^{γν}_j];
- unit-weight single sums: Σ_{σ∉{ν,γ}} Tr[e^{νγ}_i e^{γσ}_j e^{σν}_k] = Tr[e^{νγ}_i P^γ ∂_jP^γ (𝕀 − P^ν − P^γ) ∂_kP^ν P^ν] (∂ of the summed triple is ∂ of this trace); Σ_{σ∉{ν,γ}} Tr[e^{νσ}_h e^{σγ}_i ∂_k e^{γν}_j] = Tr[P^ν ∂_hP^ν (𝕀 − P^ν − P^γ) ∂_iP^γ P^γ ∂_k e^{γν}_j].
- **No single-trace collapsed form:** the weighted sums of ∂(triple) and of J6 traces whose derivative sits on a link of μ, the unit-weight J6 sums with the derivative on the σ link, and the velocity-weighted v^μ sums (they would need Σ_μ P^μ ∂H P^μ). These stay as explicit internal sums.

### 1.3 Band-summed

The band-summed correction is Σ_{ν∈occ} Σ_{γ∉occ} of §1.1, term by term. **The orientation rule (conventions Section 5) holds term by term**: an unoccupied band enters only as the γ of an (occupied ν, unoccupied γ) pair; μ, σ, τ are internal sums of the pair over all other bands, regardless of occupation (option C); no tensor of two explicitly enumerated unoccupied bands occurs. Checked against the band-summed labels for every occupation pattern with 1–3 occupied bands (non-adjacent included): ≤ 1.7e−13 (development), ≤ 3.5e−14 (held-out).

### 1.4 H2: the complete conserved-current order-q² summand

**Rule check (user decision, 22 November).** Estimated in the plan at 7–15 min; measured: combination 0.1 s, development validation 15.0 min, held-out 7.3 min, written form 12 s: about 22 min in total, no run needing approval. Done.

**Construction.** The canonical elimination keeps its pivot columns from the column order alone and solves for the coefficients linearly, so the canonical form of (Phase 4b + correction) is the block-by-block sum whenever the two runs kept the same columns. They did, in all 12 shared blocks (`h2_combine.py` → `results/h2_complete.json`; Phase 4b source `q2_named/results/translate_3D_n6.json`, frozen 425fcd4). 76 terms.

**What the correction does to Phase 4b** (written-form terms of `phu_phase4b.md` §1.1):
- **cancels (3):** ⅛ g^γ_{hi} Ω^{νγ}_{jk} (no energy factor); −⅛ ((ε^μ − ε^ν)/(ε^γ − ε^ν)) Ω^{νγ}_{hi} g^{νμ}_{jk} and +⅛ ((ε^μ − ε^ν)/(ε^γ − ε^ν)) Ω^{νγ}_{hi} g^{γμ}_{jk};
- **new (3):** g^ν_{hk} Ω^{νγ}_{ij}, the J4 trace Im[Tr[∂_h e^{γν}_i ∂_k e^{νγ}_j]] (both with no energy factor), and ((ε^μ − ε^ν)/(ε^γ − ε^ν)) Re[Tr[e^{νμ}_h e^{μγ}_i ∂_k e^{γν}_j]];
- **changes (41 canonical terms):** every other term of the blocks 1, (ε^μ − ε^ν), the one-velocity blocks and the acceleration blocks (for example ∂_h∂_kΩ^{νγ}_{ij}: −⅛ → −1/6 in the written form);
- **leaves unchanged (32):** the blocks without a correction: (ε^μ − ε^ν)², the four-state block (ε^μ − ε^ν)(ε^λ − ε^ν), every block with two velocities, and the terms of the changed blocks on which the correction has no coefficient (g^γ_{hk} Ω^{νγ}_{ij}, Σ_σ g^{νσ}_{hk} Ω^{γσ}_{ij}, and the (ε^μ − ε^ν) products listed in the file).

**Validation:** against the labels with the conserved current at both vertices, 25 development models ≤ 2.4e−15 (pair-resolved), ≤ 2.7e−15 (band-summed); held-out PHU_E1–E9 ≤ 2.6e−15, ≤ 2.9e−15; the written form below, literally, ≤ 2.5e−15 (`h2_present.py`).

**The complete summand written out** (per Phase 4b monomial; every i, j partner written; status relative to Phase 4b in brackets):


**(ε^γ − ε^ν) (ε^γ − ε^ν)** / (ε^γ − ε^ν)²

  − 1/6 ∂_h∂_kΩ^{νγ}_{ij}   [changed]
  − 1/6 g^ν_{hi} Ω^{νγ}_{jk}   [changed]
  + 1/6 g^ν_{hj} Ω^{νγ}_{ik}   [changed]
  − 1/12 g^ν_{hk} Ω^{νγ}_{ij}   [new]
  − 1/6 Ω^ν_{hi} g^{νγ}_{jk}   [changed]
  + 1/6 Ω^ν_{hj} g^{νγ}_{ik}   [changed]
  + 1/4 g^γ_{hk} Ω^{νγ}_{ij}   [unchanged]
  − 1/3 Ω^γ_{hi} g^{νγ}_{jk}   [changed]
  + 1/3 Ω^γ_{hj} g^{νγ}_{ik}   [changed]
  + 1/12 Im[Tr[∂_h e^{γν}_i ∂_k e^{νγ}_j]]   [new]
  − 1/12 Im[Tr[∂_h e^{γν}_j ∂_k e^{νγ}_i]]   [new]
  + 1/3 Σ_{σ∉{ν,γ}} Re[∂_hTr[e^{νγ}_i e^{γσ}_j e^{σν}_k]]   [changed]
  − 1/3 Σ_{σ∉{ν,γ}} Re[∂_hTr[e^{νγ}_j e^{γσ}_i e^{σν}_k]]   [changed]
  − 1/3 Σ_{σ∉{ν,γ}} Re[∂_iTr[e^{νγ}_j e^{γσ}_h e^{σν}_k]]   [changed]
  + 1/3 Σ_{σ∉{ν,γ}} Re[∂_jTr[e^{νγ}_i e^{γσ}_h e^{σν}_k]]   [changed]
  − 1/3 Σ_{σ∉{ν,γ}} Re[Tr[e^{νγ}_i e^{γσ}_h ∂_j e^{σν}_k]]   [changed]
  + 1/3 Σ_{σ∉{ν,γ}} Re[Tr[e^{νγ}_j e^{γσ}_h ∂_i e^{σν}_k]]   [changed]
  − 1/6 Σ_{σ∉{ν,γ}} Re[Tr[e^{νσ}_h e^{σγ}_i ∂_k e^{γν}_j]]   [changed]
  + 1/6 Σ_{σ∉{ν,γ}} Re[Tr[e^{νσ}_h e^{σγ}_j ∂_k e^{γν}_i]]   [changed]
  + 1/3 Σ_{σ∉{ν,γ}} Re[Tr[e^{νσ}_h e^{σγ}_k ∂_i e^{γν}_j]]   [changed]
  − 1/3 Σ_{σ∉{ν,γ}} Re[Tr[e^{νσ}_h e^{σγ}_k ∂_j e^{γν}_i]]   [changed]
  − 1/4 Σ_{σ∉{ν,γ}} g^{νσ}_{hk} Ω^{γσ}_{ij}   [unchanged]
  − 1/3 Σ_{σ∉{ν,γ}} Σ_{τ∉{ν,γ,σ}} Im[Tr[e^{νγ}_i e^{γσ}_h e^{στ}_j e^{τν}_k]]   [changed]
  + 1/3 Σ_{σ∉{ν,γ}} Σ_{τ∉{ν,γ,σ}} Im[Tr[e^{νγ}_j e^{γσ}_h e^{στ}_i e^{τν}_k]]   [changed]
  + 1/4 Σ_{σ∉{ν,γ}} Σ_{τ∉{ν,γ,σ}} Im[Tr[e^{νσ}_h e^{σγ}_i e^{γτ}_j e^{τν}_k]]   [unchanged]
  − 1/4 Σ_{σ∉{ν,γ}} Σ_{τ∉{ν,γ,σ}} Im[Tr[e^{νσ}_h e^{σγ}_j e^{γτ}_i e^{τν}_k]]   [unchanged]

**(ε^γ − ε^ν) (ε^μ − ε^ν)** / (ε^γ − ε^ν)²

  + 1/3 Σ_{μ∉{ν,γ}} ((ε^γ − ε^ν) (ε^μ − ε^ν)/(ε^γ − ε^ν)²) g^{νγ}_{hi} Ω^{νμ}_{jk}   [changed]
  − 1/3 Σ_{μ∉{ν,γ}} ((ε^γ − ε^ν) (ε^μ − ε^ν)/(ε^γ − ε^ν)²) g^{νγ}_{hj} Ω^{νμ}_{ik}   [changed]
  + 1/3 Σ_{μ∉{ν,γ}} ((ε^γ − ε^ν) (ε^μ − ε^ν)/(ε^γ − ε^ν)²) g^{νγ}_{hi} Ω^{γμ}_{jk}   [changed]
  − 1/3 Σ_{μ∉{ν,γ}} ((ε^γ − ε^ν) (ε^μ − ε^ν)/(ε^γ − ε^ν)²) g^{νγ}_{hj} Ω^{γμ}_{ik}   [changed]
  + 1/4 Σ_{μ∉{ν,γ}} ((ε^γ − ε^ν) (ε^μ − ε^ν)/(ε^γ − ε^ν)²) g^{νμ}_{hi} Ω^{γμ}_{jk}   [unchanged]
  − 1/4 Σ_{μ∉{ν,γ}} ((ε^γ − ε^ν) (ε^μ − ε^ν)/(ε^γ − ε^ν)²) g^{νμ}_{hj} Ω^{γμ}_{ik}   [unchanged]
  + 1/2 Σ_{μ∉{ν,γ}} ((ε^γ − ε^ν) (ε^μ − ε^ν)/(ε^γ − ε^ν)²) g^{νμ}_{hk} Ω^{γμ}_{ij}   [unchanged]
  − 1/4 Σ_{μ∉{ν,γ}} ((ε^γ − ε^ν) (ε^μ − ε^ν)/(ε^γ − ε^ν)²) Ω^{νμ}_{hi} g^{γμ}_{jk}   [unchanged]
  + 1/4 Σ_{μ∉{ν,γ}} ((ε^γ − ε^ν) (ε^μ − ε^ν)/(ε^γ − ε^ν)²) Ω^{νμ}_{hj} g^{γμ}_{ik}   [unchanged]
  − 2/3 Σ_{μ∉{ν,γ}} ((ε^γ − ε^ν) (ε^μ − ε^ν)/(ε^γ − ε^ν)²) Re[∂_hTr[e^{νγ}_i e^{γμ}_j e^{μν}_k]]   [changed]
  + 2/3 Σ_{μ∉{ν,γ}} ((ε^γ − ε^ν) (ε^μ − ε^ν)/(ε^γ − ε^ν)²) Re[∂_hTr[e^{νγ}_j e^{γμ}_i e^{μν}_k]]   [changed]
  + 2/3 Σ_{μ∉{ν,γ}} ((ε^γ − ε^ν) (ε^μ − ε^ν)/(ε^γ − ε^ν)²) Re[∂_hTr[e^{νγ}_i e^{γμ}_k e^{μν}_j]]   [changed]
  − 2/3 Σ_{μ∉{ν,γ}} ((ε^γ − ε^ν) (ε^μ − ε^ν)/(ε^γ − ε^ν)²) Re[∂_hTr[e^{νγ}_j e^{γμ}_k e^{μν}_i]]   [changed]
  − 1/3 Σ_{μ∉{ν,γ}} ((ε^γ − ε^ν) (ε^μ − ε^ν)/(ε^γ − ε^ν)²) Re[Tr[e^{νγ}_i e^{γμ}_h ∂_k e^{μν}_j]]   [changed]
  + 1/3 Σ_{μ∉{ν,γ}} ((ε^γ − ε^ν) (ε^μ − ε^ν)/(ε^γ − ε^ν)²) Re[Tr[e^{νγ}_j e^{γμ}_h ∂_k e^{μν}_i]]   [changed]
  + 1/3 Σ_{μ∉{ν,γ}} ((ε^γ − ε^ν) (ε^μ − ε^ν)/(ε^γ − ε^ν)²) Re[Tr[e^{νγ}_i e^{γμ}_j ∂_h e^{μν}_k]]   [changed]
  − 1/3 Σ_{μ∉{ν,γ}} ((ε^γ − ε^ν) (ε^μ − ε^ν)/(ε^γ − ε^ν)²) Re[Tr[e^{νγ}_j e^{γμ}_i ∂_h e^{μν}_k]]   [changed]
  − 1/6 Σ_{μ∉{ν,γ}} ((ε^γ − ε^ν) (ε^μ − ε^ν)/(ε^γ − ε^ν)²) Re[Tr[e^{νμ}_h e^{μγ}_i ∂_k e^{γν}_j]]   [new]
  + 1/6 Σ_{μ∉{ν,γ}} ((ε^γ − ε^ν) (ε^μ − ε^ν)/(ε^γ − ε^ν)²) Re[Tr[e^{νμ}_h e^{μγ}_j ∂_k e^{γν}_i]]   [new]
  + 1/6 Σ_{μ∉{ν,γ}} ((ε^γ − ε^ν) (ε^μ − ε^ν)/(ε^γ − ε^ν)²) Re[Tr[e^{νμ}_i e^{μγ}_h ∂_k e^{γν}_j]]   [changed]
  − 1/6 Σ_{μ∉{ν,γ}} ((ε^γ − ε^ν) (ε^μ − ε^ν)/(ε^γ − ε^ν)²) Re[Tr[e^{νμ}_j e^{μγ}_h ∂_k e^{γν}_i]]   [changed]
  − 1/3 Σ_{μ∉{ν,γ}} ((ε^γ − ε^ν) (ε^μ − ε^ν)/(ε^γ − ε^ν)²) Σ_{σ∉{ν,γ,μ}} Im[Tr[e^{νγ}_i e^{γμ}_h e^{μσ}_j e^{σν}_k]]   [changed]
  + 1/3 Σ_{μ∉{ν,γ}} ((ε^γ − ε^ν) (ε^μ − ε^ν)/(ε^γ − ε^ν)²) Σ_{σ∉{ν,γ,μ}} Im[Tr[e^{νγ}_j e^{γμ}_h e^{μσ}_i e^{σν}_k]]   [changed]
  + 1/3 Σ_{μ∉{ν,γ}} ((ε^γ − ε^ν) (ε^μ − ε^ν)/(ε^γ − ε^ν)²) Σ_{σ∉{ν,γ,μ}} Im[Tr[e^{νγ}_i e^{γμ}_j e^{μσ}_h e^{σν}_k]]   [changed]
  − 1/3 Σ_{μ∉{ν,γ}} ((ε^γ − ε^ν) (ε^μ − ε^ν)/(ε^γ − ε^ν)²) Σ_{σ∉{ν,γ,μ}} Im[Tr[e^{νγ}_j e^{γμ}_i e^{μσ}_h e^{σν}_k]]   [changed]
  + 1/3 Σ_{μ∉{ν,γ}} ((ε^γ − ε^ν) (ε^μ − ε^ν)/(ε^γ − ε^ν)²) Σ_{σ∉{ν,γ,μ}} Im[Tr[e^{νγ}_i e^{γσ}_h e^{σμ}_j e^{μν}_k]]   [changed]
  − 1/3 Σ_{μ∉{ν,γ}} ((ε^γ − ε^ν) (ε^μ − ε^ν)/(ε^γ − ε^ν)²) Σ_{σ∉{ν,γ,μ}} Im[Tr[e^{νγ}_j e^{γσ}_h e^{σμ}_i e^{μν}_k]]   [changed]
  − 1/3 Σ_{μ∉{ν,γ}} ((ε^γ − ε^ν) (ε^μ − ε^ν)/(ε^γ − ε^ν)²) Σ_{σ∉{ν,γ,μ}} Im[Tr[e^{νγ}_i e^{γσ}_h e^{σμ}_k e^{μν}_j]]   [changed]
  + 1/3 Σ_{μ∉{ν,γ}} ((ε^γ − ε^ν) (ε^μ − ε^ν)/(ε^γ − ε^ν)²) Σ_{σ∉{ν,γ,μ}} Im[Tr[e^{νγ}_j e^{γσ}_h e^{σμ}_k e^{μν}_i]]   [changed]
  − 1/2 Σ_{μ∉{ν,γ}} ((ε^γ − ε^ν) (ε^μ − ε^ν)/(ε^γ − ε^ν)²) Σ_{σ∉{ν,γ,μ}} Im[Tr[e^{νμ}_h e^{μγ}_i e^{γσ}_j e^{σν}_k]]   [unchanged]
  + 1/2 Σ_{μ∉{ν,γ}} ((ε^γ − ε^ν) (ε^μ − ε^ν)/(ε^γ − ε^ν)²) Σ_{σ∉{ν,γ,μ}} Im[Tr[e^{νμ}_h e^{μγ}_j e^{γσ}_i e^{σν}_k]]   [unchanged]
  + 1/2 Σ_{μ∉{ν,γ}} ((ε^γ − ε^ν) (ε^μ − ε^ν)/(ε^γ − ε^ν)²) Σ_{σ∉{ν,γ,μ}} Im[Tr[e^{νμ}_i e^{μγ}_h e^{γσ}_j e^{σν}_k]]   [unchanged]
  − 1/2 Σ_{μ∉{ν,γ}} ((ε^γ − ε^ν) (ε^μ − ε^ν)/(ε^γ − ε^ν)²) Σ_{σ∉{ν,γ,μ}} Im[Tr[e^{νμ}_j e^{μγ}_h e^{γσ}_i e^{σν}_k]]   [unchanged]

**(ε^λ − ε^ν) (ε^μ − ε^ν)** / (ε^γ − ε^ν)²

  + 1/4 Σ_{μ∉{ν,γ}} Σ_{λ∉{ν,γ,μ}} ((ε^λ − ε^ν) (ε^μ − ε^ν)/(ε^γ − ε^ν)²) Im[Tr[e^{νμ}_h e^{μγ}_i e^{γλ}_j e^{λν}_k]]   [unchanged]
  − 1/4 Σ_{μ∉{ν,γ}} Σ_{λ∉{ν,γ,μ}} ((ε^λ − ε^ν) (ε^μ − ε^ν)/(ε^γ − ε^ν)²) Im[Tr[e^{νμ}_h e^{μγ}_j e^{γλ}_i e^{λν}_k]]   [unchanged]
  − 1/2 Σ_{μ∉{ν,γ}} Σ_{λ∉{ν,γ,μ}} ((ε^λ − ε^ν) (ε^μ − ε^ν)/(ε^γ − ε^ν)²) Im[Tr[e^{νμ}_h e^{μγ}_i e^{γλ}_k e^{λν}_j]]   [unchanged]
  + 1/2 Σ_{μ∉{ν,γ}} Σ_{λ∉{ν,γ,μ}} ((ε^λ − ε^ν) (ε^μ − ε^ν)/(ε^γ − ε^ν)²) Im[Tr[e^{νμ}_h e^{μγ}_j e^{γλ}_k e^{λν}_i]]   [unchanged]
  + 1/4 Σ_{μ∉{ν,γ}} Σ_{λ∉{ν,γ,μ}} ((ε^λ − ε^ν) (ε^μ − ε^ν)/(ε^γ − ε^ν)²) Im[Tr[e^{νμ}_i e^{μγ}_h e^{γλ}_k e^{λν}_j]]   [unchanged]
  − 1/4 Σ_{μ∉{ν,γ}} Σ_{λ∉{ν,γ,μ}} ((ε^λ − ε^ν) (ε^μ − ε^ν)/(ε^γ − ε^ν)²) Im[Tr[e^{νμ}_j e^{μγ}_h e^{γλ}_k e^{λν}_i]]   [unchanged]

**(ε^μ − ε^ν) (ε^μ − ε^ν)** / (ε^γ − ε^ν)²

  − 1/4 Σ_{μ∉{ν,γ}} ((ε^μ − ε^ν) (ε^μ − ε^ν)/(ε^γ − ε^ν)²) g^{νμ}_{hi} Ω^{γμ}_{jk}   [unchanged]
  + 1/4 Σ_{μ∉{ν,γ}} ((ε^μ − ε^ν) (ε^μ − ε^ν)/(ε^γ − ε^ν)²) g^{νμ}_{hj} Ω^{γμ}_{ik}   [unchanged]
  − 1/4 Σ_{μ∉{ν,γ}} ((ε^μ − ε^ν) (ε^μ − ε^ν)/(ε^γ − ε^ν)²) g^{νμ}_{hk} Ω^{γμ}_{ij}   [unchanged]
  + 1/4 Σ_{μ∉{ν,γ}} ((ε^μ − ε^ν) (ε^μ − ε^ν)/(ε^γ − ε^ν)²) Ω^{νμ}_{hi} g^{γμ}_{jk}   [unchanged]
  − 1/4 Σ_{μ∉{ν,γ}} ((ε^μ − ε^ν) (ε^μ − ε^ν)/(ε^γ − ε^ν)²) Ω^{νμ}_{hj} g^{γμ}_{ik}   [unchanged]
  + 1/4 Σ_{μ∉{ν,γ}} ((ε^μ − ε^ν) (ε^μ − ε^ν)/(ε^γ − ε^ν)²) Ω^{νμ}_{ij} g^{γμ}_{hk}   [unchanged]

**v^γ_h (ε^γ − ε^ν)** / (ε^γ − ε^ν)²

  + 5/12 (v^γ_h (ε^γ − ε^ν)/(ε^γ − ε^ν)²) ∂_kΩ^{νγ}_{ij}   [changed]
  − 5/6 (v^γ_h (ε^γ − ε^ν)/(ε^γ − ε^ν)²) Σ_{σ∉{ν,γ}} Re[Tr[e^{νγ}_i e^{γσ}_j e^{σν}_k]]   [changed]
  + 5/6 (v^γ_h (ε^γ − ε^ν)/(ε^γ − ε^ν)²) Σ_{σ∉{ν,γ}} Re[Tr[e^{νγ}_j e^{γσ}_i e^{σν}_k]]   [changed]

**v^γ_h (ε^μ − ε^ν)** / (ε^γ − ε^ν)²

  + 3/2 Σ_{μ∉{ν,γ}} (v^γ_h (ε^μ − ε^ν)/(ε^γ − ε^ν)²) Re[Tr[e^{νγ}_i e^{γμ}_j e^{μν}_k]]   [unchanged]
  − 3/2 Σ_{μ∉{ν,γ}} (v^γ_h (ε^μ − ε^ν)/(ε^γ − ε^ν)²) Re[Tr[e^{νγ}_j e^{γμ}_i e^{μν}_k]]   [unchanged]
  − 3/2 Σ_{μ∉{ν,γ}} (v^γ_h (ε^μ − ε^ν)/(ε^γ − ε^ν)²) Re[Tr[e^{νγ}_i e^{γμ}_k e^{μν}_j]]   [unchanged]
  + 3/2 Σ_{μ∉{ν,γ}} (v^γ_h (ε^μ − ε^ν)/(ε^γ − ε^ν)²) Re[Tr[e^{νγ}_j e^{γμ}_k e^{μν}_i]]   [unchanged]

**v^γ_i (ε^γ − ε^ν)** / (ε^γ − ε^ν)²

  + 7/36 (v^γ_i (ε^γ − ε^ν)/(ε^γ − ε^ν)²) ∂_hΩ^{νγ}_{jk}   [changed]
  − 7/36 (v^γ_j (ε^γ − ε^ν)/(ε^γ − ε^ν)²) ∂_hΩ^{νγ}_{ik}   [changed]
  + 1/6 (v^γ_i (ε^γ − ε^ν)/(ε^γ − ε^ν)²) T^{νγ}_{hjk}   [changed]
  − 1/6 (v^γ_j (ε^γ − ε^ν)/(ε^γ − ε^ν)²) T^{νγ}_{hik}   [changed]
  − 1/18 (v^γ_i (ε^γ − ε^ν)/(ε^γ − ε^ν)²) Im[𝒯^{νγ}_{h,jk}]   [changed]
  + 1/18 (v^γ_j (ε^γ − ε^ν)/(ε^γ − ε^ν)²) Im[𝒯^{νγ}_{h,ik}]   [changed]
  + 1/2 (v^γ_i (ε^γ − ε^ν)/(ε^γ − ε^ν)²) Σ_{σ∉{ν,γ}} Re[Tr[e^{νγ}_h e^{γσ}_j e^{σν}_k]]   [unchanged]
  − 1/2 (v^γ_j (ε^γ − ε^ν)/(ε^γ − ε^ν)²) Σ_{σ∉{ν,γ}} Re[Tr[e^{νγ}_h e^{γσ}_i e^{σν}_k]]   [unchanged]
  − 1/3 (v^γ_i (ε^γ − ε^ν)/(ε^γ − ε^ν)²) Σ_{σ∉{ν,γ}} Re[Tr[e^{νγ}_j e^{γσ}_h e^{σν}_k]]   [changed]
  + 1/3 (v^γ_j (ε^γ − ε^ν)/(ε^γ − ε^ν)²) Σ_{σ∉{ν,γ}} Re[Tr[e^{νγ}_i e^{γσ}_h e^{σν}_k]]   [changed]

**v^γ_i (ε^μ − ε^ν)** / (ε^γ − ε^ν)²

  − 1/2 Σ_{μ∉{ν,γ}} (v^γ_i (ε^μ − ε^ν)/(ε^γ − ε^ν)²) Re[Tr[e^{νγ}_h e^{γμ}_j e^{μν}_k]]   [unchanged]
  + 1/2 Σ_{μ∉{ν,γ}} (v^γ_j (ε^μ − ε^ν)/(ε^γ − ε^ν)²) Re[Tr[e^{νγ}_h e^{γμ}_i e^{μν}_k]]   [unchanged]
  + 1/2 Σ_{μ∉{ν,γ}} (v^γ_i (ε^μ − ε^ν)/(ε^γ − ε^ν)²) Re[Tr[e^{νγ}_h e^{γμ}_k e^{μν}_j]]   [unchanged]
  − 1/2 Σ_{μ∉{ν,γ}} (v^γ_j (ε^μ − ε^ν)/(ε^γ − ε^ν)²) Re[Tr[e^{νγ}_h e^{γμ}_k e^{μν}_i]]   [unchanged]

**v^μ_h (ε^γ − ε^ν)** / (ε^γ − ε^ν)²

  − 2/3 Σ_{μ∉{ν,γ}} (v^μ_h (ε^γ − ε^ν)/(ε^γ − ε^ν)²) Re[Tr[e^{νγ}_i e^{γμ}_j e^{μν}_k]]   [changed]
  + 2/3 Σ_{μ∉{ν,γ}} (v^μ_h (ε^γ − ε^ν)/(ε^γ − ε^ν)²) Re[Tr[e^{νγ}_j e^{γμ}_i e^{μν}_k]]   [changed]
  + 1/3 Σ_{μ∉{ν,γ}} (v^μ_h (ε^γ − ε^ν)/(ε^γ − ε^ν)²) Re[Tr[e^{νγ}_i e^{γμ}_k e^{μν}_j]]   [changed]
  − 1/3 Σ_{μ∉{ν,γ}} (v^μ_h (ε^γ − ε^ν)/(ε^γ − ε^ν)²) Re[Tr[e^{νγ}_j e^{γμ}_k e^{μν}_i]]   [changed]

**v^μ_i (ε^γ − ε^ν)** / (ε^γ − ε^ν)²

  − 1/3 Σ_{μ∉{ν,γ}} (v^μ_i (ε^γ − ε^ν)/(ε^γ − ε^ν)²) Re[Tr[e^{νγ}_j e^{γμ}_h e^{μν}_k]]   [changed]
  + 1/3 Σ_{μ∉{ν,γ}} (v^μ_j (ε^γ − ε^ν)/(ε^γ − ε^ν)²) Re[Tr[e^{νγ}_i e^{γμ}_h e^{μν}_k]]   [changed]

**v^ν_h (ε^γ − ε^ν)** / (ε^γ − ε^ν)²

  + 7/12 (v^ν_h (ε^γ − ε^ν)/(ε^γ − ε^ν)²) ∂_kΩ^{νγ}_{ij}   [changed]
  + 1/3 (v^ν_h (ε^γ − ε^ν)/(ε^γ − ε^ν)²) Im[𝒯^{νγ}_{i,jk}]   [changed]
  − 1/3 (v^ν_h (ε^γ − ε^ν)/(ε^γ − ε^ν)²) Im[𝒯^{νγ}_{j,ik}]   [changed]
  − 5/6 (v^ν_h (ε^γ − ε^ν)/(ε^γ − ε^ν)²) Σ_{σ∉{ν,γ}} Re[Tr[e^{νγ}_i e^{γσ}_j e^{σν}_k]]   [changed]
  + 5/6 (v^ν_h (ε^γ − ε^ν)/(ε^γ − ε^ν)²) Σ_{σ∉{ν,γ}} Re[Tr[e^{νγ}_j e^{γσ}_i e^{σν}_k]]   [changed]

**v^ν_h (ε^μ − ε^ν)** / (ε^γ − ε^ν)²

  + 1/2 Σ_{μ∉{ν,γ}} (v^ν_h (ε^μ − ε^ν)/(ε^γ − ε^ν)²) Re[Tr[e^{νγ}_i e^{γμ}_j e^{μν}_k]]   [unchanged]
  − 1/2 Σ_{μ∉{ν,γ}} (v^ν_h (ε^μ − ε^ν)/(ε^γ − ε^ν)²) Re[Tr[e^{νγ}_j e^{γμ}_i e^{μν}_k]]   [unchanged]
  − 1/2 Σ_{μ∉{ν,γ}} (v^ν_h (ε^μ − ε^ν)/(ε^γ − ε^ν)²) Re[Tr[e^{νγ}_i e^{γμ}_k e^{μν}_j]]   [unchanged]
  + 1/2 Σ_{μ∉{ν,γ}} (v^ν_h (ε^μ − ε^ν)/(ε^γ − ε^ν)²) Re[Tr[e^{νγ}_j e^{γμ}_k e^{μν}_i]]   [unchanged]

**v^ν_i (ε^γ − ε^ν)** / (ε^γ − ε^ν)²

  + 11/36 (v^ν_i (ε^γ − ε^ν)/(ε^γ − ε^ν)²) ∂_hΩ^{νγ}_{jk}   [changed]
  − 11/36 (v^ν_j (ε^γ − ε^ν)/(ε^γ − ε^ν)²) ∂_hΩ^{νγ}_{ik}   [changed]
  − 1/6 (v^ν_i (ε^γ − ε^ν)/(ε^γ − ε^ν)²) T^{νγ}_{hjk}   [changed]
  + 1/6 (v^ν_j (ε^γ − ε^ν)/(ε^γ − ε^ν)²) T^{νγ}_{hik}   [changed]
  + 1/18 (v^ν_i (ε^γ − ε^ν)/(ε^γ − ε^ν)²) Im[𝒯^{νγ}_{h,jk}]   [changed]
  − 1/18 (v^ν_j (ε^γ − ε^ν)/(ε^γ − ε^ν)²) Im[𝒯^{νγ}_{h,ik}]   [changed]
  + 1/2 (v^ν_i (ε^γ − ε^ν)/(ε^γ − ε^ν)²) Σ_{σ∉{ν,γ}} Re[Tr[e^{νγ}_h e^{γσ}_j e^{σν}_k]]   [unchanged]
  − 1/2 (v^ν_j (ε^γ − ε^ν)/(ε^γ − ε^ν)²) Σ_{σ∉{ν,γ}} Re[Tr[e^{νγ}_h e^{γσ}_i e^{σν}_k]]   [unchanged]
  − 1/3 (v^ν_i (ε^γ − ε^ν)/(ε^γ − ε^ν)²) Σ_{σ∉{ν,γ}} Re[Tr[e^{νγ}_j e^{γσ}_h e^{σν}_k]]   [changed]
  + 1/3 (v^ν_j (ε^γ − ε^ν)/(ε^γ − ε^ν)²) Σ_{σ∉{ν,γ}} Re[Tr[e^{νγ}_i e^{γσ}_h e^{σν}_k]]   [changed]

**v^ν_i (ε^μ − ε^ν)** / (ε^γ − ε^ν)²

  − 1/2 Σ_{μ∉{ν,γ}} (v^ν_i (ε^μ − ε^ν)/(ε^γ − ε^ν)²) Re[Tr[e^{νγ}_h e^{γμ}_j e^{μν}_k]]   [unchanged]
  + 1/2 Σ_{μ∉{ν,γ}} (v^ν_j (ε^μ − ε^ν)/(ε^γ − ε^ν)²) Re[Tr[e^{νγ}_h e^{γμ}_i e^{μν}_k]]   [unchanged]
  + 1/2 Σ_{μ∉{ν,γ}} (v^ν_i (ε^μ − ε^ν)/(ε^γ − ε^ν)²) Re[Tr[e^{νγ}_h e^{γμ}_k e^{μν}_j]]   [unchanged]
  − 1/2 Σ_{μ∉{ν,γ}} (v^ν_j (ε^μ − ε^ν)/(ε^γ − ε^ν)²) Re[Tr[e^{νγ}_h e^{γμ}_k e^{μν}_i]]   [unchanged]

**∂_h∂_iε^γ (ε^γ − ε^ν)** / (ε^γ − ε^ν)²

  + 1/3 (∂_h∂_iε^γ (ε^γ − ε^ν)/(ε^γ − ε^ν)²) Ω^{νγ}_{jk}   [changed]
  − 1/3 (∂_h∂_jε^γ (ε^γ − ε^ν)/(ε^γ − ε^ν)²) Ω^{νγ}_{ik}   [changed]

**∂_h∂_kε^γ (ε^γ − ε^ν)** / (ε^γ − ε^ν)²

  + 2/3 (∂_h∂_kε^γ (ε^γ − ε^ν)/(ε^γ − ε^ν)²) Ω^{νγ}_{ij}   [changed]

**v^γ_h v^γ_i** / (ε^γ − ε^ν)²

  − 3/4 (v^γ_h v^γ_i/(ε^γ − ε^ν)²) Ω^{νγ}_{jk}   [unchanged]
  + 3/4 (v^γ_h v^γ_j/(ε^γ − ε^ν)²) Ω^{νγ}_{ik}   [unchanged]

**v^γ_h v^γ_k** / (ε^γ − ε^ν)²

  − 5/4 (v^γ_h v^γ_k/(ε^γ − ε^ν)²) Ω^{νγ}_{ij}   [unchanged]

**v^γ_h v^ν_i** / (ε^γ − ε^ν)²

  − 3/4 (v^γ_h v^ν_i/(ε^γ − ε^ν)²) Ω^{νγ}_{jk}   [unchanged]
  + 3/4 (v^γ_h v^ν_j/(ε^γ − ε^ν)²) Ω^{νγ}_{ik}   [unchanged]

**v^γ_h v^ν_k** / (ε^γ − ε^ν)²

  − 3/2 (v^γ_h v^ν_k/(ε^γ − ε^ν)²) Ω^{νγ}_{ij}   [unchanged]

**v^γ_i v^ν_h** / (ε^γ − ε^ν)²

  − 1/4 (v^γ_i v^ν_h/(ε^γ − ε^ν)²) Ω^{νγ}_{jk}   [unchanged]
  + 1/4 (v^γ_j v^ν_h/(ε^γ − ε^ν)²) Ω^{νγ}_{ik}   [unchanged]

**∂_h∂_iε^ν (ε^γ − ε^ν)** / (ε^γ − ε^ν)²

  + 1/6 (∂_h∂_iε^ν (ε^γ − ε^ν)/(ε^γ − ε^ν)²) Ω^{νγ}_{jk}   [changed]
  − 1/6 (∂_h∂_jε^ν (ε^γ − ε^ν)/(ε^γ − ε^ν)²) Ω^{νγ}_{ik}   [changed]

**∂_h∂_kε^ν (ε^γ − ε^ν)** / (ε^γ − ε^ν)²

  + 1/3 (∂_h∂_kε^ν (ε^γ − ε^ν)/(ε^γ − ε^ν)²) Ω^{νγ}_{ij}   [changed]

**v^ν_h v^ν_i** / (ε^γ − ε^ν)²

  − 1/4 (v^ν_h v^ν_i/(ε^γ − ε^ν)²) Ω^{νγ}_{jk}   [unchanged]
  + 1/4 (v^ν_h v^ν_j/(ε^γ − ε^ν)²) Ω^{νγ}_{ik}   [unchanged]

**v^ν_h v^ν_k** / (ε^γ − ε^ν)²

  − 1/4 (v^ν_h v^ν_k/(ε^γ − ε^ν)²) Ω^{νγ}_{ij}   [unchanged]


## 2. Reductions (Task I)

### 2.1 n = 3

The general correction holds as it stands (PHU_M1–M3 2D, PHU_M9, M10 3D: pair-resolved ≤ 3.8e−15, band-summed ≤ 7.5e−15; `i_reductions.py` → `results/i_reductions.json`). With one band outside the pair it simplifies:
- the double internal sum of (1) and the four Σ_{σ∉{ν,γ,μ}} sums of J7 in (2) are empty (they need two bands outside the pair): 5 canonical terms drop, 42 remain;
- every remaining Σ_{μ∉{ν,γ}} and Σ_{σ∉{ν,γ}} has the single term μ = σ = the third band; there are no four-state terms.

Identities used: none beyond the empty sums. As in Phase 4b, the elimination on n = 3 data itself finds longer forms (55 terms in 2D, 70 in 3D; in v14 columns 64 and 75, `results/i_v14.json`): with a single third band, completeness P^ν + P^γ + P^μ = 𝕀 relates terms of different blocks, and earlier columns become available. These are n = 3-specific; the 42-term restriction of the general form is the one to use.

### 2.2 n = 2

No third band: every term with μ, σ or τ is absent. The reduced canonical form on two-band data (PHU_T1–T4 in 2D, two 3D two-band models; identical in 2D and 3D) prefers the single-state forms of ν (for n = 2: g^{νγ} = −g^ν, Ω^{νγ} = Ω^ν, g^γ = g^ν, Ω^γ = −Ω^ν, T^{νγ} = T^ν, 𝒯^{νγ} = 0). The elimination used the Phase 4b C2 list, which still carries the retired v13 column Λ̃^ν; it is replaced by its v14 decomposition, Λ̃^ν_{i,hjk} ≡ 2∂_iT^ν_{hjk} − ⅓∂_h∂_iΩ^ν_{jk} + (1/6)∂_h∂_kΩ^ν_{ij} + 4g^ν_{hi}Ω^ν_{jk} − 2g^ν_{hk}Ω^ν_{ij} in blocks antisymmetric in i, j and symmetric in h, k (as in the Phase 4b v14 restatement; substitution checked pointwise 2.7e−16; `i_v14.py`). The two-band correction, with ε^γ − ε^ν and its derivatives as energy factors:

  − 1/12 ∂_iT^ν_{hjk}
  + 1/12 ∂_jT^ν_{hik}
  + 1/72 ∂_h∂_iΩ^ν_{jk}
  − 1/72 ∂_h∂_jΩ^ν_{ik}
  − 1/72 ∂_h∂_kΩ^ν_{ij}
  − 1/6 g^ν_{hi} Ω^ν_{jk}
  + 1/6 g^ν_{hj} Ω^ν_{ik}
  + 1/6 g^ν_{hk} Ω^ν_{ij}
  + 1/12 ((v^γ_h − v^ν_h)/(ε^γ − ε^ν)) ∂_iΩ^ν_{jk}
  − 1/12 ((v^γ_h − v^ν_h)/(ε^γ − ε^ν)) ∂_jΩ^ν_{ik}
  + 1/36 ((v^γ_i − v^ν_i)/(ε^γ − ε^ν)) ∂_hΩ^ν_{jk}
  − 1/36 ((v^γ_j − v^ν_j)/(ε^γ − ε^ν)) ∂_hΩ^ν_{ik}
  − 1/12 ((v^γ_i − v^ν_i)/(ε^γ − ε^ν)) T^ν_{hjk}
  + 1/12 ((v^γ_j − v^ν_j)/(ε^γ − ε^ν)) T^ν_{hik}
  + 1/12 ((∂_h∂_iε^γ − ∂_h∂_iε^ν)/(ε^γ − ε^ν)) Ω^ν_{jk}
  − 1/12 ((∂_h∂_jε^γ − ∂_h∂_jε^ν)/(ε^γ − ε^ν)) Ω^ν_{ik}
  − 1/12 ((∂_h∂_kε^γ − ∂_h∂_kε^ν)/(ε^γ − ε^ν)) Ω^ν_{ij}


Against the correction labels on all six two-band models: ≤ 5.0e−15 (`results/i_v14.json`). In v14 columns the two-band correction contains the quantum metric (g^ν Ω^ν products) and the derivative of the skewness tensor ∂T^ν; T^ν itself appears only with a velocity difference. The user compares this with known two-band results in the Project chat (not searched here).

## 3. Notable structure

- **Energy factors.** Only one power of (ε^γ − ε^ν) in the denominator, and every energy factor is linear: an energy difference, a velocity difference or an acceleration difference (Task C proved this for the labels; at the named level the differences hold block by block). Physically: the current correction (1/24)∂_h∂_k∂_iH q^h q^k is linear in H, so the only energy dependence comes from ∂³H between ν and γ, and a common energy shift, velocity or acceleration of all bands (H → H + f[k]𝕀) changes nothing.
- **State contents.** 20 two-state, 22 three-state, 5 four-state canonical terms. The four-state content is the double internal sum of J7 in (1) and the σ sums of J7 next to the weighted μ in (2).
- **Loop traces.** J4 (two-point loop at second order) enters once, in (1); in Phase 4b it did not survive. J6 enters in (1) and (2), J7 only with internal sums. **No rank-4 single-state object** (kurtosis tensor, 𝓡, derivative terms of Q_{a,ijk}) in the general result.
- **Velocity–Berry-curvature structure.** Every acceleration term is Ω^{νγ}; every velocity term carries ∂Ω^{νγ}, T^{νγ}, Im[𝒯^{νγ}] or the real part of a triple.
- **Intrinsic and extrinsic** (`h1_intrinsic.py`, the Phase 4b F5 procedure unchanged; reduced as in Phase 4b: no inverse-metric contractions at derivative count 4; rows 3D n = 5): **18 terms intrinsic** (every g Ω product, Ω^{νγ}, ∂Ω^{νγ}, ∂∂Ω^{νγ}; residual ≤ 1e−10), **29 mixed** (T^{νγ}, Im[𝒯^{νγ}], J4, and every triple, J6 and J7 term; residual 0.24–0.995). The split is canonical in every block (the span of the intrinsic terms and that of the others meet only in 0). Caveat as in Phase 4b: at count 4 a mixed term could have more intrinsic content against the full L2.

## 4. Validation (Tasks B and G)

| Check | Result | Source |
|---|---|---|
| B1 exact jets against B2 closed form (both versions), 32 development models n = 3–6, 936,192 values | ≤ 3.4e−15 | `results/b_labels.json` |
| B1 as a plain difference of the two labels | 4.2e−13 on PHU_S4 (label 3,900 times the correction), 4.4e−16 relative to the label; the stored label uses the weight-difference series | same |
| B3 finite q (12-node Gauss–Legendre, Richardson) against B1, PHU_M1, M12, F3 | 1.0e−9, 9.8e−11, 1.1e−9; 12 against 24 nodes ≤ 3.4e−16 | `results/b_finiteq.json` |
| Task C: block model at random energies; outside-list blocks | ≤ 8.4e−15; ≤ 2.2e−15 | `results/c_blocks.json` |
| D1 against D2 (trace level), per block | ≤ 2.5e−15 | `results/d_compare.json` |
| E: canonical form on 3D and 2D n = 4–6, per block | ≤ 3.1e−15 | `results/e_universal.json` |
| G pointwise, 25 development models (n = 4, 5, 6; 2D, 3D; normal, Chern, small gap) | pair-resolved ≤ 1.8e−13 (Chern models; normal-gap models ≤ 1.3e−14), band-summed ≤ 1.7e−13 | `results/g_pointwise_correction.json` |
| G finite q (literal conserved minus midpoint summand), PHU_F3, S3, S6 | 1.9e−10, 1.1e−8 (Chern), 3.2e−10 | `results/g_finiteq_correction.json` |
| G universality per summed band, n = 6, 68 columns | ≤ 9.3e−14 | `results/g_universality_correction.json` |
| G reality and antisymmetry per i, j partner group, 47 terms | real by construction; i, j antisymmetry ≤ 3.8e−16, h, k symmetry ≤ 9.2e−16; none fails | `results/g_symmetry_correction.json` |
| **G held-out PHU_E1–E9, once** (after 75624c0 and 0086ce5) | correction ≤ 3.7e−14 (PHU_E3, small gap), band-summed ≤ 3.5e−14; complete ≤ 2.6e−15, ≤ 2.9e−15 | `results/g_heldout_correction.json`, `g_heldout_complete.json` |
| H2 complete summand, 25 development models | ≤ 2.4e−15, band-summed ≤ 2.7e−15 | `results/g_pointwise_complete.json` |
| n = 3, n = 2 | ≤ 7.5e−15; ≤ 5.1e−15 | `results/i_reductions.json` |

PHU_E1–E9 are now exposed. **Conditioning.** The largest errors (1e−13) are on Chern models, where projector derivatives are large: on PHU_S4 |∂³P| reaches 909 times the largest correction, and the trace-level formula reproduces the label to 5.8e−13 there (block form; 75–115 times and ≤ 1.4e−14 on the other models tested). The closed form B2 uses ∂³H directly and is better conditioned.

## 5. ML methods (for the course report)

**5.1 The problem.** Identify a known function (the correction label, exact) in named geometric invariants, uniquely and for every n, with a trace-level formula obtained independently by a fit and by derivation.

**5.2 Energy-monomial blocking.** At fixed projectors every energy jet is a free variable, so the label is tested as a function of 120 energy variables (3D n = 6) by one evaluation per variable plus 12 random checks, all batched over the point axis (33 s for six data sets). Result: the label is exactly linear in them over (ε^γ − ε^ν), with 12 nonzero blocks. Each block is then a separate, purely geometric problem: the largest matrix in Task E is 7,296 rows × 2,073 columns (0.12 GB); a joint named fit of all energy factors would have the 4,171 listed columns at once (about 14,600 rows at 3.5 per column, 0.49 GB per copy, rank cost about 2.5e11 against 3.1e10 for the largest block), and its rows would need energy sampling.

**5.3 Library sizes.**

| Library | columns | independent | rows |
|---|---|---|---|
| D1 trace library (rule-generated B.4 shape), blocks 1 / (ε^μ − ε^ν) / v^ν / v^γ / v^μ / ∂∂ε^ν / ∂∂ε^γ | 648 / 810 / 864 / 864 / 1,080 / 432 / 432 (5,130) | 33 / 36 / 18 / 18 / 12 / 3 / 3 (123) | 3,840–4,320 |
| C2 named columns per block (3D n = 6), factor 1 / (ε^μ − ε^ν) | 1,395 / 2,073 | 118 / 336 | 4,928 / 7,296 |
| F named library (Task C factors × C2, reduced per block on 3D n = 5) | 4,171 | 655 | 2,304 (fit) + 2,304 (validation) |

**5.4 Fit route against exact route (Task D).** The fit (least squares with one pruning pass on the frozen D1 library) and the derivation agree as functions to ≤ 2.5e−15 in every block; the fit uses 13 traces, the derivation 12. They differ only by the product rule of P^ν P^γ = 0 (for example, in the v^ν block the derivation's Tr[P^ν ∂_h∂_kP^ν P^γ ∂_jP^ν] equals the fit's Tr[P^ν ∂_jP^ν ∂_h∂_kP^γ P^ν] + 2 Tr[P^ν ∂_jP^ν ∂_hP^γ ∂_kP^ν] after projection).

**5.5 Canonical elimination against least squares and LASSO (Task F).**

| Method | data | terms | residual | equals the canonical form? |
|---|---|---|---|---|
| preference-ordered elimination (E), per block | 3D n = 4, 5, 6 separately | 47 (n = 5, 6); 147 (n = 4) | rational ≤ 3.0e−15 | n = 5 = n = 6 term by term; n = 4 forms fail on n = 6 (0.003, 1.1) |
| least squares + one pruning pass, on the reduced C2 library | 3D n = 5 labels, 2,304 × 655 | 47 | 3.8e−15 (validation 2.5e−15) | **yes, term by term in all 12 blocks** (as functions on n = 6 ≤ 1.0e−14) |
| LASSO once (collaborator's solver, λ = 1e−6 · max correlation) | the same | 651 of 655 selected | 2.0e−2 (validation 6.8e−2) | no; not converged (normalized KKT 1.3e−4 after 20,000 sweeps) |

Reading: when the library is first reduced per block to an independent subset in the preferred order, least squares has a unique answer, and it is the canonical form (the reduction does the selection; unlike Phase 4b, where the composite library let least squares pick an n = 5-only relation). LASSO on the same columns spreads the weight over almost all of them and does not reach an exact answer, as in Phases 2 and 4b.

**5.6 Measured run times and peak memory against the plan** (`/usr/bin/time -l`, one job at a time; swap 8.9 GB of old swap, never growing):

| Task | planned | measured | peak memory |
|---|---|---|---|
| A: held-out draw; label re-check | 7 min | 1.9 min; 4 s | 0.30 GB |
| B: labels (32 models); finite q | 10–20 min | 22 s; 7 s | 0.19 GB |
| C: blocking (6 data sets) | 10–15 min | 33 s | 0.48 GB |
| D: library; fit; derivation and comparison | 10 min | 23 s; 2 s; 9 s | 0.42 GB |
| E: 3D n = 4, 5, 6; universality | 3, 7, 12 min; 1 min | 2.3, 6.6, 11.4 min; 29 s | 2.41 GB |
| F: library; fit and LASSO | 20 min | 6.4 min; 5.2 min | 2.18 GB |
| G: pointwise; finite q; universality; symmetry; held-out | 20 min | 8.3 min; 3.1 min; 9 s; 4 s; 4.0 min | 2.09 GB |
| H1: written form; forms; classification | 5 min | 11 s; 0.1 s; 29 s | 1.12 GB |
| H2: combination; validation; held-out; written form | 7–15 min | 0.1 s; 15.0 min; 7.3 min; 12 s | 1.98 GB |
| I: reductions; v14 restatement; n = 2 written form | 3–5 min | 1.0 min; 8 s; 10 s | 0.99 GB |

Total about 76 min of compute against the plan's 1.7–2 h. Every task stayed inside its budget (A 15, B 45, C 30, D 60, E 90, F 30, G 45, H 45, I 30 min). The plan overestimated B and C (the label code takes 2–5 ms per point) and underestimated the H2 validation (15 min against 5: all 76 terms evaluated on all 25 models instead of 10).

## 6. Methods and sources

Commits on `feature/phu-phase5`: fc6d795 held-out PHU_E1–E9; 7c679b3 Tasks A–C, checkpoint 2; b0d1770 D1 library (frozen); 7c18a07 Task D, frozen trace formula; 75624c0 Task E, the frozen canonical correction (its message says 43 terms; the correct number is 47); 0086ce5 checkpoint 3, H1, H2 frozen; d740bee held-out; dc27dca F library (frozen); ae7afa1 Task F; the commit of this report (H1 classification, Task I, H2 written form).

| Item | Script (in `studies/phu/phase5/`) | Output (in `results/` unless stated) |
|---|---|---|
| held-out set | `make_heldout.py` | `../heldout_5.json` (SHA-256 `9f1efedf…6a346081`) |
| label re-check | `a_recheck.py` | `a_recheck.json` |
| labels B1, B2; B3 | `correction.py`, `b_labels.py labels`, `b_labels.py finiteq` | `b_labels.json` (cache not committed; hashes there), `b_finiteq.json` |
| energy blocks | `c_blocks.py` | `c_blocks.json` |
| trace formula | `d_trace.py library / fit / compare` | `../d1_library_frozen.json`, `d1_fit.json`, `d_compare.json`, `../correction_trace_frozen.json` |
| named translation | `frozen5.py`, `e_translate.py d n`, `e_translate.py universal` | `translate_3D_n{4,5,6}.json` (canonical: n = 6, SHA-256 `7120bd93…8133f4f7`), `e_universal.json` |
| named fit, LASSO | `f_fit.py library / fit` | `../f_library_frozen.json` (SHA-256 `ce56c6c4…4ff0b8c8`), `f_fit.json` |
| validation | `g_validate.py MODE correction|complete` | `g_<mode>_<target>.json` |
| written form; computational forms; classification | `h1_present.py`, `h1_forms.py`, `h1_intrinsic.py` | `h1_written.md`, `h1_present.json`, `h1_forms.json`, `h1_intrinsic.json` |
| complete summand | `h2_combine.py`, `h2_present.py` | `h2_complete.json` (SHA-256 `1dc357e9…a5b635eb`), `h2_written.md`, `h2_present.json` |
| reductions | `i_reductions.py`, `i_v14.py`, `i_written.py` | `i_reductions.json`, `i_reduced_<d>D_n<n>.json`, `i_v14.json`, `i_written_n2.md` |
| tests | `tests/test_phu_phase5.py` | 4 tests |

- **Reuse without edits.** The Phase 3b label series (`interband/labels.py`), the Phase 4a trace library and fit tools, and the Phase 4b block, column, elimination, validation, written-form and classification code are imported unchanged. Where they read a module global (the frozen formula `g_fit.frozen`, the label function, the output folder `HERE`), it is replaced in the Phase 5 process only (as Phase 4a did with `fit_tools.target`). No shared or collaborator file was edited; nothing needs the collaborator's review.
- **Rows** are tensor-identity rows (model × ordered band assignment × letter assignment × grid point), 3.5 rows per column. Grids 2D N = 8, 3D N = 4 for labels and eliminations.
- **Checks (2026-11-22):** `python -m unittest discover -s tests -p 'test_phu_*.py'`: 116 tests, all pass (112 earlier + 4 new). `python -m qgeom verify`: PASS (H7 8.0065e−4, H8 1.0070e−3, unchanged). `python scripts/check_core.py`: 26/28; the 2 failures are the expected macOS golden tests.
- **Incidents and corrections during the phase.** (1) B1 as a plain difference of two labels lost digits on PHU_S4; fixed before any later task by evaluating the series with the weight difference (both reported). (2) The first D1 library run stopped with a missing fourth-order projector jet; rerun with jets to order 4 (22 s). (3) The Task E commit message gives 43 terms; the correct count is 47 (the four acceleration terms were left out of the sum); history was not rewritten. (4) The first written form used "(the same with ν)" in headings; replaced by the explicit differences. (5) The Phase 4b C2 list still holds the v13 column Λ̃; it occurs only in the n = 2 and n = 3 eliminations and is restated in v14 columns (§2.2). (6) The new test file first failed inside the full test run (a module name shared with another study); fixed by loading the Phase 4b modules explicitly. (7) The collaborator's branch `origin/feature/two-band-workflow` has one new commit (0103a93); not merged.
- **Not done or reduced.** The intrinsic/extrinsic classification without the inverse-metric contractions at count 4 (as Phase 4b). No diamagnetic term in any form (user decision).
