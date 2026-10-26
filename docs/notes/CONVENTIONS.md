# Quantum-geometry conventions for the code (v4, 2026-10-26)

*Transcribed from the user's notes and updated with the user's decisions through 2026-10-26 (v4: two-state torsion definition, transition-dipole typo, multi-state identities). The code follows this sheet. For T and Γ̃ the handwritten notes are authoritative (Section 2). Elsewhere the manuscript tables are canonical.*

**Sources (the user's own work, unpublished):**
- **Manuscript:** P. Nguyen and V. Kozii, *Quantum Geometry Description of Conductivity in an Inhomogeneous Electric Field*. In-progress manuscript. Its numbering (Eq. (n), Tables I–II) is used throughout this sheet as "manuscript Eq. (n)".
- **Handwritten notes:** *QAHC and Hydrodynamics from Quantum Geometry*, 14 pp. These cover the Kähler-immersion foundations, the rank-4 forms, and the conserved current. Cited as "handwritten notes Eq. (n)".

Both PDFs are stored as files in the claude.ai Project. **They stay out of the repo**, which holds only this sheet, as `docs/notes/CONVENTIONS.md`.

## 1. Notation
- Latin indices i, j, k, h, a, b, … are momentum indices. Greek indices α, β, ν, γ, μ, λ label bands or states.
  (User decision, reaffirmed 2026-10-21. Some older handwritten derivations use Greek letters for coordinates. Translate them to Latin when quoting.)
- Einstein summation applies **only to tangent (momentum) indices**. Band sums and normal-index (a′) sums are written out explicitly.
- Primed Latin indices a′, b′, … label the normal states. Unprimed Latin indices are tangent indices.
- **Bracket rule (user, 2026-10-22):** square brackets are used **only** for function arguments, and **always** for them: Re[⟨a′|b′⟩], Im[Q_{a,ij}], Tr[P ∂_aP], det[g], adj[g], ε^α[k], H[k + q/2]. Never use square brackets for anything else:
  - commutators are written out, e.g. iTr[P(∂_iP ∂_jP − ∂_jP ∂_iP)];
  - matrices are written with parentheses;
  - documents are cited by name ("manuscript Eq. (7)"), not by bracketed labels.
- **Other notation rules (user, 2026-10-21):**
  - Never write D_i for the band-velocity difference; write v^C_i − v^V_i or ∂_iΔ (Δ = ε^C − ε^V). The user uses D for a partial derivative.
  - No non-standard index notation, such as vertical bars inside index lists; write sums out.
  - To separate groups of indices (e.g. to show symmetry within a group), use a comma, as in Q_{a,ijk} or C_{ai,jk}.
  - A derivative acts only on the symbol directly after it; do not add parentheses to the user's expressions.
  - Q without indices = 𝕀 − P (for two bands, the conduction-band projector |C⟩⟨C|).
- ∂_i = ∂/∂k^i.
- Round brackets around indices mean **cyclic symmetrization, including the factor 1/3**:
  X_(a,ij) = ⅓ (X_{a,ij} + X_{i,ja} + X_{j,ai}).
- **Immersion:** handwritten notes p. 2: a two-band system is immersed as M → CP³, with the projector P seen as a point of the ambient Kähler manifold of operators; it is **not** CP¹. Manuscript Eq. (9) refers to the immersion M → CP^{n−1}. In the real vector space of Hermitian n×n operators (inner product ½Tr[AB]), at P the off-diagonal operators (PXP = QXQ = 0) are tangent to CP^{n−1} and the block-diagonal operators (commuting with P) are normal to it. In code, nothing changes: every object is a trace of projectors.
- Band labels:
  - Two-band systems: V is the valence band, C the conduction band, and P = |V⟩⟨V| (the occupied-band projector).
  - Multiband systems: P^α = |α⟩⟨α|. In manuscript Eq. (23), ν runs over valence bands and γ over conduction bands.
- Velocities: v^α_i = (1/ħ) ∂_i ε^α. The supplement's S_i equals ħ(v^V_i + v^C_i), and Δ = ε^C − ε^V.
- **Code units:** e = ħ = lattice constant = 1. The Brillouin zone is the square −π ≤ k_x, k_y < π, sampled on an N × N periodic grid.

## 2. Single-projector ("one-band") objects, manuscript Table I
These come from the local expansion of the geodesic triangle Tr[P[x]P[y]P[z]] of the immersion, as in handwritten notes Eqs. (26)–(27). The real/imaginary splits below use the form Q = Re-part − (i/2)·(symplectic part).

| Quantity (code name) | Geometric definition | Projector definition |
|---|---|---|
| Quantum geometric tensor `Q2` | Q_ij = g_ij − (i/2) Ω_ij | Tr[P ∂_iP ∂_jP] |
| Quantum metric `g` | g_ij | ½ Tr[∂_iP ∂_jP] |
| Berry curvature `Omega` | Ω_ij | iTr[P(∂_iP ∂_jP − ∂_jP ∂_iP)] |
| Quantum geometric connection `Q3` | Q_{a,ij} = Γ_{a,ij} + i Im[Q_{a,ij}], with Im[Q_{a,ij}] = T_aij + ½ Γ̃_{a,ij} | Tr[P ∂_aP ∂_i∂_jP] |
| Christoffel symbol, first kind `Gamma` | Γ_{a,ij} = ½(∂_i g_aj + ∂_j g_ai − ∂_a g_ij) | ½ Tr[∂_aP ∂_i∂_jP] |
| Imaginary part of Q3 `ImQ3` | Im[Q_{a,ij}] = −½ (Ω_ab Γ^b_ij + Σ_{a′} Ω̃_{aa′} K^{a′}_ij)  (handwritten notes Eq. 33; proved for every n) | −(i/2) Tr[P(∂_aP ∂_i∂_jP − ∂_i∂_jP ∂_aP)] |
| Skewness tensor `T` | T_aij = ⅓(Im[Q_{a,ij}] + Im[Q_{i,ja}] + Im[Q_{j,ai}])  (handwritten notes Eq. 35) | from Q3 |
| Symplectic Christoffel symbol, first kind `Gamma_tilde` | Γ̃_{a,ij} = 2(Im[Q_{a,ij}] − T_aij) = −⅓(∂_iΩ_aj + ∂_jΩ_ai)  (handwritten notes Eqs. 37–38) | from Ω |
| Quantum geometric curvature (rank 4) `Q4` | Q_{a,ijk} = Λ_{a,ijk} − (i/2) Λ̃_{a,ijk} | Tr[P ∂_aP ∂_i∂_j∂_kP] |
| Quantum curvature `Lambda` | manuscript Eq. (10); handwritten notes Eq. (42) | ½ Tr[∂_aP ∂_i∂_j∂_kP] |
| Quantum symplectic curvature `Lambda_tilde` | manuscript Eq. (11); handwritten notes Eqs. (45)–(47) | −2 Im[Tr[P ∂_aP ∂_i∂_j∂_kP]] |

**Normal-frame objects**, manuscript Eqs. (7)–(9) (revised 2026-10-22):

| Quantity (code name) | Definition |
|---|---|
| Normal mixing operator `N` | N_{a′} = \|V⟩⟨a′\| + \|a′⟩⟨V\|, with ⟨a′\|V⟩ = 0, Re[⟨a′\|b′⟩] = δ_{a′b′}, Σ_{a′}\|a′⟩⟨a′\| = 2(𝕀 − P) − g^{bc}∂_bP P ∂_cP, and Tr[N_{a′}∂_iP] = 0 |
| Shape tensor (second fundamental form) `K` | K^{a′}_ij = ½ Tr[N_{a′} ∂_i∂_jP] = Re[⟨a′\|∂_i∂_jP\|V⟩] |
| Mixed tangent–normal Berry curvature `Omega_tilde` | Ω̃_{aa′} = iTr[P(∂_aP N_{a′} − N_{a′} ∂_aP)] = 2 Im[⟨a′\|∂_aP\|V⟩] |
| Normal metric `g_tilde` | g̃_{a′b′} = ½ Tr[N_{a′} N_{b′}] = δ_{a′b′} |
| Normal Berry curvature `Omega_perp` | Ω^⊥_{a′b′} = iTr[P(N_{a′}N_{b′} − N_{b′}N_{a′})] = −2 Im[⟨a′\|b′⟩] |

- The |a′⟩ form a real-orthonormal basis of W = {|w⟩ ∈ QH : Re[⟨w|∂_bP|V⟩] = 0 for b = x, y}. Its real dimension is 2n − 4. The basis is fixed only up to an O(2n − 4) rotation, so only a′-sums are meaningful.
- The basis must be real because W is closed under multiplication by i only when Ω̃ = 0.
- Eq. (9) is independent of Eq. (8): the states i|a′⟩ satisfy all of Eq. (8), but Tr[N_{ia′}∂_bP] = Ω̃_{ba′}.
- Frame-free completeness: Σ_{a′} N_{a′} ½Tr[N_{a′}X] = X − g^{bc}∂_bP ½Tr[∂_cP X] for every Hermitian X with PXP = QXQ = 0. This is equivalent to Eqs. (8)–(9) together.
- **Two bands:** W = {0}. There are no N_{a′}, and every a′-sum is absent. P − Q is the normal of CP¹ in the operator space, and ∂_i∂_jP = Γ^b_ij∂_bP − 2g_ij(P − Q). P − Q is not an N_{a′}: with P − Q in the slot of N_{a′}, Ω̃ ≡ 0 for every n.
- Σ_{a′} Ω̃_{aa′}Ω̃_{ba′} = 4(1 − ρ)g_ab, with ρ = Ω_xy²/(4det[g]) between 0 and 1. ρ = 1 always for two bands, and generically ρ < 1 for n ≥ 3.
- Proofs: `normal_operator_report.pdf` (Project chat, 2026-10-22).

**T and Γ̃ (reconciled 2026-10-20; the code uses the handwritten-notes definitions above).**
- Manuscript Table I uses the intrinsic Γ̃ = −⅓(∂_iΩ_aj + ∂_jΩ_ai). In this convention Q_{a,ij} = Γ_{a,ij} + i(T_aij + ½Γ̃_{a,ij}).
- Im[Q_{a,ij}] = T_aij − ⅙(∂_iΩ_aj + ∂_jΩ_ai) (handwritten notes Eq. (37)), checked numerically to ~3e−13.
- **Symbol warning:** in this project, Γ̃ is the **intrinsic** part of Im[Q_{a,ij}]. Much of the literature uses the same name for the full Im[Q_{a,ij}] (up to a factor). Translate to this convention before comparing.
- **General T:** T_aij = −⅙(Ω_abΓ^b_ij + Ω_ibΓ^b_ja + Ω_jbΓ^b_ai) − ⅙Σ_{a′}(Ω̃_{aa′}K^{a′}_ij + Ω̃_{ia′}K^{a′}_ja + Ω̃_{ja′}K^{a′}_ai). For two bands, only the first group is present.
- **Berry-curvature zeros:** for any smooth, gapped two-band model in 2D, Ω_xy vanishes somewhere (the Bloch-sphere map T² → S² cannot be a covering). There, det[g] = Ω_xy²/4 = 0 and g⁻¹ is undefined. Identities with g⁻¹ hold where Ω_xy ≠ 0; use the forms without g⁻¹ globally.

**Rank-4 relations (proved for every n; proofs in `normal_operator_report.pdf`):**
- Λ_{a,ijk} = ∂_iΓ_{a,jk} − ½Tr[∂_a∂_iP ∂_j∂_kP].
- Λ_{a,ijk} = ∂_iΓ_{a,jk} − g_bdΓ^b_aiΓ^d_jk − Σ_{b′,d′}g̃_{b′d′}K^{b′}_aiK^{d′}_jk − C_{ai,jk}, with C_{ai,jk} = 2g_ai g_jk + g_ij g_ak + g_ik g_aj − ¼(Ω_ijΩ_ka + Ω_ikΩ_ja). Compared with manuscript Eq. (10), the term −C_{ai,jk} is additional; it comes from the block-diagonal part of ∂_i∂_jP.
- Λ̃ = −2Im[Q_{a,ijk}] in terms of T, every n: Λ̃_{a,ijk} = ∂_aT_ijk − (∂_iT_jka + ∂_jT_kia + ∂_kT_ija) + (1/6)(∂_i∂_jΩ_ak + ∂_j∂_kΩ_ai + ∂_k∂_iΩ_aj) − 2(g_ijΩ_ak + g_jkΩ_ai + g_kiΩ_aj).
- Two-band-only forms (Λ with −4g_ai g_jk, Λ̃ with −4Ω_ai g_jk, T from g and Ω alone, Gaussian curvature 4) hold only when W = {0}.
- Physical role (manuscript Table I and handwritten notes):
  - g ~ ⟨x_i x_j⟩ of the wavepacket, and linear injection current.
  - Ω ~ ⟨x × v⟩, Chern number, and circular injection current.
  - Γ contains metric dipoles; Im[Q_{a,ij}] contains Berry-curvature dipoles (shift currents).
  - T ~ ⟨x_i x_j x_k⟩, the gauge-invariant part of the third cumulant of position.
  - Q4 (Λ, Λ̃) is the new rank-4 object, not described in the existing literature.

## 3. Two-state and three-state objects for multiband systems, manuscript Table II and Eqs. (19)–(22)
These come from the local expansion of the interband Wilson loop W^{αβ}_ij[k, q] = Tr[e^{βα}_i[k] e^{αβ}_j[k + q]] of the immersion into the partial flag manifold F[1,1,n].

| Quantity (code name) | Definition |
|---|---|
| Interband transition dipole `e_dip` | e^{αβ}_i = i P^α ∂_iP^β P^β (manuscript Eq. (20)) |
| Two-state geometric tensor `Q2_ab` | Q^{αβ}_ij = g^{αβ}_ij − (i/2) Ω^{αβ}_ij = Tr[P^β ∂_iP^α ∂_jP^β] |
| Two-state metric `g_ab` | g^{αβ}_ij = ½ Tr[∂_iP^α ∂_jP^β] |
| Two-state Berry curvature `Omega_ab` | Ω^{αβ}_ij = iTr[P^β(∂_iP^α ∂_jP^β − ∂_jP^β ∂_iP^α)]. The commutator was missing in manuscript Table II (a typo); this form is the one consistent with Q^{αβ} = g^{αβ} − (i/2)Ω^{αβ}. |
| Two-state connection `C_ab` | C^{αβ}_{a,ij} = Tr[P^β ∂_aP^α ∂_i∂_jP^β + P^β ∂_aP^α ∂_iP^α ∂_jP^β] (the first index sits on ∂_aP^α) |
| Torsion tensor `Torsion_ab` | 𝒯^{αβ}_{a,ij} = Tr[P^β ∂_aP^α ∂_iP^α ∂_jP^β − P^β ∂_aP^α ∂_jP^α ∂_iP^β] = C^{αβ}_{a,ij} − C^{αβ}_{a,ji} (user's definition, 2026-10-26; checked to 2e−16). The form C^{αβ}_{j,ai} − C^{αβ}_{i,aj} is Mitscherling et al.'s index order and does not equal the trace in this convention. |
| Three-band structure | Tr[e^{αβ}_a e^{βλ}_i e^{λα}_k] = A^{αβ}_a A^{βλ}_i A^{λα}_k |
| Interband Berry connection `A` | A^{αβ}_i = i⟨α\|∂_iβ⟩ = (iħ/e) ⟨α\|j_i\|β⟩/(ε^β − ε^α) (not gauge invariant alone; use only closed band cycles) |

**Multi-state identities (proved in the Project chat, 2026-10-26; checked numerically to ≤ 1.6e−15; see `phase3_plan.tex`):**
- Band selection: P^α ∂_iP^λ P^β = 0 for λ ∉ {α, β}; P^α ∂_iP^α P^β = −P^α ∂_iP^β P^β for α ≠ β.
- Rank-one form: e^{αβ}_a = \|α⟩A^{αβ}_a⟨β\|, so Q^{αβ}_ij = −A^{βα}_i A^{αβ}_j.
- The modulus of the three-state triple is two-state: Tr[e^{αβ}_a e^{βλ}_i e^{λα}_k] Tr[e^{αλ}_{k′} e^{λβ}_{i′} e^{βα}_{a′}] = −Q^{αβ}_{a′a} Q^{βλ}_{i′i} Q^{λα}_{k′k}.
- Unit-weight band sum: Tr[P^β ∂_aP^α ∂_iP^α ∂_jP^β] = −i Σ_{λ≠α,β} A^{βα}_a A^{αλ}_i A^{λβ}_j; its ij-antisymmetric part is 𝒯^{αβ}_{a,ij}.
- Energy-weighted band sum: Σ_{μ≠ν,γ} (ε^μ − ε^ν) A^{γν}_i A^{νμ}_j A^{μγ}_h = −i Tr[P^γ ∂_iP^ν P^ν ∂_jH (𝕀 − P^ν − P^γ) ∂_hP^γ P^γ].

These objects are needed from Phase 3 on.

## 4. Response setup, manuscript Eqs. (2)–(4), (12), (16), (23); handwritten notes Eqs. (2)–(4)
- **Kubo formula (Matsubara):** manuscript Eq. (2).
- **Paramagnetic correlator and momentum routing (fixed):**
  F^{αβ}_ij[k, q] = ⟨α[k]| j_i[k + q/2] |β[k + q]⟩ ⟨β[k + q]| j_j[k + q/2] |α[k]⟩   (Eq. 3)
- **Midpoint current (default):** j_i[k] = (e/ħ) ∂_iH[k]   (Eq. 4)
- **Conserved current (McKay et al. 2023):** j̃_i[k, q] = (e/ħ) ∫₀¹ dλ ∂_iH[k + (1 − λ)q]   (Eq. 16). **Not used for now.**
- **Intraband correlator (metallic regime), handwritten notes pp. 12–14:**
  F^{VV}_ij[k, q] = Tr[P[k] ∂_iH[k + q/2] P[k + q] ∂_jH[k + q/2]], with H = ε^C·𝕀 − ΔP for two bands.
  The denominator ε^V[k] − ε^V[k + q] vanishes as q → 0, so the correlator must be expanded to **q⁴** (handwritten notes Eq. 59). That produces a very large number of terms. This is the Phase 2 target.
- **Static interband response (two-band):**
  σ_ij[ω, q] = −iħ (1/S) Σ_{k_occ} ( F^{VC}_ij[k, q] / (ε^V[k] − ε^C[k + q])² − F^{VC}_ji[k, −q] / (ε^V[k] − ε^C[k − q])² )   (Eq. 12)
  The multiband version is manuscript Eq. (23).
- **Labels are always computed from Eqs. (12)/(23) directly,** expanded in q numerically or by matrix differentiation. They are never computed from the expanded formulas Eqs. (13)–(15), (18) or (24).
- **Existing results in the manuscript:**

| Result | Equation | Status in this project |
|---|---|---|
| q-linear symmetric channel | Eq. (14) | Already recovered by the Q1_2B code |
| Two-band q² (general) | Eq. (13) | — |
| Two-band q² (Hall / antisymmetric) | Eq. (15) | Agrees with the Phase 1 fit (Project chat, 2026-10-21) |
| Conserved-current correction | Eq. (18) | — |
| Multiband q-linear and q² | Eq. (24) and the equation following (23) | — |

  The two-band q² formulas, Eqs. (13), (15) and (18), are **blind comparison targets**: the fitting pipeline must not be built from them.
  - Every conductivity result in the manuscript was derived with the handwritten-notes definition of T. Compare coefficients as they stand.
  - **Literature conversion:** Kozii et al., PRL 126, 156602 (2021), define c_ijl = ⟨u_V|(∂_i∂_jP_C)(∂_lP_C)|u_V⟩ = Tr[P ∂_i∂_jP ∂_lP], the complex conjugate of Q_{l,ij}. Their T is therefore **−1 ×** ours. Their Ω is the same as ours.

## 5. Implementation rules for code
- Compute every geometric object from **numerical projectors**, using the projector definitions above as the primary definitions.
- Momentum derivatives must be **high-accuracy**: periodic FFT derivatives, which are exact for smooth periodic models, or the exact method chosen in the Phase 0 design note. Never use plain finite differences for new geometry.
- **Building blocks (user's decision, 2026-10-20):** express results in **tangent-index objects**.
  - For two-band work the extrinsic building block is **T_aij**, together with g, Ω, their derivatives, and later Λ, Λ̃.
  - Ω̃_{aa′} and K^{a′}_ij depend on the normal basis, so use them only in a′-summed forms such as Σ_{a′}Ω̃_{aa′}K^{a′}_ij. Leave them out until the discovery phase.
  - Other contractions, such as Σ_{a′,b′}g̃_{a′b′}K^{a′}K^{b′}, would define **new higher-order forms**. They need a geometric and physical interpretation first. Treat them as candidates in the discovery phase, never as default library members.
- If a definition can't be implemented unambiguously, or two of the user's definitions disagree numerically, **report it to the user. Do not change the definition.**
