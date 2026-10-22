# Quantum-geometry conventions for the code (v3, 2026-10-22)

*Transcribed from the user's notes and updated with the user's answers of 2026-10-20 and 2026-10-22. The code follows this sheet. For T and Γ̃ the handwritten notes are authoritative (Section 2). Elsewhere the manuscript tables are canonical. v3 applies the user's notation rules (Section 1) and the normal-frame definitions of manuscript Eqs. (7)–(9).*

**Sources (the user's own work, unpublished):**
- **The manuscript:** P. Nguyen and V. Kozii, *Quantum Geometry Description of Conductivity in an Inhomogeneous Electric Field*. In-progress manuscript, 9 pp. Its numbering (Eq. (n), Tables I–II) is used throughout this sheet as "manuscript Eq. (n)".
- **The handwritten notes:** *QAHC and Hydrodynamics from Quantum Geometry*, 14 pp. These cover the Kähler-immersion foundations, the rank-4 forms, and the conserved current. Cited as "handwritten notes Eq. (n)".

Both PDFs are stored as files in the claude.ai Project. **They stay out of the repo**, which holds only this sheet, as `docs/notes/CONVENTIONS.md`.

## 1. Notation
- Latin indices i, j, k, h, a, b, … are spacetime (momentum) indices. Greek indices α, β, ν, γ, μ, λ label bands or states.
- Einstein summation applies **only to spacetime indices**. Band sums are always written out explicitly.
- Primed Latin indices a′, b′, … belong to the **normal bundle**. Unprimed Latin indices belong to the tangent bundle. In the handwritten notes, cursive and upright Latin letters separate the parameter manifold from the ambient indices.
- ∂_i = ∂/∂k^i, and ∂_ij = ∂_i∂_j. A derivative acts only on the symbol directly after it: ∂_hv^C_k Ω_ij means (∂_hv^C_k)Ω_ij.
- **Square brackets are used only for function arguments, and always for them:** Re[⟨a′|b′⟩], Im[Q_{a,ij}], Tr[P ∂_aP], det[g], adj[g], ε^α[k], H[k + q/2]. Square brackets are never used for anything else:
  - commutators are written out, e.g. iTr[P(∂_iP ∂_jP − ∂_jP ∂_iP)];
  - matrices are written with parentheses;
  - documents are cited in words ("manuscript Eq. (7)", "handwritten notes Eq. (35)"), never with bracketed labels.
- **D is never used for the band-velocity difference** (D denotes a partial derivative). Write v^C_i − v^V_i, or ∂_iΔ with Δ = ε^C − ε^V.
- No non-standard index notation; in particular, no vertical bars inside index lists. Sums are written out.
- Q with no indices is the projector Q = 𝕀 − P onto the other bands; for two bands, Q = |C⟩⟨C|. Q_{ij}, Q_{a,ij} and Q_{a,ijk} are the Hermitian forms of Section 2.
- Round brackets around indices mean **cyclic symmetrization, including the factor 1/3**:
  X_(a,ij) = ⅓ (X_{a,ij} + X_{i,ja} + X_{j,ai}).
- **Immersion:** a two-band system is immersed as M → CP³, with the projector P seen as a point of the ambient Kähler manifold of operators (handwritten notes p. 2). It is **not** CP¹. The extrinsic structure (normal bundle, shape tensor, T) is defined relative to this immersion. For n bands the ambient space is the corresponding operator space. In code, nothing changes: every object is a trace of projectors.
- Band labels:
  - Two-band systems: V is the valence band, C the conduction band, and P = |V⟩⟨V| (the occupied-band projector).
  - Multiband systems: P^α = |α⟩⟨α|. In manuscript Eq. (23), ν runs over valence bands and γ over conduction bands.
- Velocities: v^α_i = (1/ħ) ∂_iε^α. The supplement's S_i equals ħ(v^V_i + v^C_i), and Δ = ε^C − ε^V.
- **Code units:** e = ħ = lattice constant = 1. The Brillouin zone is −π ≤ k_x, k_y < π, sampled on an N × N periodic grid.

## 2. Single-projector ("one-band") objects, manuscript Table I
These come from the local expansion of the geodesic triangle Tr[P[x]P[y]P[z]] of the immersion into a Kähler manifold, as in handwritten notes Eqs. (26)–(27). The real/imaginary splits below use the form Q = Re-part − (i/2)·(symplectic part).

| Quantity (code name) | Geometric definition | Projector definition |
|---|---|---|
| Quantum geometric tensor `Q2` | Q_ij = g_ij − (i/2) Ω_ij | Tr[P ∂_iP ∂_jP] |
| Quantum metric `g` | g_ij | ½ Tr[∂_iP ∂_jP] |
| Berry curvature `Omega` | Ω_ij | iTr[P(∂_iP ∂_jP − ∂_jP ∂_iP)] |
| Quantum geometric connection `Q3` | Q_{a,ij} = Γ_{a,ij} + i Im[Q_{a,ij}], with Im[Q_{a,ij}] = T_aij + ½ Γ̃_{a,ij} | Tr[P ∂_aP ∂_i∂_jP] |
| Christoffel symbol, first kind `Gamma` | Γ_{a,ij} = ½(∂_i g_aj + ∂_j g_ai − ∂_a g_ij) | ½ Tr[∂_aP ∂_i∂_jP] |
| Imaginary part of Q3 `ImQ3` | Im[Q_{a,ij}] = −½ (Ω_ab Γ^b_ij + Σ_{a′} Ω̃_{aa′} K^{a′}_ij)  (handwritten notes Eq. (33)) | Im[Tr[P ∂_aP ∂_i∂_jP]] = −(i/2) Tr[P(∂_aP ∂_i∂_jP − ∂_i∂_jP ∂_aP)] |
| Skewness tensor `T` | T_aij = Im[Q_(a,ij)] = ⅓(Im[Q_{a,ij}] + Im[Q_{i,ja}] + Im[Q_{j,ai}])  (handwritten notes Eq. (35)) | ⅓ Im[Tr[P ∂_aP ∂_i∂_jP] + Tr[P ∂_iP ∂_j∂_aP] + Tr[P ∂_jP ∂_a∂_iP]] |
| Symplectic Christoffel symbol, first kind `Gamma_tilde` | Γ̃_{a,ij} = 2(Im[Q_{a,ij}] − T_aij) = −⅓(∂_iΩ_aj + ∂_jΩ_ai)  (handwritten notes Eqs. (37)–(38)) | from Ω |
| Quantum geometric curvature (rank 4) `Q4` | Q_{a,ijk} = Λ_{a,ijk} − (i/2) Λ̃_{a,ijk} | Tr[P ∂_aP ∂_i∂_j∂_kP] |
| Quantum curvature `Lambda` | manuscript Eq. (10); handwritten notes Eq. (42) | ½ Tr[∂_aP ∂_i∂_j∂_kP] |
| Quantum symplectic curvature `Lambda_tilde` | manuscript Eq. (11); handwritten notes Eqs. (45)–(47) | iTr[P(∂_aP ∂_i∂_j∂_kP − ∂_i∂_j∂_kP ∂_aP)] |

**Normal-bundle objects**, manuscript Eqs. (7)–(9) and handwritten notes Eqs. (12)–(13), (22), (34):

| Quantity (code name) | Definition |
|---|---|
| Normal mixing operator `N` | N_{a′} = \|V⟩⟨a′\| + \|a′⟩⟨V\|, with ⟨a′\|V⟩ = 0, Re[⟨a′\|b′⟩] = δ_{a′b′}, Σ_{a′}\|a′⟩⟨a′\| = 2(𝕀 − P) − g^{bc}∂_bP P ∂_cP (manuscript Eq. (8)), and Tr[N_{a′}∂_iP] = 0 (manuscript Eq. (9)) |
| Shape tensor (second fundamental form) `K` | K^{a′}_ij = ½Tr[N_{a′}∂_i∂_jP] = Re[⟨a′\|∂_i∂_jP\|V⟩] |
| Mixed tangent–normal Berry curvature `Omega_tilde` | Ω̃_{aa′} = iTr[P(∂_aP N_{a′} − N_{a′}∂_aP)] = 2Im[⟨a′\|∂_aP\|V⟩] |
| Normal metric `g_tilde` | g̃_{a′b′} = ½Tr[N_{a′}N_{b′}] = δ_{a′b′} |
| Normal Berry curvature `Omega_perp` | Ω^⊥_{a′b′} = iTr[P(N_{a′}N_{b′} − N_{b′}N_{a′})] = −2Im[⟨a′\|b′⟩] |

- **The normal space.** The states |a′⟩ span W = {|w⟩ in (𝕀 − P)H : Re[⟨w|u_x⟩] = Re[⟨w|u_y⟩] = 0}, with |u_b⟩ = ∂_bP|V⟩. W has real dimension 2n − 4, and the basis is fixed only up to an O(2n − 4) rotation. Only sums over a′ are meaningful.
- **Construction (real Gram–Schmidt).** Represent each |w⟩ in (𝕀 − P)H by the 2(n − 1) real numbers (Re[⟨e_m|w⟩], Im[⟨e_m|w⟩]) in an eigenbasis |e_m⟩ of the other bands, so that Re[⟨w|w′⟩] is the dot product. Orthonormalize starting with u_x, u_y; the remaining 2n − 4 vectors are the |a′⟩.
- **Two bands:** W = {0}; there are no N_{a′}. P − Q is the normal of CP¹ in the operator space and gives ∂_i∂_jP = Γ^b_ij∂_bP − 2g_ij(P − Q). It is not an N_{a′}.
- **Implementation note:** Ω̃_{aa′} = iTr[P ∂_aP N_{a′}] − iTr[P N_{a′} ∂_aP]; the second trace is in the order P, N, ∂_aP.
- **The inverse metric.** For two bands det[g] = Ω_xy²/4, and Ω_xy vanishes somewhere for every smooth gapped two-band Bloch Hamiltonian in 2D. Expressions containing g⁻¹ are evaluated only where det[g] exceeds 5% of its median, and the masked fraction is reported. A g⁻¹-containing array is never differentiated spectrally; use ∂_iΓ^b_jk = g^{bc}(∂_iΓ_{c,jk} − ∂_ig_{cd}Γ^d_jk).

**T and Γ̃ were reconciled on 2026-10-20; the code uses the handwritten-notes definitions above.**
- Manuscript Table I currently uses the symbol Γ̃ for −2 Im[Q_{a,ij}] (the full imaginary part), and defines T = Γ̃_(a,ij). That is −2 × the handwritten-notes T.
- The handwritten notes use Γ̃ for the intrinsic symplectic Christoffel symbol, handwritten notes Eq. (38).
- Both identities, Im[Q_{a,ij}] = −½ iTr[P(∂_aP ∂_i∂_jP − ∂_i∂_jP ∂_aP)] and handwritten notes Eq. (37), were checked numerically to ~3e−13 on two- and three-band models.
- So Q_{a,ij} is built entirely from tangent objects: Re[Q_{a,ij}] = Γ_{a,ij} (from ∂g), and Im[Q_{a,ij}] = T_aij − ⅙(∂_iΩ_aj + ∂_jΩ_ai).
- **Symbol warning:** in this project, Γ̃ (the symplectic connection) is the **intrinsic** part of Im[Q_{a,ij}], as defined in handwritten notes Eq. (38). Much of the literature, including earlier papers by the user's advisor, uses the same name for the **full** Im[Q_{a,ij}] (up to a factor). When reading or comparing with literature, translate to this convention first.
- Manuscript Table I is being corrected by the user to match.

**Other relations:**
- Manuscript Eq. (10): Λ_{a,ijk} = ∂_iΓ_{a,jk} − g_bd Γ^b_ai Γ^d_jk − g̃_{b′d′} K^{b′}_ai K^{d′}_jk.
- Λ̃ keeps the manuscript form: Q_{a,ijk} = Λ_{a,ijk} − (i/2) Λ̃_{a,ijk}, so Λ̃ = −2 Im[Q_{a,ijk}]. No rank-4 analogue of T has been defined yet.
- For Λ̃, use manuscript Eq. (11) directly. It is not copied here to avoid transcription errors.
- Physical role (manuscript Table I and handwritten notes):
  - g ~ ⟨x_i x_j⟩ of the wavepacket, and linear injection current.
  - Ω ~ ⟨x × v⟩, Chern number, and circular injection current.
  - Γ contains metric dipoles; Im[Q_{a,ij}] contains Berry-curvature dipoles (shift currents).
  - T ~ ⟨x_i x_j x_k⟩, the gauge-invariant part of the third cumulant of position. It is extrinsic.
  - Q4 (Λ, Λ̃) is the new rank-4 object, not described in the existing literature.

## 3. Two-state and three-state objects for multiband systems, manuscript Table II and Eqs. (19)–(22)
These come from the local expansion of the interband Wilson loop W^{αβ}_ij[k,q] = Tr[e^{βα}_i[k] e^{αβ}_j[k+q]] of the immersion into the partial flag manifold F(1,1,n).

| Quantity (code name) | Definition |
|---|---|
| Interband transition dipole `e_dip` | e^{αβ}_i = i P^α ∂_iP^β |
| Two-state geometric tensor `Q2_ab` | Q^{αβ}_ij = g^{αβ}_ij − (i/2) Ω^{αβ}_ij = Tr[P^β ∂_iP^α ∂_jP^β] |
| Two-state metric `g_ab` | g^{αβ}_ij = ½ Tr[∂_iP^α ∂_jP^β] |
| Two-state Berry curvature `Omega_ab` | Ω^{αβ}_ij = iTr[P^β(∂_iP^α ∂_jP^β − ∂_jP^β ∂_iP^α)]. The commutator was missing in manuscript Table II (a typo); this form is the one consistent with Q^{αβ} = g^{αβ} − (i/2)Ω^{αβ}. |
| Two-state connection `C_ab` | C^{αβ}_{a,ij} = Tr[P^β ∂_aP^α ∂_i∂_jP^β + P^β ∂_aP^α ∂_iP^α ∂_jP^β] |
| Torsion tensor `Torsion_ab` | 𝒯^{αβ}_{a,ij} = C^{αβ}_{j,ai} − C^{αβ}_{i,aj} |
| Three-band structure | Tr[e^{αβ}_a e^{βλ}_i e^{λα}_k] = A^{αβ}_a A^{βλ}_i A^{λα}_k |
| Interband Berry connection `A` | A^{αβ}_i = i⟨α\|∂_iβ⟩ = (iħ/e) ⟨α\|j_i\|β⟩/(ε^β − ε^α) |

These objects are needed from Phase 2 on.

## 4. Response setup, manuscript Eqs. (2)–(4), (12), (16), (23); handwritten notes Eqs. (2)–(4)
- **Kubo formula (Matsubara):** manuscript Eq. (2).
- **Paramagnetic correlator and momentum routing (fixed):**
  F^{αβ}_ij[k,q] = ⟨α[k]| j_i[k+q/2] |β[k+q]⟩ ⟨β[k+q]| j_j[k+q/2] |α[k]⟩   (manuscript Eq. (3))
- **Midpoint current (default):** j_i[k] = (e/ħ) ∂_iH[k]   (manuscript Eq. (4))
- **Conserved current (McKay et al. 2023):** j̃_i[k,q] = (e/ħ) ∫₀¹ dλ ∂H/∂k′^i evaluated at k′ = k + (1−λ)q   (manuscript Eq. (16)). **Not used for now.**
- **Intraband correlator (metallic regime), handwritten notes pp. 12–14:**
  F^{VV}_ij[k,q] = Tr[P[k] ∂_iH[k+q/2] P[k+q] ∂_jH[k+q/2]], with H = ε^C·𝕀 − ΔP for two bands.
  The denominator ε^V[k] − ε^V[k+q] vanishes as q → 0, so the correlator must be expanded to **q⁴** (handwritten notes Eq. (59)). That produces a very large number of terms. This is a main target of the project.
- **Static interband response (two-band):**
  σ_ij[ω,q] = −iħ (1/S) Σ_{k_occ} ( F^{VC}_ij[k,q] / (ε^V[k] − ε^C[k+q])² − F^{VC}_ji[k,−q] / (ε^V[k] − ε^C[k−q])² )   (manuscript Eq. (12))
  The multiband version is manuscript Eq. (23).
- **Labels are always computed from manuscript Eqs. (12)/(23) directly,** expanded in q numerically or by matrix differentiation. They are never computed from the expanded formulas, manuscript Eqs. (13)–(15), (18) or (24).
- **Existing results in the manuscript:**

| Result | Equation | Status in this project |
|---|---|---|
| q-linear symmetric channel | manuscript Eq. (14) | Already recovered by the Q1_2B code |
| Two-band q² (general) | manuscript Eq. (13) | — |
| Two-band q² (Hall / antisymmetric) | manuscript Eq. (15) | Phase 1 fit agrees after the user's corrected derivation (Project chat, 2026-10-22) |
| Conserved-current correction | manuscript Eq. (18) | — |
| Multiband q-linear and q² | manuscript Eq. (24) and the equation following (23) | — |

  The two-band q² formulas, manuscript Eqs. (13), (15) and (18), are **blind comparison targets**: the fitting pipeline must not be built from them.
  - The user confirmed (2026-10-20) that every conductivity result in the manuscript was derived with the handwritten-notes definition of T. Compare their coefficients as they stand, with no conversion.

## 5. Implementation rules for code
- Compute every geometric object from **numerical projectors**, using the projector definitions in the tables above as the primary definitions.
- Momentum derivatives must be **high-accuracy**: either periodic FFT derivatives, which are exact for smooth periodic models, or the exact method chosen in the Phase 0 design note. Never use plain finite differences for new geometry.
- **Building blocks (user's decision, 2026-10-20):** express results in **tangent-index objects**.
  - For two-band work the extrinsic building block is **T_aij**, together with g, Ω, their derivatives, and later Λ, Λ̃.
  - Ω̃_{aa′} and K^{a′}_ij are more fundamental, but each depends on the arbitrary normal basis |a′⟩. Only their sum over a′ is unique, so use them only in summed forms such as Σ_{a′}Ω̃_{aa′}K^{a′}_ij. Leave them out until the discovery phase.
  - Other contractions, such as Σ_{a′,b′}g̃_{a′b′}K^{a′}K^{b′}, would define **new higher-order forms**. They need a geometric and physical interpretation first. Treat them as candidates in the discovery phase, never as default library members.
- If a definition can't be implemented unambiguously, or two of the user's definitions disagree numerically, **report it to the user. Do not change the definition.**
