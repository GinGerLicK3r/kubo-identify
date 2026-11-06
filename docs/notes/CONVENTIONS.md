# Quantum-geometry conventions for the code (v14, 2026-11-05)

*Transcribed from the user's notes and updated with the user's decisions through 2026-10-27 (v4: two-state torsion definition, transition-dipole typo, multi-state identities; v5: two-state Q^{αβ}_{a,bc}; v6: Q^{αβ}_{a,bc} removed as not an invariant, torsion-free part (later Ξ) and two-state T^{αβ} added, connection identities; v7: symbol Ξ^{αβ}_{a,ij} for the torsion-free connection, occupied-subspace forms, band-sum orientation rule; v8: name "two-state torsionless quantum connection", script torsion 𝒯 = `\mathscr{T}`, occupied-subspace forms removed, partition identity; v9: covariant derivative ∇ defined, two-state contorsion 𝒦 = `\mathscr{K}`; v10: intrinsic/extrinsic definition and provisional classification; v11: building-block rule; v12: dipole loops and fourth-order objects, Section 3b; v13: Phase 4a results, internal band sums, naming status; **v14 (user, 2026-11-05): the two-state forms Q^{αβ} and C^{αβ} are defined by their projector traces for every pair of bands, α = β included, and their dipole and covariant forms and band exchange hold only for α ≠ β; rank 4: the kurtosis tensor Λ_aijk = Re[Q_(a,ijk)] replaces the old Λ_{a,ijk} and Λ̃_{a,ijk}; intrinsic ambient curvature 𝓡 replaces C_{ai,jk}; cyclic index brackets**; see Section 6 for how earlier results translate). The code follows this sheet. For T and Γ̃ the handwritten notes are authoritative (Section 2). Elsewhere the manuscript tables are canonical.*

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
  - To separate groups of indices (e.g. to show symmetry within a group), use a comma, as in Q_{a,ijk} or 𝓡_{ai,jk}.
  - A derivative acts only on the symbol directly after it; do not add parentheses to the user's expressions.
  - Q without indices = 𝕀 − P (for two bands, the conduction-band projector |C⟩⟨C|).
- ∂_i = ∂/∂k^i.
- **Index brackets (user, v14).** Round brackets around **three or more** indices denote **cyclic** symmetrization with unit weight (the average over the cyclic orderings). Only the enclosed indices are permuted cyclically:
  - X_(a,ij) = ⅓(X_{a,ij} + X_{i,ja} + X_{j,ai});
  - X_(a,ijk) = ¼(X_{a,ijk} + X_{i,jka} + X_{j,kai} + X_{k,aij});
  - ∂_(i ∂_j Ω_k)a = ⅓(∂_i∂_jΩ_ka + ∂_j∂_kΩ_ia + ∂_k∂_iΩ_ja), a not permuted;
  - g_a(i g_jk) = ⅓(g_ai g_jk + g_aj g_ki + g_ak g_ij), a not permuted;
  - the same bracket for tensors antisymmetric after the comma: ∂_(a Ω_ij) = ⅓(∂_aΩ_ij + ∂_iΩ_ja + ∂_jΩ_ai). There is no antisymmetrization bracket.
  - Cyclic symmetrization equals complete symmetrization only when the tensor is already symmetric in the indices after the comma (Q_{a,ij}, Q_{a,ijk}, Ξ^{αβ}_{a,ij}); it differs otherwise (C^{αβ}_{a,ij}).
  - The bracket is never used for two indices: write ½(C^{αβ}_{a,ij} + C^{αβ}_{a,ji}) out. Square brackets remain only for function arguments.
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
| Quantum geometric curvature (rank 4) `Q4` | Q_{a,ijk} = Λ_aijk + ¾(∂_(i ∂_j g_k)a − ∂_a ∂_(i g_jk)) + i(2∂_(a T_ijk) − ∂_a T_ijk + ¼ ∂_(i ∂_j Ω_k)a − 3 g_(ij Ω_k)a)  (v14 decomposition; every n) | Tr[P ∂_aP ∂_i∂_j∂_kP] |
| Kurtosis tensor `Kurtosis` (user's name, v14) | Λ_aijk = Re[Q_(a,ijk)], totally symmetric (no comma). The only new rank-4 information in Re[Q_{a,ijk}]; contains the totally symmetric part of δ_{b′d′}K^{b′}_ai K^{d′}_jk | from Q4 |
| Full real and imaginary parts of Q4 `ReQ4`, `ImQ4` (no names) | Re[Q_{a,ijk}] = ½Tr[∂_aP ∂_i∂_j∂_kP] (was the "quantum curvature" Λ_{a,ijk}, retired); Im[Q_{a,ijk}] (−2Im[Q_{a,ijk}] was the "quantum symplectic curvature" Λ̃_{a,ijk}, retired). Write them with the decomposition above. | from Q4 |
| Intrinsic ambient curvature `R_amb` (user's name and symbol, v14; LaTeX `\mathcal R`): the curvature of the ambient manifold CP^{N−1} in which P[M] is embedded, on the tangent vectors ∂_aP; its part antisymmetric in i and k is the curvature tensor of CP^{N−1}: 𝓡_{ai,jk} − 𝓡_{ak,ji} = g_ai g_jk − g_ak g_ji + ¼(Ω_ai Ω_jk − Ω_ak Ω_ji + 2Ω_aj Ω_ik) | 𝓡_{ai,jk} = 2g_ai g_jk + g_ij g_ak + g_ik g_aj − ¼(Ω_ij Ω_ka + Ω_ik Ω_ja) (replaces the v13 symbol C_{ai,jk}) | ½Tr[(P ∂_a∂_iP P + (𝕀−P) ∂_a∂_iP (𝕀−P)) ∂_j∂_kP] |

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

**Rank-4 relations (v14; every n; checked in the Project chat with exact jets to ≤ 3e−16):**
- Re[Q_{a,ijk}] = ∂_iΓ_{a,jk} − ½Tr[∂_a∂_iP ∂_j∂_kP] = ∂_iΓ_{a,jk} − g_bd Γ^b_ai Γ^d_jk − δ_{b′d′} K^{b′}_ai K^{d′}_jk − 𝓡_{ai,jk} (Gauss formula ∂_i∂_jP = Γ^h_ij ∂_hP + K^{a′}_ij N_a′ − 2g_ij P + (𝕀−P)(∂_iP∂_jP + ∂_jP∂_iP)(𝕀−P)).
- Kurtosis tensor in these pieces: Λ_aijk = ¼(∂_a ∂_(i g_jk) + ∂_(i ∂_j g_k)a) − g_bd Γ^b_a(i Γ^d_jk) − δ_{b′d′} K^{b′}_a(i K^{d′}_jk) − 4 g_a(i g_jk).
- Gauss equation (the ij-symmetry of Re[Q_{a,ijk}]): R_akij = δ_{b′d′}(K^{b′}_ai K^{d′}_jk − K^{b′}_aj K^{d′}_ik) + 𝓡_{ai,jk} − 𝓡_{aj,ik}, with R_akij = ∂_iΓ_{a,jk} − ∂_jΓ_{a,ik} − Γ_{b,ai} g^{bd} Γ_{d,jk} + Γ_{b,aj} g^{bd} Γ_{d,ik} the Riemann tensor of g.
- The second-derivative term ¾(∂_(i ∂_j g_k)a − ∂_a ∂_(i g_jk)) of Re[Q_{a,ijk}] and the imaginary part are not named (user, v14). Every term with an explicit derivative in the decomposition is a total derivative of a periodic function.
- Zone integrals and cumulants: second cumulant ∫g_ij; third ∫T_aij (up to sign); fourth ∫(−Λ_aijk − 6 g_a(i g_jk)); ∫Re[Q_{a,ijk}] = ∫Λ_aijk; ∫Im[Q_{a,ijk}] = −3∫g_(ij Ω_k)a.
- Compact orbital (one orbital on sites τ_s with weights p_s; δr from its centre): g_ij = ⟨δr_iδr_j⟩, T_aij = ⟨δr_aδr_iδr_j⟩, Λ_aijk = −⟨δr_aδr_iδr_jδr_k⟩ − 3g_a(i g_jk), Ω_ij = 0.
- 𝓡_a(i,jk) = 4 g_a(i g_jk); for two bands 𝓡_{ai,jk} = 4 g_ai g_jk.
- Two-band-only forms (T from g and Ω alone, Gaussian curvature 4) hold only when W = {0}.
- Physical role (manuscript Table I and handwritten notes):
  - g ~ ⟨x_i x_j⟩ of the wavepacket, and linear injection current.
  - Ω ~ ⟨x × v⟩, Chern number, and circular injection current.
  - Γ contains metric dipoles; Im[Q_{a,ij}] contains Berry-curvature dipoles (shift currents).
  - T ~ ⟨x_i x_j x_k⟩, the gauge-invariant part of the third cumulant of position.
  - The kurtosis tensor Λ_aijk is the new rank-4 information (fourth cumulant of position); the rest of Q4 is fixed by g, Ω, T and their derivatives.

## 3. Two-state and three-state objects for multiband systems, manuscript Table II and Eqs. (19)–(22)
These come from the local expansion of the interband Wilson loop W^{αβ}_ij[k, q] = Tr[e^{βα}_i[k] e^{αβ}_j[k + q]] of the immersion into the partial flag manifold F[1,1,n].

| Quantity (code name) | Definition |
|---|---|
| Interband transition dipole `e_dip` | e^{αβ}_i = i P^α ∂_iP^β P^β (manuscript Eq. (20)); zero for α = β, since P^α ∂_iP^α P^α = 0 |
| Two-state geometric tensor `Q2_ab` | Q^{αβ}_ij = g^{αβ}_ij − (i/2) Ω^{αβ}_ij = Tr[P^β ∂_iP^α ∂_jP^β], for **every pair** α, β (α = β included); Q^{αα}_ij = Q^α_ij |
| Two-state metric `g_ab` | g^{αβ}_ij = ½ Tr[∂_iP^α ∂_jP^β] |
| Two-state Berry curvature `Omega_ab` | Ω^{αβ}_ij = iTr[P^β(∂_iP^α ∂_jP^β − ∂_jP^β ∂_iP^α)]. The commutator was missing in manuscript Table II (a typo); this form is the one consistent with Q^{αβ} = g^{αβ} − (i/2)Ω^{αβ}. |
| Two-state connection `C_ab` | C^{αβ}_{a,ij} = Tr[P^β ∂_aP^α ∂_i∂_jP^β + P^β ∂_aP^α ∂_iP^α ∂_jP^β] (the first index sits on ∂_aP^α), for **every pair** α, β; C^{αα}_{a,ij} = Q^α_{a,ij} |
| Two-state torsionless quantum connection `Xi_ab` (user's name and symbol, 2026-10-27; LaTeX `\Xi`) | Ξ^{αβ}_{a,ij} = ½(C^{αβ}_{a,ij} + C^{αβ}_{a,ji}), so C^{αβ} = Ξ^{αβ} + ½𝒯^{αβ}. Ξ^{αβ} and 𝒯^{αβ} (real and imaginary parts) are the third-order two-state invariants. Covariant form (α ≠ β): Ξ^{αβ}_{a,ij} = −½A^{βα}_a(∇_iA^{αβ}_j + ∇_jA^{αβ}_i). For n = 2, Ξ^{αβ} = C^{αβ}. |
| Two-state skewness tensor `T_ab` (user's name, 2026-10-28) | T^{αβ}_{aij} = Im[Ξ^{αβ}_(a,ij)] = ⅓(Im[Ξ^{αβ}_{a,ij}] + Im[Ξ^{αβ}_{i,ja}] + Im[Ξ^{αβ}_{j,ai}]) (use Ξ, not C: Im[C^{αβ}_(a,ij)] = T^{αβ}_aij + ½Im[𝒯^{αβ}_(a,ij)]), the totally symmetric part of Im[C^{αβ}] (same as the six-ordering average of Im[C^{αβ}]). Two-state analogue of T_aij. T^{αα} = T^α. For n = 2 and α ≠ β, T^{αβ} = ½(T^α − T^β). |
| *Not a named quantity:* `Tr[P^β ∂_aP^α ∂_b∂_cP^β]` | The first word of C^{αβ} (called Q^{αβ}_{a,bc} in v5). It is not a quantum geometric invariant (user, 2026-10-26): it equals C^{αβ}_{a,bc} + i Σ_{λ≠α,β} A^{βα}_a A^{αλ}_b A^{λβ}_c. Do not use it as a library column or in results. |
| Two-state torsion tensor `Torsion_ab` (LaTeX `\mathscr{T}` from the `mathrsfs` package, so that it is distinct from the skewness tensors T) | 𝒯^{αβ}_{a,ij} = Tr[P^β ∂_aP^α ∂_iP^α ∂_jP^β − P^β ∂_aP^α ∂_jP^α ∂_iP^β] = C^{αβ}_{a,ij} − C^{αβ}_{a,ji} (user's definition, 2026-10-26; checked to 2e−16). The form C^{αβ}_{j,ai} − C^{αβ}_{i,aj} is Mitscherling et al.'s index order and does not equal the trace in this convention. |
| Two-state contorsion tensor `Contorsion_ab` (user, 2026-10-27; LaTeX `\mathscr{K}`, same script style as 𝒯) | 𝒦^{αβ}_{a,ij} = ½𝒯^{αβ}_{a,ij} − ½Re[𝒯^{αβ}_{i,ja} + 𝒯^{αβ}_{j,ia}] + (i/6)Im[𝒯^{αβ}_{i,ja} + 𝒯^{αβ}_{j,ia}], so that C^{αβ}_{a,ij} = Γ^{αβ}_{a,ij} + i(T^{αβ}_{aij} + ½Γ̃^{αβ}_{a,ij}) + 𝒦^{αβ}_{a,ij}. Re[𝒦] = Re[C] − Γ^{αβ} (Riemann–Cartan contorsion, first kind); ij-antisymmetric part = ½𝒯; no totally symmetric part; 𝒦^{βα} = (𝒦^{αβ})*; zero for n = 2. Not an independent column: it is a fixed combination of torsion components. |
| Three-band structure | Tr[e^{αβ}_a e^{βλ}_i e^{λα}_k] = A^{αβ}_a A^{βλ}_i A^{λα}_k |
| Interband Berry connection `A` | A^{αβ}_i = i⟨α\|∂_iβ⟩ = (iħ/e) ⟨α\|j_i\|β⟩/(ε^β − ε^α) (not gauge invariant alone; use only closed band cycles) |
| Covariant derivative of the interband connection `nablaA` | ∇_iA^{αβ}_j = ∂_iA^{αβ}_j − i(A^{αα}_i − A^{ββ}_i)A^{αβ}_j for α ≠ β, with A^{αα}_i = i⟨α\|∂_iα⟩ the intraband Berry connection. Under \|α⟩ → e^{iφ^α}\|α⟩ it changes by e^{i(φ^β−φ^α)}, like A^{αβ}_j, so only products along closed band cycles (for example A^{βα}_a ∇_iA^{αβ}_j) are gauge invariant. (∇_iA^{αβ}_j)* = ∇_iA^{βα}_j. Same as the generalized derivative r^{αβ}_{j;i} of Sipe and Shkrebtii. Numerically: use a smooth gauge on the stencil, or use only the gauge-invariant products. |


**Scope of the two-state forms (user, v14, 2026-11-05).**
- The projector traces above **define** Q^{αβ} and C^{αβ} for every pair of bands, α = β included. For α = β they are the single-band forms: Q^{αα}_ij = Q^α_ij, C^{αα}_{a,ij} = Q^α_{a,ij}; then 𝒯^{αα} = 𝒦^{αα} = 0, T^{αα} = T^α, and the decompositions of C reduce to the single-band decomposition.
- Dipole forms are identities, not definitions: Q^{αβ}_ij = δ^{αβ}Q^α_ij − Tr[e^{βα}_i e^{αβ}_j] and C^{αβ}_{a,ij} = δ^{αβ}Q^α_{a,ij} − Tr[e^{βα}_a ∂_ie^{αβ}_j]. **Never write −Tr[e^{βα}_i e^{αβ}_j] or −Tr[e^{βα}_a ∂_ie^{αβ}_j] as the definition**: they are only the α ≠ β part (for α = β the dipole traces vanish).
- Every pair (α = β included): compatibility; completeness Σ_α Q^{αβ}_ij = 0 (sum over all α, β included); the decompositions C = Ξ + ½𝒯 = Γ + i(T + ½Γ̃) + 𝒦; the Bianchi identity (for α = β it reads ∂_(a Ω^α_ij) = 0).
- Only α ≠ β: the covariant forms −A^{βα}_iA^{αβ}_j and −A^{βα}_a∇_iA^{αβ}_j; band exchange (it fails for α = β by order one, because Q^α_ij is Hermitian in ij, not real); Σ_{α≠β} Q^{αβ}_ij = −Q^β_ij; the connection sum rule −Σ_{α≠β} C^{αβ}_{i,hj} = Q^β_{i,hj} + iΣ_{α≠β}Σ_{λ∉{α,β}} Tr[e^{βα}_i e^{αλ}_h e^{λβ}_j] (including α = β: Σ_α C^{αβ}_{i,hj} = −iΣ_{α≠β}Σ_{λ∉{α,β}} Tr[e^{βα}_i e^{αλ}_h e^{λβ}_j]); the expansion of the interband Wilson loop; the third-band form of the torsion; J1–J8 of Section 3b.
- Code: functions that implement a covariant, dipole or band-exchange form must refuse α = β (raise an error), not return a value.

**Multi-state identities (proved in the Project chat, 2026-10-26; checked numerically to ≤ 1.6e−15; see `phase3_plan.tex`):**
- Band selection: P^α ∂_iP^λ P^β = 0 for λ ∉ {α, β}; P^α ∂_iP^α P^β = −P^α ∂_iP^β P^β for α ≠ β.
- Rank-one form (α ≠ β): e^{αβ}_a = \|α⟩A^{αβ}_a⟨β\|, so Q^{αβ}_ij = −A^{βα}_i A^{αβ}_j for α ≠ β (for α = β, Q^{αα}_ij = Q^α_ij).
- The modulus of the three-state triple is two-state: Tr[e^{αβ}_a e^{βλ}_i e^{λα}_k] Tr[e^{αλ}_{k′} e^{λβ}_{i′} e^{βα}_{a′}] = −Q^{αβ}_{a′a} Q^{βλ}_{i′i} Q^{λα}_{k′k}.
- Unit-weight band sum: Tr[P^β ∂_aP^α ∂_iP^α ∂_jP^β] = −i Σ_{λ≠α,β} A^{βα}_a A^{αλ}_i A^{λβ}_j; its ij-antisymmetric part is 𝒯^{αβ}_{a,ij}.
- Energy-weighted band sum: Σ_{μ≠ν,γ} (ε^μ − ε^ν) A^{γν}_i A^{νμ}_j A^{μγ}_h = −i Tr[P^γ ∂_iP^ν P^ν ∂_jH (𝕀 − P^ν − P^γ) ∂_hP^γ P^γ].

**Connection identities (proved in the Project chat, 2026-10-26, `phase3a_report.tex` v2 Sections 6–7; checked numerically to ≤ 4.4e−16 for n = 2–5):**
- Covariant form (α ≠ β): C^{αβ}_{a,ij} = −A^{βα}_a ∇_iA^{αβ}_j, with ∇_iA^{αβ}_j = ∂_iA^{αβ}_j − i(A^{αα}_i − A^{ββ}_i)A^{αβ}_j (Ahn et al., Nat. Phys. 18, 290 (2022), up to sign and index order).
- Band exchange (α ≠ β only; for α = β it fails, because Q^α_ij is Hermitian in ij, not real): C^{βα} = (C^{αβ})*, 𝒯^{βα} = (𝒯^{αβ})*, Q^{βα} = (Q^{αβ})*. Real parts are band-symmetric, imaginary parts band-antisymmetric; never use both orders as separate columns.
- Torsion is three-state (α ≠ β; 𝒯^{αα} = 0): 𝒯^{αβ}_{a,ij} = −A^{βα}_a(∇_iA^{αβ}_j − ∇_jA^{αβ}_i) = −i Σ_{λ≠α,β} A^{βα}_a (A^{αλ}_i A^{λβ}_j − A^{αλ}_j A^{λβ}_i); zero for n = 2.
- Compatibility (every pair, α = β included): ∂_iQ^{αβ}_{aj} = C^{αβ}_{a,ij} + (C^{αβ}_{j,ia})*.
- Real part of Ξ: Re[Ξ^{αβ}_{a,ij}] = Γ^{αβ}_{a,ij} − ½Re[𝒯^{αβ}_{i,ja} + 𝒯^{αβ}_{j,ia}], with Γ^{αβ}_{a,ij} = ½(∂_i g^{αβ}_{aj} + ∂_j g^{αβ}_{ai} − ∂_a g^{αβ}_{ij}).
- Imaginary part of Ξ: Im[Ξ^{αβ}_{a,ij}] = T^{αβ}_{aij} + ½Γ̃^{αβ}_{a,ij} + (1/6)Im[𝒯^{αβ}_{i,ja} + 𝒯^{αβ}_{j,ia}], with Γ̃^{αβ}_{a,ij} = −⅓(∂_iΩ^{αβ}_{aj} + ∂_jΩ^{αβ}_{ai}). (Single state: Q_{a,ij} = Γ_{a,ij} + i(T_aij + ½Γ̃_{a,ij}), the same without torsion.)
- Two-state Bianchi identity, ∂_(a Ω^{νγ}_ij) = −2Im[𝒯^{γν}_(a,ij)], written out: ∂_aΩ^{νγ}_{ij} + ∂_iΩ^{νγ}_{ja} + ∂_jΩ^{νγ}_{ai} = −2 Im[𝒯^{γν}_{a,ij} + 𝒯^{γν}_{i,ja} + 𝒯^{γν}_{j,ai}]; Σ_{γ≠ν} Ω^{νγ} = Ω^ν.
- Torsion terms in Ξ: Ξ^{αβ}_{a,ij} has no antisymmetric part in ij, but its real and imaginary parts contain the torsion with other index placements (𝒯_{i,ja} + 𝒯_{j,ia}, symmetric in ij), because compatibility mixes the first index of C into the last pair. Symmetric combination: Re[Ξ^{αβ}_{i,jh} + Ξ^{αβ}_{j,ih}] = ∂_h g^{αβ}_{ij} + ½Re[𝒯^{αβ}_{i,jh} + 𝒯^{αβ}_{j,ih}].
- Partition identity (any split of all bands into two groups 𝒜 and ℬ that together contain every band): Σ_{α∈𝒜} Σ_{β∈ℬ} Re[Tr[P^β ∂_iP^α ∂_jP^α ∂_hP^β] + Tr[P^β ∂_jP^α ∂_iP^α ∂_hP^β]] = −Σ_{α<α′∈𝒜} Re[𝒯^{αα′}_{i,jh} + 𝒯^{αα′}_{j,ih}]. Checked to ≤ 5.3e−16 (n = 3–5, ten splits).
- Christoffel band sum: Σ_{β≠α} Γ^{βα}_{a,ij} = −Γ^α_{a,ij} (from Σ_{β≠α} g^{βα} = −g^α).
- Contorsion form: C^{αβ}_{a,ij} = Γ^{αβ}_{a,ij} + i(T^{αβ}_{aij} + ½Γ̃^{αβ}_{a,ij}) + 𝒦^{αβ}_{a,ij}; Re[𝒦^{αβ}_{h,ij} + 𝒦^{αβ}_{h,ji}] = −Re[𝒯^{αβ}_{i,jh} + 𝒯^{αβ}_{j,ih}] = 2(Re[Ξ^{αβ}_{h,ij}] − Γ^{αβ}_{h,ij}). Checked to ≤ 1e−15 (n = 2–5).
- How the decompositions fit: C = Ξ + ½𝒯 (split in ij); Ξ = Γ + i(T + ½Γ̃) + (symmetric torsion terms); hence C = Γ + i(T + ½Γ̃) + 𝒦, where 𝒦 holds both the symmetric torsion terms (which sit inside Ξ) and ½𝒯. So Γ + i(T + ½Γ̃) ≠ Ξ and Re[C] ≠ Γ unless 𝒯 = 0.

**Intrinsic and extrinsic two-state quantities (user's definition, 2026-10-27; classification provisional, Phase 3b task T4).** Intrinsic: obtainable by an explicit covariant construction (derivatives, contractions, inverse metrics) from the intrinsic data of the flag-manifold immersion, i.e. g^{αβ} and Ω^{αβ} of all pairs (hence g^α, Ω^α) and their derivatives. Extrinsic: not obtainable this way. Pointwise functional determination is not the criterion: in 2D and 3D the intrinsic data of all pairs locally determine every third-order quantity (Project chat Jacobian test).
- Intrinsic (exact): g^{αβ}, Ω^{αβ}, Γ^{αβ}, Γ̃^{αβ}; the cyclic part of Im[𝒯] (Bianchi identity); for n = 2 all of C^{αβ}.
- Not linear in the intrinsic data for n ≥ 3 (extrinsic candidates): T^{αβ}, Re[𝒯], the non-cyclic part of Im[𝒯], hence 𝒦 apart from its Bianchi part. Ξ is mixed: Γ + (i/2)Γ̃ intrinsic, iT + (symmetric part of 𝒦) extrinsic candidate.
- Three-state triple phases are not two-state data.

These objects are needed from Phase 3 on.

## 3b. Dipole loops and fourth-order objects (v12, 2026-10-28; Phase 4)
The user's decision (2026-10-28): the fourth-order multi-state basis is built from **dipole loops**, traces of products of transition-dipole operators at displaced momenta. They generalize the interband Wilson loop of Section 3.

| Quantity (code name) | Definition |
|---|---|
| Transition-dipole operator `e_dip` | e^{αβ}_i = iP^α ∂_iP^β P^β = \|α⟩A^{αβ}_i⟨β\| (α ≠ β). Gauge invariant as an operator; (e^{αβ}_i)† = e^{βα}_i. |
| Second covariant derivative `nabla2A` | ∇_b∇_aA^{αβ}_j = ∂_b(∇_aA^{αβ}_j) − i(A^{αα}_b − A^{ββ}_b)∇_aA^{αβ}_j (the momentum index a is treated as flat). Only products along closed band cycles are gauge invariant. |
| Two-point loop `loop2` | W^{αβ}_ij[k₁, k₂] = Tr[e^{βα}_i[k₁] e^{αβ}_j[k₂]] (manuscript Eq. (19) with k₁ = k, k₂ = k + q) |
| Three-point loop `loop3` | Tr[e^{αβ}_a[k₁] e^{βλ}_i[k₂] e^{λα}_k[k₃]] |
| Four-point loop `loop4` | Tr[e^{αβ}_a[k₁] e^{βλ}_i[k₂] e^{λμ}_k[k₃] e^{μα}_l[k₄]] |
| Fourth-order two-state traces `loop2_dd`, `loop2_d_d` | Tr[e^{βα}_i ∂_a∂_b e^{αβ}_j] and Tr[∂_a e^{βα}_i ∂_b e^{αβ}_j]. No names yet (the user names them). |
| Fourth-order three- and four-state traces `loop3_d`, `loop4` | Tr[e^{αβ}_a e^{βλ}_i ∂_b e^{λα}_k] and Tr[e^{αβ}_a e^{βλ}_i e^{λμ}_k e^{μα}_l]. No names yet. |

**Derivative count.** Each A carries one momentum derivative: Q^{αβ} has count 2; C^{αβ} and the triple count 3; the two-point loop at second order, the three-point loop at first order, the four-point loop, and products of two count-2 objects have count 4. The order-q² term of the conductivity integrand has total count 4 (energy factors included).

**Loop identities (proved in the Project chat, 2026-10-28; checked to ≤ 8e−35 with 90-digit arithmetic, n = 3, 4, 3D; J2b to 1.4e−15).** Distinct band labels; Q^α_{ab} = Tr[P^α ∂_aP^α ∂_bP^α].
- J1. Tr[e^{βα}_i e^{αβ}_j] = −Q^{αβ}_ij = A^{βα}_i A^{αβ}_j.
- J2. Tr[e^{βα}_i ∂_a e^{αβ}_j] = −C^{αβ}_{i,aj} = A^{βα}_i ∇_aA^{αβ}_j; Tr[∂_a e^{βα}_i e^{αβ}_j] = −(C^{αβ}_{j,ai})*.
- J3. Tr[e^{βα}_i ∂_a∂_b e^{αβ}_j] = A^{βα}_i ∇_b∇_aA^{αβ}_j + (Q^α_{ba} + Q^β_{ab}) Q^{αβ}_ij.
- J4. Tr[∂_a e^{βα}_i ∂_b e^{αβ}_j] = ∇_aA^{βα}_i ∇_bA^{αβ}_j − (Q^α_{ab} + Q^β_{ba}) Q^{αβ}_ij; a Hermitian form in the index pairs (a, i) and (b, j).
- J5 (Ricci identity). ∇_a∇_bA^{αβ}_j − ∇_b∇_aA^{αβ}_j = −i(Ω^α_ab − Ω^β_ab) A^{αβ}_j; equivalent to the ab-symmetry of the left side of J3.
- J6. Tr[e^{αβ}_a e^{βλ}_i ∂_b e^{λα}_k] = A^{αβ}_a A^{βλ}_i ∇_bA^{λα}_k (other placements by cyclicity); ∂_b of the triple is the sum of the three placements.
- J7. Tr[e^{αβ}_a e^{βλ}_i e^{λμ}_k e^{μα}_l] = A^{αβ}_a A^{βλ}_i A^{λμ}_k A^{μα}_l.
- J8 (curl, from I0). Σ_{μ∉{λ,α}} (A^{λμ}_k A^{μα}_l − A^{λμ}_l A^{μα}_k) = −i(∇_kA^{λα}_l − ∇_lA^{λα}_k).
- Two-point expansion: W^{αβ}_ij[k + x, k + y] = −Q^{αβ}_ij − x^a (C^{αβ}_{j,ai})* − y^a C^{αβ}_{i,aj} + ½x^a x^b (Tr[e^{βα}_j ∂_a∂_b e^{αβ}_i])* + x^a y^b Tr[∂_a e^{βα}_i ∂_b e^{αβ}_j] + ½y^a y^b Tr[e^{βα}_i ∂_a∂_b e^{αβ}_j] + (third order).
- J3 and J4 give projector-only forms of A^{βα}_i ∇_b∇_aA^{αβ}_j and ∇_aA^{βα}_i ∇_bA^{αβ}_j; compute them that way (no gauge fixing).

**Normal-frame contractions (frame-free).** For one band μ (P = P^μ) and Hermitian X, Z: Σ_{a′} ½Tr[N_{a′}X] ½Tr[N_{a′}Z] = ½Tr[X_off Z] − (g^μ)^{bc} ½Tr[∂_bP X] ½Tr[∂_cP Z], with X_off = PX(𝕀 − P) + (𝕀 − P)XP; K^{a′}_ik = ½Tr[N_{a′}∂_i∂_kP], Ω̃_{ha′} = Tr[N_{a′} i(P∂_hP − ∂_hP P)]. For non-Hermitian Y use Re[Tr[N Y]] = Tr[N ½(Y + Y†)], Im[Tr[N Y]] = Tr[N (1/(2i))(Y − Y†)]. Inverse single-state metrics are allowed (user, 2026-10-28) but must be flagged, and used only where g^μ is invertible.

**Phase 4a results (reviewed in the Project chat, 2026-10-29):**
- J1–J8 verified in repository code (n = 3–6, 2D and 3D). The four-point loop equals the 5-factor trace Tr[P^α ∂_aP^β ∂_iP^λ ∂_kP^μ ∂_lP^α] for distinct bands.
- The two traces of the two-point loop at second order (J3, J4) carry the same new functions (Leibniz rule with ∂C^{αβ}); one of them suffices as a column. For n = 2 both reduce to Q^ν_{a,ijk}, ∂Q^ν_{a,ij} and products of Q^ν.
- The 2 fourth-order three-state functions left in Phase 3a are spanned by the J6 trace (no new object).
- Every fourth-order trace is spanned by derivatives and products of lower-order invariants, the loop traces J3/J4, J6, J7 and their unit-weight internal band sums. Inverse-metric and normal-frame columns are never needed.
- Counting convention: "independent real functions" in rank tests count independent index templates (tensor structures), not pointwise scalars.
- Census wording: a group labeled by its fixed bands also contains traces with internal sums over the other bands (a summed band appearing twice does not reduce by completeness). Such sums depend on how the other bands split; they are not single-state (or two-state) content of the fixed bands.

**Names (user, 2026-11-04).** The triple Tr[e^{αβ}_a e^{βλ}_i e^{λα}_k] and the fourth-order loops (J3/J4, J6, J7 traces) have no names yet. Write them as traces (or as products of A, such as "AAA" and "AAAA" in prose). Code names: `triple`, `loop2_dd`, `loop2_d_d`, `loop3_d`, `loop4`. Do not invent names or symbols.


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
  - For two-band work the extrinsic building block is **T_aij**, together with g, Ω, their derivatives, and, at rank 4, the kurtosis tensor Λ_aijk (with Re/Im of Q_{a,ijk} written through the v14 decomposition, not as columns).
  - Ω̃_{aa′} and K^{a′}_ij depend on the normal basis, so use them only in a′-summed forms such as Σ_{a′}Ω̃_{aa′}K^{a′}_ij. Leave them out until the discovery phase.
  - Other contractions, such as Σ_{a′,b′}g̃_{a′b′}K^{a′}K^{b′}, would define **new higher-order forms**. They need a geometric and physical interpretation first. Treat them as candidates in the discovery phase, never as default library members.
- **Band-sum orientation (user, 2026-10-27).** Write band-summed results with explicit sums over occupied bands (finite in real systems). Unoccupied bands may appear only as the single unoccupied member γ of an (occupied ν, unoccupied γ) pair, as in the Kubo formula. Do not use tensors of two unoccupied bands or nested sums over unoccupied bands; use occupied-pair invariants, completeness (Σ_{γ∈unocc} P^γ = 𝕀 − Σ_{ν∈occ} P^ν), the partition identity of Section 3, and two-state traces (which contain all third bands without enumerating them). Every superscript on a geometric quantity must be a band label; never put a set name such as "occ" in the band slot (write the sum over the bands instead). Where a term genuinely depends on the individual unoccupied bands, say so with the evidence. **Internal band sums (user, 2026-11-04, option C).** In a pair-resolved (ν, γ) term, a sum over the bands other than ν and γ (regardless of occupation) is an internal sum of that pair's term and is allowed, single (as in the order-q¹ result, Σ_{μ∉{ν,γ}}) or double (Σ_{σ∉{ν,γ}} Σ_{τ∉{ν,γ,σ}}). Present every term with a double internal sum in two forms: (i) in invariants with the explicit sums, and (ii) next to it, the collapsed computational form in which one sum is removed by completeness, for example Σ_{τ∉{ν,γ,σ}} Tr[e^{νγ}_a e^{γσ}_i e^{στ}_k e^{τν}_l] = Tr[e^{νγ}_a e^{γσ}_i P^σ ∂_kP^σ (𝕀 − P^ν − P^γ − P^σ) ∂_lP^ν P^ν] (with an energy weight of τ, insert H next to the complement projector), clearly marked as not an invariant.
- **Building blocks (user, 2026-10-28).** Only quantum geometric invariants are building blocks: real and imaginary parts, and parts symmetric or antisymmetric in index pairs, of the Hermitian forms (and their combinations). Composite invariants (Q_{a,ij}, Im[Q], Ξ^{αβ}, C^{αβ}) are allowed. Where it costs no extra run time, effort or accuracy, also give the final result in the decomposed blocks, which are preferred for their symmetry and interpretation: g, Ω, Γ, Γ̃, the skewness tensors T^α and T^{αβ}, and the torsion 𝒯^{αβ} (or contorsion 𝒦^{αβ}), using Q_{a,ij} = Γ_{a,ij} + i(T_{aij} + ½Γ̃_{a,ij}) and C^{αβ} = Γ^{αβ} + i(T^{αβ} + ½Γ̃^{αβ}) + 𝒦^{αβ}. Traces that are not invariants (for example the second trace of C^{αβ}, whose ij-symmetric part is not an invariant) are never building blocks and are not named; a term that needs one is reported as not expressible in invariants.
- If a definition can't be implemented unambiguously, or two of the user's definitions disagree numerically, **report it to the user. Do not change the definition.**


## 6. Translating results written before v14 (user, 2026-11-05)
**Rank 4 (presentation only; no number changes).**
- Old Λ_{a,ijk} (comma; "quantum curvature"; code `Lambda` = ½Tr[∂_aP ∂_i∂_j∂_kP]) is Re[Q_{a,ijk}] = Λ_aijk + ¾(∂_(i ∂_j g_k)a − ∂_a ∂_(i g_jk)).
  - Contracted with four equal momenta it is the kurtosis tensor: Re[Q_{h,klm}]q^hq^kq^lq^m = Λ_hklm q^hq^kq^lq^m.
  - Contracted with three: Re[Q_{k,lmj}]q^kq^lq^m = (Λ_klmj + ¼(∂_j∂_l g_mk − ∂_l∂_m g_jk))q^kq^lq^m.
  - Two-band, q along x: Re[Q_{x,xxx}] = Λ_xxxx; Re[Q_{x,xxy}] = Λ_xxxy + ¼(∂_x∂_y g_xx − ∂_x∂_x g_xy).
- Old Λ̃_{a,ijk} (code `Lambda_tilde`) is −2Im[Q_{a,ijk}] = −2(2∂_(a T_ijk) − ∂_a T_ijk + ¼∂_(i ∂_j Ω_k)a − 3g_(ij Ω_k)a).
- Old C_{ai,jk} is 𝓡_{ai,jk}; old g̃_{b′d′} is δ_{b′d′}.
- Code: keep `Lambda` and `Lambda_tilde` as deprecated aliases with that meaning (so old scripts and tests still run); add `Kurtosis`, `ReQ4`, `ImQ4`. New results use Λ_aijk, the derivative terms and −3g_(ij Ω_k)a, never Re/Im of Q_{a,ijk} as columns.

**Two states.** Every result computed so far uses pairs of distinct bands (ν occupied, γ unoccupied; distinct occupied pairs; internal sums with exclusions), where the trace definitions and the dipole/covariant forms agree. No number changes. Statements written without "α ≠ β" (rank-one form, covariant forms, band exchange) must carry the restriction from v14 on.
