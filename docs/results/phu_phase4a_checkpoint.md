# Phase 4a checkpoint: the dipole-loop layer and the identity checks (Task A, Task E verification part)

## Conventions v14 note (2026-11-05)

In this file Λ_{a,ijk} (comma; code `Lambda`) means Re[Q_{a,ijk}] and Λ̃_{a,ijk} (code `Lambda_tilde`) means −2Im[Q_{a,ijk}]. Both names are retired in v14. The translation is Re[Q_{a,ijk}] = Λ_aijk + ¾(∂_(i ∂_j g_k)a − ∂_a ∂_(i g_jk)) and −2Im[Q_{a,ijk}] = −2(2∂_(a T_ijk) − ∂_a T_ijk + ¼∂_(i ∂_j Ω_k)a − 3g_(ij Ω_k)a), where Λ_aijk = Re[Q_(a,ijk)] is the kurtosis tensor (no comma).

Two-state scope: the projector traces define Q^{αβ} and C^{αβ} for every pair, α = β included. The rank-one form −A^{βα}A^{αβ}, the covariant forms −A^{βα}∇A^{αβ}, band exchange and −Tr[e^{βα}e^{αβ}] hold only for α ≠ β (conventions Section 3); read that restriction into every such statement here.

J1–J8 and I1, I2 were checked on distinct bands, which is their scope.

Every number in this file is unchanged (`docs/results/phu_conventions_v14_migration.md`). The text below is left as written.

*Branch `feature/phu-phase4`, 2026-10-28. Exploratory work in the user's lane, not a ticket. macOS 15.2 (arm64), Python
3.12.7, NumPy 2.5.4, mpmath 1.3.0. Code written with Claude Code (Opus 5.5) under the user's direction; disclose as AI-tool
use per the course rules. Notation: `docs/notes/CONVENTIONS.md` v12 (commit e14dc46) and Appendix N of the Phase 4a
specification.*

**Blind rule.** Manuscript Eq. (24) (every part of it) and the equation following (23), the user's multiband hand
expansions, Kozii et al., PRL 126, 156602 (2021), Supplemental Material Section I.C, and manuscript Eqs. (13), (15), (18)
were not looked at, reconstructed or used. Nothing in this checkpoint uses a label.

**Sources.** Scripts in `studies/phu/fourth_order/`. [A] `loops_checks.py` → `results/loops_checks.json`;
[E] `e_verify.py` → `results/e_verify.json`; [M] `make_models.py` → `development_4a.json`, `heldout_4a.json`.

## 1. Verdict

**Every identity of Appendix B.3 holds.** J1–J8 and the two-point expansion hold on n = 3, 4, 5, 6 in 2D and 3D. The
worst error against the independent 90-digit smooth-gauge route is 9.0e−15 (double-precision traces against 90-digit
connections). The identities that are checked entirely in 90 digits, J5 and J8, hold to ≤ 1.8e−39. The third-order
identities I0–I12 also hold on the new n = 6 models, worst 1.0e−14 (the partition identity I8). Nothing failed, no
definition was changed, and the run continues to Task B.

## 2. Models [M]

Committed before use: development set in aa1815f, held-out set in 42b8f15. Same model class as Phases 3a and 3b. The
"normal" threshold is a smallest adjacent gap ≥ 0.30 in 2D and ≥ 0.20 in 3D. "Small gap" means exactly one adjacent gap
in [0.04, 0.10], with every other adjacent gap ≥ 0.15.

| Model | d | n | Category | Adjacent gaps (min over the gap grid), bands 1–2 … 5–6 | Lattice Chern numbers, bands 1 … 6 |
|---|---|---|---|---|---|
| PHU_S1 | 2 | 6 | normal | 1.243, 1.326, 1.332, 0.914, 1.539 | (0, 0, 0, 0, 0, 0) |
| PHU_S2 | 2 | 6 | normal | 0.773, 1.652, 0.473, 0.720, 0.933 | (0, 0, 0, 0, 0, 0) |
| PHU_S3 | 2 | 6 | Chern | 0.309, 0.916, 0.409, 0.352, 0.533 | (1, −1, −1, 2, −1, 0) |
| PHU_S4 | 2 | 6 | Chern | 0.338, 0.311, 0.381, 0.474, 0.620 | (−1, 1, 0, 0, 0, 0) |
| PHU_S5 | 2 | 6 | small gap | 0.359, 0.079, 0.260, 0.175, 0.519 | (0, 0, 0, 1, −1, 0) |
| PHU_S6 | 3 | 6 | normal | 1.055, 0.686, 0.429, 0.540, 1.009 | — |
| PHU_S7 | 3 | 6 | small gap | 0.271, 0.357, 0.096, 0.684, 0.212 | — |

- **Held-out set** for Task G: PHU_V1–V9 (n = 4, 5, 6; 2D and 3D; normal, Chern, small gap), `heldout_4a.json`, SHA-256
  `a944797b…265cb0`. Only spectra and lattice Chern numbers were computed when the models were drawn. Nothing else
  will be evaluated on them until the held-out step of Task G.
- **Reused:** PHU_M1–M14 (n = 3, 4), PHU_F1–F4 and PHU_D1–D7 (n = 4, 5), and PHU_T1–T4 (n = 2, for reductions only).
- No new n = 5 development model was needed.

## 3. The dipole-loop layer

`src/qgeom/geometry/dipole_loops.py` (new) builds every loop as a projector trace on top of the trace-expression algebra
of `multistate_invariants.py`. Derivatives are exact by the Leibniz rule, and jets of fourth order suffice (no fifth
derivatives are needed anywhere in Phase 4a).
- `loop(bands, indices, derivatives)` is Tr[∂^{D₀}e^{b₀b₁}_{i₀} ∂^{D₁}e^{b₁b₂}_{i₁} ⋯]. Its Taylor coefficients at k
  are these traces divided by the factorials of the multi-indices.
- Code names: `loop2_dd` (J3 trace), `loop2_d_d` (J4 trace), `loop3_d` (J6 trace), `loop4` (J7 trace).
- The covariant forms `A_nab2A` (A^{βα}_i ∇_b∇_aA^{αβ}_j), `nabA_nabA` (∇_aA^{βα}_i ∇_bA^{αβ}_j) and `AA_nabA`
  (A^{αβ}_a A^{βλ}_i ∇_bA^{λα}_k) come from J3, J4 and J6, with no gauge fixing.
- **The four-point loop is a 5-factor trace.** For distinct α, β, λ, μ,
  Tr[e^{αβ}_a e^{βλ}_i e^{λμ}_k e^{μα}_l] = Tr[P^α ∂_aP^β ∂_iP^λ ∂_kP^μ ∂_lP^α]
  (`loop4_short`, ≤ 3.4e−15). The reason is band selection: P^α ∂_aP^β = P^α ∂_aP^β P^β, and so on around the loop. So
  genuinely four-state content first appears among traces with 5 factors, which the Phase 3a catalogue (at most 4
  factors) could not contain. This is why Task C enumerates traces with up to 5 factors.

## 4. Task A: J1–J8 and the two-point expansion [A]

**Three routes.** Development models, at most 3 per (dimension, n).
1. **Projector traces** in double precision on small grids (2D N = 6, 3D N = 4), every ordered band choice, sampled
   components.
2. **Independent smooth gauge**, 90-digit mpmath, at 2 random points of one model per (dimension, n). The interband
   connections come from ∂H, the intraband connections and both covariant derivatives from central differences with
   step 1e−20 (truncation about 1e−40).
3. **Two-point expansion** by finite displacement: W^{αβ}_ij[k + tu, k + tv] in 40 digits at nine values of t, fitted
   by a degree-8 polynomial, three random direction pairs (u, v) per point.

Error measure: ‖LHS − RHS‖/max(‖LHS‖, ‖RHS‖, floor), maximum over models.

| Identity | 2D n = 3 | 2D n = 4 | 2D n = 5 | 2D n = 6 | 3D n = 3 | 3D n = 4 | 3D n = 5 | 3D n = 6 |
|---|---|---|---|---|---|---|---|---|
| J1 Tr[e^{βα}_i e^{αβ}_j] = A^{βα}_i A^{αβ}_j (90-digit route) | 8.8e−16 | 5.3e−15 | 9.6e−16 | 6.3e−15 | 1.8e−15 | 1.8e−15 | 5.2e−15 | 4.6e−15 |
| J1 = −Q^{αβ}_ij | 3.5e−16 | 1.3e−15 | 3.4e−16 | 2.3e−15 | 5.0e−16 | 8.5e−16 | 8.8e−16 | 1.4e−15 |
| J2 Tr[e^{βα}_i ∂_a e^{αβ}_j] = A^{βα}_i ∇_aA^{αβ}_j | 1.4e−15 | 6.2e−15 | 4.3e−15 | 7.8e−15 | 3.1e−15 | 1.7e−15 | 5.9e−15 | 5.2e−15 |
| J2 = −C^{αβ}_{i,aj} | 5.0e−16 | 1.3e−15 | 8.3e−16 | 3.0e−15 | 7.3e−16 | 7.7e−16 | 8.8e−16 | 1.4e−15 |
| J2 Tr[∂_a e^{βα}_i e^{αβ}_j] = −(C^{αβ}_{j,ai})* | 5.9e−16 | 1.5e−15 | 1.1e−15 | 3.1e−15 | 8.7e−16 | 1.0e−15 | 1.1e−15 | 1.5e−15 |
| J3 Tr[e^{βα}_i ∂_a∂_b e^{αβ}_j] = A^{βα}_i ∇_b∇_aA^{αβ}_j + (Q^α_{ba} + Q^β_{ab}) Q^{αβ}_ij | 1.3e−15 | 8.9e−15 | 1.5e−15 | 8.3e−15 | 3.3e−15 | 2.7e−15 | 7.0e−15 | 5.6e−15 |
| J4 Tr[∂_a e^{βα}_i ∂_b e^{αβ}_j] = ∇_aA^{βα}_i ∇_bA^{αβ}_j − (Q^α_{ab} + Q^β_{ba}) Q^{αβ}_ij | 1.6e−15 | 7.7e−15 | 3.9e−15 | 8.5e−15 | 3.2e−15 | 1.3e−15 | 6.2e−15 | 5.6e−15 |
| J5 Ricci identity (90 digits, both sides gauge covariant) | 9.0e−42 | 2.4e−40 | 1.8e−39 | 1.6e−41 | 1.4e−41 | 1.1e−41 | 1.8e−41 | 2.1e−41 |
| J5 in projector form: A^{βα}_i(∇_a∇_b − ∇_b∇_a)A^{αβ}_j = i(Ω^α_ab − Ω^β_ab) Q^{αβ}_ij (traces) | 8.7e−17 | 9.6e−17 | 1.2e−16 | 8.5e−17 | 8.1e−17 | 1.2e−16 | 1.1e−16 | 1.1e−16 |
| J6 Tr[e^{αβ}_a e^{βλ}_i ∂_b e^{λα}_k] = A^{αβ}_a A^{βλ}_i ∇_bA^{λα}_k | 1.6e−15 | 6.9e−15 | 4.1e−15 | 6.8e−15 | 2.2e−15 | 1.9e−15 | 3.7e−15 | 4.9e−15 |
| J6 ∂_b(triple) = sum of the three placements (traces) | 1.1e−16 | 1.2e−16 | 1.4e−16 | 1.2e−16 | 1.0e−16 | 1.2e−16 | 1.2e−16 | 1.2e−16 |
| J6 ∂_b(triple), covariant side (90 digits) | 1.5e−15 | 6.4e−15 | 4.0e−15 | 7.5e−15 | 2.3e−15 | 1.9e−15 | 3.7e−15 | 4.8e−15 |
| J7 Tr[e^{αβ}_a e^{βλ}_i e^{λμ}_k e^{μα}_l] = A^{αβ}_a A^{βλ}_i A^{λμ}_k A^{μα}_l | — | 7.9e−15 | 2.2e−15 | 8.2e−15 | — | 1.8e−15 | 4.7e−15 | 4.2e−15 |
| J8 curl (90 digits, gauge covariant) | 4.2e−41 | 4.9e−40 | 9.7e−40 | 3.6e−41 | 3.0e−41 | 3.9e−41 | 3.5e−41 | 6.3e−41 |
| J8 closed by A^{αβ}_a A^{βλ}_i (traces): Σ_{μ∉{λ,α}} (J7_{a,i,k,l} − J7_{a,i,l,k}) = −i(J6_{a,i,k,l} − J6_{a,i,l,k}) | 3.3e−16 | 1.4e−15 | 1.4e−15 | 1.1e−15 | 1.5e−15 | 5.8e−16 | 1.2e−15 | 8.8e−16 |
| Two-point expansion, order 0 | 1.8e−15 | 3.9e−15 | 4.8e−15 | 1.6e−15 | 2.1e−15 | 2.7e−15 | 2.7e−15 | 4.7e−15 |
| Two-point expansion, order 1 | 2.1e−15 | 5.6e−15 | 1.2e−14 | 2.6e−15 | 2.0e−15 | 1.7e−15 | 2.8e−15 | 4.4e−15 |
| Two-point expansion, order 2 | 2.8e−15 | 6.4e−15 | 6.0e−15 | 2.4e−15 | 3.1e−15 | 3.4e−15 | 4.2e−15 | 6.0e−15 |

- **Covariant forms.** The projector-only forms `A_nab2A` and `nabA_nabA` agree with the 90-digit
  A^{βα}_i ∇_b∇_aA^{αβ}_j and ∇_aA^{βα}_i ∇_bA^{αβ}_j to ≤ 9.0e−15 and ≤ 8.5e−15.
- **Single-state check.** Q^α_ab = Σ_{γ≠α} A^{αγ}_a A^{γα}_b from the same route equals Tr[P^α ∂_aP^α ∂_bP^α] to ≤ 4.1e−15.
- **J8 per fourth band.** For n ≥ 4 a single fourth-band term is not small. The ratio
  ‖(J7_{a,i,k,l} − J7_{a,i,l,k}) for one μ‖ / ‖Σ_μ (…)‖ ranges from 0.01 to 1.70 (components with k ≠ l). Only the sum
  over μ ∉ {λ, α} with unit weight, which includes μ = β, reduces to the three-point loop. For n = 3 the sum has one
  term (μ = β), so the ratio is exactly 1.
- **Gauge invariance** under independent random eigenvector phases: loop2_dd, loop2_d_d, loop3_d, loop4 and the
  covariant forms change by ≤ 1.7e−15 (relative).
- **The expansion formula of B.3 is confirmed as stated**, including the term
  ½x^a x^b (Tr[e^{βα}_j ∂_a∂_b e^{αβ}_i])*.

## 5. Task E, verification part: I0–I12 on the n = 6 models [E]

The Phase 3b checker (`studies/phu/interband/t1_identities.py`) was run unchanged on PHU_S1–S7. Grids are 2D N = 6 and
3D N = 4, with every ordered band choice and every component, plus the 60-digit route at 2 points of PHU_S1 and PHU_S6.

| Identity | Worst over PHU_S1–S7 |
|---|---|
| I0 gauge covariance, conjugation, curl, product rule (60 digits) | ≤ 3.1e−30 |
| I1 C^{αβ}_{a,ij} = −A^{βα}_a ∇_iA^{αβ}_j; the covariant form of Ξ | 5.9e−15 |
| I2 band exchange of C, Ξ, 𝒯, Q, 𝒦 | ≤ 2.9e−15 |
| I3 torsion is three-state; I11 third-band resolution | ≤ 3.1e−16 |
| I4 compatibility | 1.7e−15 |
| I5 Re[Ξ], Im[Ξ]; I6 symmetric combination | ≤ 1.8e−15 |
| I7 connection, Christoffel and Q band sums | ≤ 8.7e−16 |
| I8 partition identity, every split of the six bands (non-adjacent splits included) | 1.0e−14 |
| I9 energy-weighted band sum, velocity form | 5.7e−16 |
| I10 two-state Bianchi identity; Σ_{γ≠ν} Ω^{νγ} = Ω^ν | ≤ 1.7e−15 |
| I12 contorsion relations (𝒦 has no totally symmetric part: 5.0e−18) | ≤ 1.5e−15 |

## 6. Timing and revised estimate
- Task A took about 2 minutes and the I0–I12 re-check 12 seconds. The 90-digit route is far cheaper than estimated.
- The remaining estimates stand: Task C, at 2–4 h, is still the largest. The census tables will be appended below as
  checkpoint 3.
- New files (for the collaborator's review): `src/qgeom/geometry/dipole_loops.py`, `tests/test_phu_dipole_loops.py`
  (4 tests, pass), and `studies/phu/fourth_order/`. No existing file was edited apart from the conventions copy.

---

# Checkpoint 3: the label-free fourth-order census (Task C, layers L0–L2)

*Appended 2026-10-29. Script `studies/phu/fourth_order/census.py` → `results/census_<d>D_n<n>.json`, logs
`results/log_census_<d>D_n<n>.txt`; machinery `census_tools.py`. No label is used.*

## What is counted
- **Traces.** Tr[∂^{I₁}P^{b₁} ⋯ ∂^{I_m}P^{b_m}] with m ≤ 5 factors and the four index letters a, i, j, k each used once (total
  derivative count 4).
  - Band labels: the group labels, all of them present, plus summed labels σ, τ. These run over the bands outside the
    group, and each appears at least twice.
  - Duplicates under cyclic rotation and under renaming the summed labels are removed. Each trace is paired with its
    reverse (its complex conjugate). Real and imaginary parts are separate columns.
  - Trace pairs per group: 1,373 (single-state), 3,375 (two-state), 5,637 (three-state), 5,436 (four-state).
- **Baseline B** of a group:
  - the independent columns kept for every smaller group of the same data set, relabeled onto each subset of the group;
  - products of two second-order invariants (Re and Im of Q^x_ab, Q^{xy}_ab) whose bands together are exactly the group.
- **New independent real functions** = rank(B + traces) − rank(B). Rows include every tensor component (letter
  assignment), every ordered band assignment and every grid point, so a relation counts only if it holds as a tensor
  identity.
- **Layers** (named columns with band content exactly the group; each layer contains the previous ones):
  - L0: ∂∂Q^x, ∂Q^x_{a,ij}, Q^x_{a,ijk} (Λ, Λ̃), ∂∂Q^{xy}, ∂C^{xy} (Ξ, the torsion 𝒯 and T^{xy} are inside C), and
    ∂(triple);
  - L1: L0 plus the loop traces J3, J4, J6 (every link and orientation) and J7;
  - L2: L1 plus unit-weight band sums over bands outside the group (of loops, ∂C, ∂∂Q, ∂(triple), and of products that
    share the summed band).
- **remaining after Lk** = rank(B + Lk + traces) − rank(B + Lk).
- **Named outside the trace span** = rank(B + Lk + traces) − rank(B + traces). It is 0 everywhere, except for the one
  numerical direction in the 2D four-state groups (see the notes).

## Census tables
Development models with normal or Chern gaps:
- 2D n = 4: PHU_M5–M7; 2D n = 5: PHU_F1, F2, D3; 2D n = 6: PHU_S1–S3;
- 3D n = 4: PHU_M12, M13; 3D n = 5: PHU_F3, F4, D6; 3D n = 6: PHU_S6.

Grids 2D N = 8, 3D N = 4. Rows per group: 12k, 20k, 30k, 40k. Every rank is below one tenth of the rows.

Each entry: new independent real functions / remaining after L0, L1, L2 / rank added by the lower-order products.

| Group | 2D n = 4 | 2D n = 5 | 2D n = 6 | 3D n = 4 | 3D n = 5 | 3D n = 6 |
|---|---|---|---|---|---|---|
| single-state | 75 / 61, 61, **0** / +8 | 75 / 61, 61, **0** / +8 | 75 / 61, 61, **0** / +8 | 102 / 88, 88, **0** / +11 | 102 / 88, 88, **0** / +11 | 102 / 88, 88, **0** / +11 |
| two-state | 99 / 76, 67, **0** / +48 | 124 / 101, 92, **0** / +48 | 124 / 101, 92, **0** / +48 | 138 / 103, 91, **0** / +75 | 178 / 143, 131, **0** / +75 | 178 / 143, 131, **0** / +75 |
| three-state | 14 / 10, **0**, 0 / +11 | 102 / 74, 23, **0** / +84 | 138 / 110, 54, **0** / +84 | 17 / 10, **0**, 0 / +17 | 153 / 107, 26, **0** / +138 | 210 / 164, 72, **0** / +138 |
| four-state | 0 / — / +0 | 6* / 6, 1*, 1* / +2 | 49* / 49, 1*, 1* / +42 | 0 / — / +0 | 5 / 5, **0**, 0 / +2 | 81 / 81, **0**, 0 / +69 |

**Bold**: the first layer at which nothing remains.

## Reading
- **Every fourth-order trace is spanned by named columns, at the latest by the unit-weight band sums (L2).** So
  layers L3 (inverse-metric contractions) and L4 (normal-frame columns) are not needed for any group. Task D's columns
  are reported separately, with their reductions.
- **Single state.** The derivatives of single-state forms and Q^x_{a,ijk} (L0) give 14 (3D) of the 102 new
  functions. Band sums over the other bands of two-state loops and of ∂C, ∂∂Q (L2) give the rest. This is the
  fourth-order analogue of the connection sum rule (I7): single-band content hidden in Σ_{σ≠ν} sums.
- **Two state.** L0 (∂∂Q^{νγ}, ∂C^{νγ}) gives 35 functions, and J3, J4 a further 12 (3D). The rest needs third-band
  sums of J6 and ∂(triple) (L2).
- **Three state.** ∂(triple) and the J6 traces span 46 + 92 of 210 (3D, n = 6). The unit-weight fourth-band sums of
  J7 give the remaining 72.
- **Four state.** For n = 4 there is no band outside the quadruple. Then J7 equals the one-term band sum of a
  three-state trace, so the four-state group adds nothing. For n ≥ 5, J7 spans every new four-state function (3D: 5
  at n = 5, 81 at n = 6).
- **Dependence on n.** The counts grow with the number of bands outside the group: the lower groups' band sums contain
  the group's bands whenever few bands are left outside. They are equal for n = 5 and n = 6 in the single- and
  two-state groups, but still grow from n = 5 to n = 6 in the three- and four-state groups. So the n = 6 numbers are
  lower bounds for general n. The statement "L2 spans everything" holds for every n tested.
- **2D against 3D.** The 2D counts are lower: three-index antisymmetrization vanishes in 2D. Per group (n = 6):
  27 (single), 54 (two), 72 (three), 32 (four) fewer independent real functions than in 3D.
- **Numerical notes.**
  - Every gap is clean (kept singular value ≥ 1e−5, dropped ≤ 3e−10), except the 2D four-state groups (\*). There the
    kept and dropped singular values are 2e−9 / 5e−10 (n = 5) and 1e−9 / 6e−10 (n = 6), and one direction is
    borderline.
  - That direction is reported both as "remaining" and as "named outside the trace span". The second is impossible:
    J7 is itself one of the 5-factor traces. So it is a numerical artifact, and the 2D four-state count is 5 (n = 5)
    and 48 (n = 6) to within one.
  - An earlier zero test (relative to the block median) let identically zero traces through as new functions. It was
    replaced by a test relative to the largest column norm before these runs. The Phase 3a numbers are reproduced
    exactly with it (`leftover.py`: 1017, 1155, 1201, 1303, then +2).

## The 2 leftover three-state functions of Phase 3a (B.5)
- `leftover.py` reproduces the Phase 3a setting exactly (3D n = 5, PHU_F3, F4, grid N = 5, traces with at most 4
  factors): span ranks 1017 / 1155 / 1201 / 1303, and the three-point expansion adds **2**.
- **They are spanned at layer L1**: adding the J6 traces (and J3, J4 of the pairs) to the Phase 3a span leaves 0.
- The explicit combination is extracted in the final report.

---

# Process incident, 2026-10-29: two runs stalled for hours (Claude Code's error)

This section records a mistake by the Claude Code session that ran Phase 4a. It wasted several hours of the user's time
and of the machine's computing. It is written so that whoever drafts the next phase prompt (the user or Claude chat) can
copy the guardrails at the end into the prompt as hard rules. The final report `phu_phase4a.md` repeats it.

## What happened
- **Task E sum rules** (`studies/phu/fourth_order/identities4.py sums`, meant to write `results/identities4_sums.json`):
  started 2026-10-28 23:49 and ran 3 h 34 min **without producing a single result**. Its log
  (`results/log_identities4_sums.txt`) stayed empty, because the script printed only after a whole data set had finished.
  At the end it held 19.2 GB of memory and kept about 9 cores busy. Claude Code stopped it at 03:23; all of that
  computation was thrown away.
- **Task D reductions** (`normal_frame.py`, writing `results/normal_frame.json`): started 23:29. Its last output
  (`results/log_normal_frame.txt`) was at 01:05, at 54 of 74 columns. It then made **no progress for more than 2 h 18 min**,
  because the machine was out of memory (below).
- **The machine** (64 GB of memory, 16 cores) was out of memory: 25.5 of 26.6 GB of disk swap in use, about 64 MB of
  memory free, load average 16.7. Once a computer swaps this hard, it spends its time moving data between memory and disk
  and computes almost nothing.
- **Status reporting was wrong too.** When the user asked whether the runs had finished, Claude Code said Task D had "about
  30–40 minutes left" and that it could not estimate the sum rules. It said this without looking at memory, swap or the time
  of the last log line, which would have shown both runs had stalled. The user had to ask twice before the problem was found.

## Root cause
1. **No size estimate before launch.** In the energy-weight test (SR4) every column of the three-state library (8,568
   columns for 3D n = 5) was multiplied by two energy differences, giving about 17,300 columns. Their rank was tested
   on 25,600 rows (400 blocks × 64 points). That is about 3.5 GB for one real matrix before any complex intermediates,
   and a rank test whose cost grows as rows × columns², done twice per data set. The 3D n = 6 library is larger still. None
   of this was estimated in the plan.
2. **Redundant columns.** The library has far fewer independent functions than columns. Because each energy difference
   is a single number at each point for a given choice of bands, it is exact to reduce the library to an independent
   spanning subset first and then apply the weights. The script did not do this.
3. **Two heavy runs at once** with no check of the total memory.
4. **No progress output and no watchdog**, so a run could stay silent for hours without anyone noticing.

## Fix (applied)
- Stopped the sum-rule run.
- `identities4.py` now reduces the three-state library to an independent spanning subset before the tests and the
  energy weights. It also prints every result as soon as it is computed, and runs one data set per process
  (`python identities4.py sums 3 5` → `results/identities4_sums_3D_n5.json`, log `results/log_identities4_sums_3D_n5.txt`).
- After the fix, the first sum-rule result appeared about 2 minutes after launch (using 2.3 GB at that point). The old run had
  produced nothing in 3.5 hours.

## Proposed compute guardrails (paste into the next phase prompt as hard rules)
1. **Size every run before launching it.** In the plan, list each large matrix (rows × columns), its memory
   (rows × columns × 8 bytes, doubled for complex intermediates), the cost of the largest rank or SVD test, and the predicted
   peak memory and run time of each run.
2. **Memory budget.** The peak memory of all runs going at the same time must stay below half of physical memory (32 GB on
   the user's Mac). Before launching, check free memory and swap (`vm_stat`, `sysctl vm.swapusage`). Do not launch while swap
   is in use or growing.
3. **Reduce before multiplying.** Libraries that get weighted, multiplied or combined are first reduced to an independent
   spanning subset. Choose the number of rows as 3–4 times the number of columns, not as a fixed number of blocks.
4. **Pilot first.** Run the smallest data set alone and measure its time and peak memory (`/usr/bin/time -l`).
   Extrapolate to the other data sets and report the numbers before launching them.
5. **Progress output.** Every run prints after each test and at least every 10 minutes. Results are written per data set,
   so partial work survives if a run is stopped.
6. **Watchdog.** If a run prints nothing for 30 minutes, or for twice its estimate, check CPU, memory and swap
   immediately. Stop it if it is swapping or stalled, and tell the user in the same turn. Never leave a silent run going on
   the hope that it will finish.
7. **Honest status.** When the user asks about status, report what was measured: the time of the last output, memory and
   swap. Give a remaining-time estimate only together with what it is based on.
8. **Approval thresholds.** Any single run predicted to take more than 1 hour or more than 16 GB needs the user's OK with
   its estimate. Any run that exceeds its approved time by a factor of 2 is stopped and reported.
