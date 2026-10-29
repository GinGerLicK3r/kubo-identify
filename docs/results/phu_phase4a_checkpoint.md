# Phase 4a checkpoint: the dipole-loop layer and the identity checks (Task A, Task E verification part)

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
