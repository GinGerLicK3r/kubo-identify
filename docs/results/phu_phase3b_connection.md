# Phase 3b, checkpoint 1: the two-state connection, label checks, band-summed invariance, intrinsic/extrinsic

## Conventions v14 note (2026-11-05)

Two-state scope: the projector traces define Q^{αβ} and C^{αβ} for every pair, α = β included. The rank-one form −A^{βα}A^{αβ}, the covariant forms −A^{βα}∇A^{αβ}, band exchange and −Tr[e^{βα}e^{αβ}] hold only for α ≠ β (conventions Section 3); read that restriction into every such statement here.

I1, I2 and the covariant form of Ξ were checked on pairs of distinct bands only, which is their scope. Compatibility and the decompositions of C hold for every pair.

Every number in this file is unchanged (`docs/results/phu_conventions_v14_migration.md`). The text below is left as written.

*Branch `feature/phu-phase3`, 2026-10-28. Exploratory work in the user's lane, not a ticket. macOS 15.2 (arm64),
Python 3.12.7, NumPy 2.5.4, mpmath 1.3.0. Code written with Claude Code (Opus 5.5) under the user's direction;
disclose as AI-tool use per the course rules. Notation follows `docs/notes/CONVENTIONS.md` v10 and Appendix N of
the Phase 3 specification. Tasks: addendum v6, M6 (T1–T4), and Task F of the main specification.*

**Blind rule.** Manuscript Eqs. (13), (15), (18) and (24) (including its q-linear part), the user's multiband hand
expansions, and Kozii et al., PRL 126, 156602 (2021), Supplemental Material Section I.C were not looked at,
reconstructed or used.

**Sources.** Scripts are in `studies/phu/interband/`; every number names script → output file. Abbreviations used
only in this list: [T1] `t1_identities.py` → `results/t1_identities.json`; [F] `label_checks.py` →
`results/label_checks.json`; [T2] `t2_rank.py` → `results/t2_rank.json`; [T3] `t3_span.py` →
`results/t3_span.json`; [S] `t3_split.py` → `results/t3_split.json`; [T4] `t4_intrinsic.py` →
`results/t4_intrinsic.json`. Commits: models 3723e62, T1 839c786, F 169f453 and 79adefe, T2 fa59540, T3 4de1ca3, T4 and this report: the commit
that adds this file.

**User decisions applied (2026-10-27).**
- Q1: the main library uses the triple only with the weight (ε^μ − ε^ν)/(ε^γ − ε^ν). Unit-weight third-band content
  enters only through 𝒯^{νγ}. The second weight (ε^γ − ε^μ)/(ε^γ − ε^ν), which together with the first spans the
  unit-weight triple sum, is a separate library variant.
- Q2: PHU_F1–F4 (n = 5) are reused as development models, and new sets were added (below).
- Q3: the unoccupied-split test is applied to the geometric factor of each band-summed piece.
- Orientation rule (user's clarification): a sum over all third bands μ ∉ {ν, γ} that belongs to one
  (occupied ν, unoccupied γ) pair is an internal sum of that pair object, like the third-band sum inside 𝒯^{γν}. It
  is kept whole and never split by occupation. Forbidden are tensors with two unoccupied band labels, and a second
  independent outer sum over unoccupied bands. The unrestricted diagnostic library is always run and reported.

**Words used below.**
- *New independent real functions beyond a span*: rank increase when the columns of a quantity are added to the
  columns of the span. One coefficient per column is used for every row (grid point, band assignment, assignment of
  momentum axes to the free index letters, model), so a relation counts only if it holds as a tensor identity.
- *Relative error*: ‖LHS − RHS‖/max(‖LHS‖, ‖RHS‖, reference) over every point, component and band choice of a
  model, maximum over models. The reference is the norm of C^{αβ} (or (ε^γ − ε^ν)C^{αβ}), for identities whose
  sides can vanish.

## 1. Models (M1, M3)

`make_models.py` (same model class as Phase 3a), committed in 3723e62 before any form, word or label was evaluated:

| Set | Models | d | n | Category | Minimum adjacent gap | Lattice Chern numbers, bands 1 … n |
|---|---|---|---|---|---|---|
| Development 3b | PHU_D1, D2 | 2 | 4 | Chern, normal gaps | 0.346, 0.406 | (0, 1, 1, −2), (0, −1, 1, 0) |
| | PHU_D3, D4 | 2 | 5 | Chern, normal gaps | 0.383, 0.343 | (−2, 2, 1, 0, −1), (−1, 1, 1, −1, 0) |
| | PHU_D5 | 2 | 5 | small gap | 0.072 | (−1, 1, 0, −1, 1) |
| | PHU_D6, D7 | 3 | 5 | normal, small gap | 0.361, 0.059 | — |
| Fresh held-out (not read) | PHU_G1–G6 | 2, 3 | 4, 5 | normal, Chern, small gap | SHA-256 `159847c6…bfe1` | — |

- *Chern models.* Plain rejection sampling with hopping 0.5–1.0 against level spacing 1.0–2.0. Band inversions then
  give nonzero Chern numbers with every adjacent gap ≥ 0.30; no seeded construction was needed.
- *Reused.* Development PHU_M1–M14 (n = 3, 4) and PHU_F1–F4 (n = 5), two-band PHU_T1–T4.
- *Identity checks only.* Two seeded 3D n = 2 models (seed 20261110, inside `t1_identities.py`).
- *Held-out.* PHU_H1–H10 (3a) and PHU_G1–G6 have not been read.

## 2. T1: the identities I0–I12 in repository code

`src/qgeom/geometry/multistate_invariants.py` (new) implements every object as an exact trace expression:
Ξ^{αβ}, Γ^{αβ}, Γ̃^{αβ}, T^{αβ}, 𝒦^{αβ}, the I11 third-band terms, the H-inserted words. Gauge invariance under
random eigenvector phases holds to ≤ 1.2e−15 (`tests/test_phu_interband.py`).

Worst relative error per identity [T1] (grids 2D N = 6, 3D N = 4; every ordered pair, every component):

| Identity | 2D n = 2 | 3D n = 2 | 2D n = 3 | 3D n = 3 | 2D n = 4 | 3D n = 4 | 2D n = 5 | 3D n = 5 |
|---|---|---|---|---|---|---|---|---|
| I1 C^{αβ}_{a,ij} = −A^{βα}_a ∇_iA^{αβ}_j (60 digits) | 1.4e−15 | 7.1e−16 | 2.0e−15 | 2.2e−15 | 3.8e−15 | 3.2e−15 | 3.0e−15 | 2.2e−15 |
| Ξ^{αβ}_{a,ij} = −½A^{βα}_a(∇_iA^{αβ}_j + ∇_jA^{αβ}_i) (60 digits) | 1.4e−15 | 7.1e−16 | 2.0e−15 | 2.2e−15 | 3.8e−15 | 3.2e−15 | 3.0e−15 | 2.2e−15 |
| I2 C^{βα} = (C^{αβ})* | 6.9e−16 | 6.3e−16 | 1.3e−15 | 7.5e−16 | 2.5e−15 | 1.0e−15 | 1.3e−15 | 1.1e−15 |
| I2 Ξ^{βα} = (Ξ^{αβ})* | 7.0e−16 | 6.2e−16 | 1.2e−15 | 7.6e−16 | 2.4e−15 | 1.0e−15 | 1.3e−15 | 1.1e−15 |
| I2 𝒯^{βα} = (𝒯^{αβ})* | 8.8e−17 | 8.5e−17 | 2.5e−16 | 1.8e−16 | 5.9e−16 | 2.1e−16 | 3.3e−16 | 2.2e−16 |
| I2 Q^{βα} = (Q^{αβ})* | 3.2e−16 | 4.0e−16 | 6.7e−16 | 6.6e−16 | 8.7e−16 | 8.4e−16 | 8.8e−16 | 9.4e−16 |
| I3 torsion is three-state | 5.3e−17 | 4.8e−17 | 1.5e−16 | 1.4e−16 | 3.6e−16 | 2.5e−16 | 2.6e−16 | 2.7e−16 |
| I4 compatibility | 4.1e−16 | 3.3e−16 | 6.5e−16 | 4.4e−16 | 1.3e−15 | 5.2e−16 | 8.2e−16 | 6.7e−16 |
| I5 Re[Ξ^{αβ}] | 4.0e−16 | 3.7e−16 | 7.1e−16 | 5.7e−16 | 1.3e−15 | 7.3e−16 | 8.7e−16 | 8.6e−16 |
| I5 Im[Ξ^{αβ}] | 1.4e−16 | 2.5e−16 | 2.3e−16 | 2.6e−16 | 5.0e−16 | 2.7e−16 | 3.1e−16 | 3.4e−16 |
| I5 n = 2: Re[Ξ^{αβ}] = Γ^{αβ} and T^{αβ} = ½(T^α − T^β) | 3.8e−16, 8.2e−17 | 2.6e−16, 8.8e−17 | — | — | — | — | — | — |
| T^{αβ} = six-ordering average of Im[C^{αβ}] (conventions) | 1.4e−16 | 1.9e−16 | 1.7e−16 | 1.6e−16 | 2.3e−16 | 1.6e−16 | 2.4e−16 | 1.8e−16 |
| I6 symmetric combination | 4.0e−16 | 3.4e−16 | 7.2e−16 | 5.4e−16 | 1.4e−15 | 7.4e−16 | 8.7e−16 | 8.4e−16 |
| I7 connection sum rule | 2.0e−16 | 9.1e−17 | 4.7e−16 | 3.0e−16 | 7.3e−16 | 3.5e−16 | 5.0e−16 | 4.1e−16 |
| I7 Σ_{β≠α}Q^{βα} = −Q^α and Σ_{β≠α}Γ^{βα} = −Γ^α | ≤ 7.7e−17 | ≤ 6.2e−17 | 2.1e−16 | 2.3e−16 | 2.3e−16 | 2.3e−16 | 2.9e−16 | 2.4e−16 |
| I8 partition identity, every split (non-adjacent splits alone) | — | — | 5.8e−16 (5.4e−16) | 4.5e−16 (4.5e−16) | 6.2e−15 (6.2e−15) | 1.2e−15 (1.1e−15) | 1.3e−14 (1.3e−14) | 2.0e−15 (2.0e−15) |
| I9 energy-weighted band sum, velocity form | 1.5e−16 | 8.6e−17 | 2.0e−16 | 2.3e−16 | 4.9e−16 | 3.6e−16 | 4.2e−16 | 3.6e−16 |
| I10 two-state Bianchi identity | — | 4.0e−16 | — | 1.2e−15 | — | 1.7e−15 | — | 2.1e−15 |
| I10 Σ_{γ≠ν}Ω^{νγ} = Ω^ν | 2.1e−16 | 2.5e−16 | 7.1e−16 | 5.9e−16 | 1.2e−15 | 8.9e−16 | 9.6e−16 | 9.4e−16 |
| I11 third-band resolution of 𝒯^{αβ} | 5.3e−17 | 4.8e−17 | 1.4e−16 | 1.1e−16 | 3.5e−16 | 1.9e−16 | 2.2e−16 | 2.1e−16 |
| I12 C = Γ + i(T + ½Γ̃) + 𝒦 | 3.9e−16 | 3.6e−16 | 6.7e−16 | 5.3e−16 | 1.3e−15 | 6.4e−16 | 7.6e−16 | 7.9e−16 |
| I12 Re[𝒦] = Re[C] − Γ; 𝒦^{βα} = (𝒦^{αβ})*; Re[𝒦_{h,ij} + 𝒦_{h,ji}] = −Re[𝒯_{i,jh} + 𝒯_{j,ih}] | ≤ 3.8e−16 | ≤ 2.7e−16 | ≤ 6.3e−16 | ≤ 4.7e−16 | ≤ 1.2e−15 | ≤ 5.9e−16 | ≤ 6.9e−16 | ≤ 7.5e−16 |
| I12 𝒦 has no totally symmetric part (relative to C) | 3e−33 | 2e−33 | 3.9e−18 | 3.2e−18 | 9.1e−18 | 5.2e−18 | 4.8e−18 | 5.7e−18 |
| I0 gauge covariance, conjugation, product rule, curl (60 digits) | ≤ 1.5e−30 | ≤ 2.2e−30 | ≤ 7.6e−30 | ≤ 3.5e−30 | ≤ 1.2e−30 | ≤ 1.5e−30 | ≤ 2.1e−30 | ≤ 2.5e−30 |

- **Every identity holds. Worst: 1.3e−14,** the partition identity on 2D n = 5, where the sum has many terms.
- **I0.** Checked at 2 random points of one model per (d, n). The smooth gauge fixes the phase of each
  eigenvector's largest component. A^{αα}_i and ∂_iA^{αβ}_j come from central differences, step 1e−15, in 60-digit
  arithmetic, so the I0 errors sit at the 1e−30 truncation level. A second gauge e^{iφ^α[k]}, with φ^α smooth and
  random, tests the covariance. I1 and the covariant form of Ξ compare 60-digit A ∇A with the double-precision trace
  definition, hence about 1e−15.
- **I8** was checked for every split of all bands into two nonempty groups (n = 3–5), including every
  non-adjacent one, for example occupied = {1, 3} for n = 5.

## 3. Task F: the labels

**Definition used** (`observables/interband_kernel.py`, `labels.py`): the (ν, γ) summand of manuscript Eq. (23) at
fixed k, *including the prefactor −i*,

  Y^{νγ}_{ij}[k, q] = −i (F^{νγ}_{ij}[k, q]/(ε^ν[k] − ε^γ[k + q])² − F^{νγ}_{ji}[k, −q]/(ε^ν[k] − ε^γ[k − q])²),

so that σ_ij[q] = (1/S) Σ_k Σ_{ν occ} Σ_{γ unocc} Y^{νγ}_{ij}[k, q].
- **Taylor coefficients.** Y^{νγ}_{ij}, Y^{νγ}_{ij,h} and Y^{νγ}_{ij,hk}, so that
  Y^{νγ}_{ij}[k, q] = Y^{νγ}_{ij} + Y^{νγ}_{ij,h}q^h + Y^{νγ}_{ij,hk}q^hq^k + ….
- **Exact multivariate series.** Built from the per-band jets (P to order 2, H to order 3), with the reciprocal
  series of the denominator.
- **Every ordered pair ν ≠ γ.** The summand does not depend on which bands are occupied.

**Checks** [F] (development models of every set; grids 2D N = 8, 3D N = 4):

| Check | Order q⁰ | Order q¹ | Order q² |
|---|---|---|---|
| Independent route, 40-digit literal summand (mpmath eigenvectors, 5-point differences in q, step 1e−7), polarized to components | 1.2e−14 | 1.8e−15 | 2.0e−15 |
| Finite q, double precision (11-point interpolation, h = 0.02), polarized components, normal-gap models | 6e−14 | ≤ 1e−12 | ≤ 5e−11 |
| same, small-gap and Chern models (interpolation limited by h against the gap) | 6e−14 | ≤ 5.3e−6 | ≤ 3.0e−5 |
| Random eigenvector phases | ≤ 1.1e−15 | ≤ 1.1e−15 | ≤ 1.1e−15 |
| max \|Im[Y]\| / max \|Y\| | 1.0e−15 | — | 2.0e−15 |
| max \|Re[Y]\| / max \|Y\| | — | ≤ 4e−16 | — |

- **Reality.** The order-q⁰ and order-q² terms are real, and the order-q¹ term is purely imaginary. So the
  order-q¹ fit target is Im[Y^{νγ}_{ij,h}].
- **Symmetry in ij.** The order-q⁰ term is antisymmetric in ij and the order-q¹ term symmetric. This follows from
  the definition: the second term of the summand is the first with i ↔ j and q → −q.
- **Insulator band sum of the order-q⁰ term** [F], for every occupied set (all subsets, contiguous and
  non-contiguous) of every model:

    Σ_{ν∈occ} Σ_{γ∉occ} Y^{νγ}_{ij} = −Σ_{ν∈occ} Ω^ν_{ij},

  factor exactly −1, residual ≤ 5.0e−15. With σ_ij = (1/S) Σ_k (…), the static q → 0 conductivity of an insulator is
  therefore −(1/S) Σ_k Σ_{ν occ} Ω^ν_{ij} in units e = ħ = 1, with the sign of Ω in conventions Section 2.
- **Stored for Phase 4.** `store_labels.py` writes the orders q⁰, q¹ and q² of every development model on the fit
  grids (2D N = 24, 3D N = 8) to `studies/phu/interband/cache/`. These arrays are not committed (138 MB). Their SHA-256
  hashes and the code commit are in `results/labels_manifest_development.json`, and the same command regenerates
  them. The jets used (P to order 2, H to order 3) are exactly what the order-q² term needs; this did not change the
  cost estimate.

## 4. T2: rank classification of the parts of C^{αβ}

New independent real functions of each part beyond the spans (a), (b), (c) [T2]. Each part is taken with every
placement of the letters a, i, j; the first number is the part's own rank. Spans:
- (a) ∂g^{αβ} and ∂Ω^{αβ};
- (b) (a) plus the third-order single-state forms of α and β (Re[Q], Im[Q], ∂g, ∂Ω);
- (c) (b) plus the other four parts.

| Part | n = 2 (2D and 3D) | n = 3, 4, 5, 2D | n = 3, 4, 5, 3D |
|---|---|---|---|
| Re[Ξ^{αβ}] | 3; 0 / 0 / 0 | 3; 2 / 2 / 0 | 3; 2 / 2 / 0 |
| Im[Ξ^{αβ}] | 3; 1 / 0 / 0 | 3; 3 / 3 / 0 | 3; 3 / 3 / 0 |
| Re[𝒯^{αβ}] | identically 0 | 2; 2 / 2 / 0 | 3; 3 / 3 / **1** |
| Im[𝒯^{αβ}] | identically 0 | 2; 2 / 2 / 0 | 3; 2 / 2 / 0 |
| T^{αβ} | 1; 1 / 0 / 0 | 1; 1 / 1 / 0 | 1; 1 / 1 / 0 |

Singular-value gaps: last kept ≥ 3e−2, first dropped ≤ 1.7e−15 (relative to the largest), every data set.

- **The counts do not depend on n ≥ 3.** No relation among these parts is specific to n = 3, 4 or 5.
- **Re[𝒯^{αβ}] in 3D carries one real function that nothing else spans**, for n ≥ 3: not g^{αβ}, Ω^{αβ} or their
  derivatives, not the single-state forms of α and β, not the other four parts. Every other part is fixed by the
  rest once all five are present (column (c) = 0). In 2D that direction is absent.
- **Im[𝒯^{αβ}]** has 3 functions in 3D, and 1 of them lies in span (a). That one is the totally antisymmetric part
  (next item).
- **Totally antisymmetric part of Im[𝒯^{αβ}]** (3D, n ≥ 3):

    (1/6) Σ_{(x,y,z)} sgn[(x,y,z)] Im[𝒯^{αβ}_{x,yz}] = (1/6)(∂_aΩ^{αβ}_{ij} + ∂_iΩ^{αβ}_{ja} + ∂_jΩ^{αβ}_{ai}),

  with the sum over the six orderings (x, y, z) of (a, i, j). The fitted factor is exactly 1/6 and the residual is
  ≤ 7.4e−14 (n = 3, 4, 5). This is the two-state Bianchi identity I10 in another form: by band exchange, the cyclic
  sum of Im[𝒯^{γν}] is minus that of Im[𝒯^{νγ}]. In 2D both sides vanish.
- **n = 2 limits, in single-state forms of α** [T2, `n2_limits`; exact fractions, residual ≤ 1.0e−15]:
  - Re[Ξ^{αβ}_{a,ij}] = −Γ^α_{a,ij}. This uses Re[Ξ^{αβ}] = Γ^{αβ} (I5) and g^{αβ} = −g^α (I7 with one other band).
  - Im[Ξ^{αβ}_{a,ij}] = T^α_{aij} + ½Γ̃^α_{a,ij}. The fit returns ⅓Γ̃^α_{a,ij} − ⅙Γ̃^α_{i,ja} − ⅙Γ̃^α_{j,ai}, the same
    thing, because Γ̃_{a,ij} + Γ̃_{i,ja} + Γ̃_{j,ai} = 0 for any antisymmetric Ω.
  - T^{αβ}_{aij} = T^α_{aij}. With I5 (T^{αβ} = ½(T^α − T^β)) this means T^β = −T^α for two bands.
  - Re[𝒯^{αβ}] = Im[𝒯^{αβ}] = 𝒦^{αβ} = 0.
  - So for n = 2, C^{αβ} = −Γ^α + i(T^α + ½Γ̃^α).

## 5. T3: are the labels invariant-expressible? (label-free span tests)

**Library** (`src/qgeom/geometry/band_library.py`, new; rule-generated per Appendix R, H and addendum M5; nothing
looked at a label). Columns are (third-band weight) × (energy factor) × (form), with the index letters exactly
{i, j} or {i, j, h}, each once, (anti)symmetrized in ij like the target.
- **Energy factors.** Velocities, accelerations and third derivatives of ε^ν, ε^γ and (inside third-band sums) ε^μ,
  each divided by ε^γ − ε^ν, so that the energy degree is zero, with at most three such powers.
- **Third-band sums.** Σ_{μ≠ν,γ}, with weight 1 or (ε^μ − ε^ν)/(ε^γ − ε^ν) and one coefficient for every third
  band.
- **Forms.**
  - two-state g, Ω, ∂g, ∂Ω, Re[Ξ], Im[Ξ], Re[𝒯], Im[𝒯] and T of the pairs (ν, γ), (ν, μ), (γ, μ), with one band order
    per pair;
  - single-state g, Ω, ∂g, ∂Ω, Re[Q], Im[Q] of ν, γ and μ;
  - Re and Im of the triple Tr[e^{νγ}_x e^{γμ}_y e^{μν}_z], both orientations.
- **Deduplication.** Columns that vanish identically, or equal an earlier column up to sign on 3D n = 5 data, are
  dropped. 14 distinct columns remain at order q⁰ and 238 at order q¹, including the variants below.
- **Variants.**
  - *two_state:* no third band.
  - *inv:* invariant columns, triples with the weight (ε^μ − ε^ν)/(ε^γ − ε^ν) only.
  - *inv_w2:* inv plus triples with (ε^γ − ε^μ)/(ε^γ − ε^ν). Together the two weights span the unit-weight triple
    sum, a combination of three-state invariants (it also equals i × Tr[P^ν ∂_xP^γ ∂_yP^γ ∂_zP^ν], the second trace in
    the definition of C^{γν}, which is not a building block and is not named, conventions v11).
  - *inv_H:* inv plus the H-inserted words (velocity-inserted words of 3a S2, velocity-dressed torsion).
  - *all.*

**Band-summed labels.** Σ_{ν∈occ} Σ_{γ∉occ} Y^{νγ}, for every occupation pattern of M5: n = 4 with one and two
occupied bands, n = 5 with one, two and three, every subset, so non-adjacent ones too. One coefficient per column
for all patterns.
- *Oriented library:* the pair columns summed over the pattern. It leaves out two-state forms of (γ, μ) and
  single-state forms of μ, which would carry two unoccupied labels, but keeps the internal third-band sums whole. It
  adds Σ_{ν∈occ} single-state forms of ν and Σ_{ν<ν′∈occ} two-state forms of (ν, ν′).
- *Unrestricted library:* every pair column, plus single-state and two-state forms of unoccupied bands and pairs.

**Result** [T3]: relative least-squares residual, and whether the label lies in the span (rank test). General data:
n = 4 and 5, 2D and 3D, development models; grids 2D N = 5, 3D N = 3.

| Label | two_state | inv | inv_w2 | inv_H | all |
|---|---|---|---|---|---|
| order q⁰, pair-resolved | 3e−15, in span | in span | in span | in span | in span |
| order q⁰, band-summed, oriented / unrestricted | in span / in span | in span / in span | — | — | — |
| order q¹, pair-resolved | 9e−2, **not in span** | 3e−2, **not in span** | 3e−15, in span | 9e−15, in span | 2e−15, in span |
| order q¹, band-summed, oriented | 7e−2, not in span | **3e−15, in span** | in span | in span | in span |
| order q¹, band-summed, unrestricted | 7e−2, not in span | 1e−14, in span | in span | in span | in span |

The same pattern holds separately in 2D and in 3D, and for n = 3. For n = 2 the two-state columns alone span both
orders, pair-resolved and band-summed (residuals ≤ 1.4e−15).

**What this settles.**
- **Order q⁰:** invariant-expressible per pair, with two-state forms of (ν, γ) and single-state forms, no third band.
- **Order q¹, per pair: expressible in invariants** (classification corrected 2026-10-28, no rerun): two-state
  invariants plus third-band sums of three-state invariants. It is **not** expressible with two-state invariants plus
  energy-weighted three-state terms alone (inv: residual 3e−2): it needs one more independent real function, supplied by
  the unit-weight third-band sum of Im[triple] (inv_w2; a combination of invariants) or by the velocity-inserted traces
  (inv_H; not invariants).
- **Order q¹, after the band sum** over occupied ν and unoccupied γ: **expressible with the oriented inv library.** No w2
  triples, no velocity insertion, no unoccupied-pair tensor are needed: the unit-weight piece becomes the torsion of
  occupied pairs.
- **The velocity-dressed torsion is not needed** as an independent column. By I9 it equals
  i (ε^γ − ε^ν) Σ_{μ≠ν,γ} ((ε^μ − ε^ν)/(ε^γ − ε^ν)) (Tr[e^{νγ}_a e^{γμ}_b e^{μν}_c] − Tr[e^{νγ}_a e^{γμ}_c e^{μν}_b]),
  so it lies in the w1-weighted triple columns, which inv already contains.

**Unoccupied-split test** [S]. H′ = Σ_{ν∈occ} ε^ν P^ν + P^u M P^u + E₀P^u keeps every occupied P^ν[k] and ε^ν[k]
(recovered to ≤ 1.1e−14). Here M is a random smooth Hermitian Fourier matrix, P^u = 𝕀 − Σ_{ν∈occ} P^ν, and E₀ puts the
unoccupied block above the occupied bands. The jets of H′ follow exactly from the band jets of H by the Leibniz
rule (`split_model.py`). Three draws per pattern; development n = 4 and 5 models; every M5 pattern.

| Band-summed piece Σ_{ν∈occ} Σ_{γ∉occ} (…) | Relative change, min … max |
|---|---|
| g^{νγ}, Ω^{νγ}, ∂g^{νγ}, ∂Ω^{νγ} | 5e−16 … 4e−14 (unchanged) |
| the order-q⁰ label | 3e−16 … 4e−15 (unchanged; it is −Σ_ν Ω^ν) |
| Re[Ξ^{νγ}], Im[Ξ^{νγ}] | 2e−2 … 2.0 |
| T^{νγ} | 5e−2 … 4.8 |
| Re[𝒯^{νγ}], Im[𝒯^{νγ}] | 0.19 … 31 |
| unit-weight and w1-weighted triple sums | 0.29 … 35 |
| the order-q¹ label | 0.12 … 1.0 |
| control: Σ_{ν∈occ} g^ν / Σ_{γ∉occ} g^γ | ≤ 3e−14 / 0.11 … 330 |

- **Occupied-band quantities.** The band sums of g^{νγ}, Ω^{νγ} and their derivatives are occupied-band
  quantities, by the sum rules (I7, I10): Σ_{γ∉occ} g^{νγ} = −g^ν − Σ_{ν′∈occ, ν′≠ν} g^{νν′}.
- **Individual unoccupied bands.** The third-order two-state invariants (Ξ, 𝒯, T^{νγ}) and the triples depend on
  the individual unoccupied bands even after the band sum. So does the order-q¹ label: through these, and through
  its energy factors.
- **Next.** Which of its terms carry the unoccupied dependence is settled after the fit (Task J), term by term.

## 6. T4: intrinsic versus extrinsic

### 6.0 Status of each T4 item (audit of 2026-10-28)

| Item | Before the audit | Now | Script → output | Commit |
|---|---|---|---|---|
| (a) Jacobian sanity check, n = 2 and 3, 3D | done | done | `t4_intrinsic.py` → `results/t4_intrinsic.json` (`jacobian`) | f2b76c7 |
| (b) controls: Γ^{αβ} and the cyclic part of Im[𝒯^{αβ}] in L1; T^α in L2 for n = 2, not for n ≥ 3 | partial: 3D n = 2 not run | done; 3D n = 2 against L1 only (L2, L3 not defined there, see 6.1) | `t4_intrinsic.py` → `results/t4_intrinsic.json` (`report`); `t4_complete.py` → `results/t4_complete.json` (`n2_3d_targets`) | f2b76c7; the commit adding this section |
| (c1) targets T^{αβ}, Re[𝒯], Im[𝒯] cyclic and non-cyclic, Re[Ξ], Im[Ξ], Re[𝒦], Im[𝒦], against L1–L3 | partial: 3D n = 2 not run | done | same as (b) | f2b76c7; the commit adding this section |
| (c2) the totally antisymmetric part A of Re[𝒯] and the rest of Re[𝒯], as separate targets | done (2D n = 2–5, 3D n = 3–5) | done; 3D n = 2: both identically zero | `t4_intrinsic.py antisym` → `results/t4_antisym.json`; `t4_complete.py` | bec985d; the commit adding this section |
| (c3) labels, orders q⁰ and q¹, per (ν, γ) summand and band-summed, against L1–L3, n = 2–5, 2D and 3D | partial: data pooled (n = 4 with 5, 2D with 3D), only L1 and L2, n = 2 only in 2D | done, every (n, d) separately, L1–L3; 3D n = 2 against L1 only | `t4_complete.py` → `results/t4_complete.json` (`labels`) | the commit adding this section |

No run failed. Two coding errors were found and fixed while the scripts were written, before any result was recorded
(an empty band sum returned a scalar; a band-summed array lost its leading axis). The only item that cannot be done as
specified is L2 and L3 for 3D n = 2, for the mathematical reason in 6.1; the specification already says to use 2D
models for n = 2.

### 6.1 3D n = 2
For two bands in 3D the single-state metric g^α has rank ≤ 2 (CP¹ is two-dimensional), so (g^α)^{-1} does not exist:
the median condition number of g^α is 3.9e16–5.3e16 on the seeded models. L2 and L3 are therefore not defined. Against
L1 ([T4c] = `t4_complete.py` → `results/t4_complete.json`, `n2_3d_targets`):
- controls: Γ^{αβ} in L1 (residual 1.1e−15); the cyclic part of Im[𝒯] is identically 0; T^α is not in L1 (residual 1.0),
  as in 2D, where it needs L2;
- targets: Re[Ξ^{αβ}] in L1 (1.2e−15); Im[Ξ^{αβ}] and T^{αβ} not in L1 (0.54, 1.0); Re[𝒯], Im[𝒯] (both parts), 𝒦, A and the
  rest of Re[𝒯] identically 0;
- labels: see 6.6.


### 6.2 Libraries, controls and targets (2D n = 2–5, 3D n = 3–5)

**Definition (yours, conventions v10).** A quantity is intrinsic if an explicit covariant construction gives it
from g^{αβ}, Ω^{αβ} of all pairs and their derivatives. Tested as a linear span with constant coefficients at third
order (letters a, i, j, every placement) [T4]:
- **L1:** ∂g and ∂Ω of (α, β), of α, of β, and Σ_{λ≠α,β} of ∂g, ∂Ω of (α, λ), (β, λ) and λ.
- **L2:** L1 plus X_{pb}(g^κ)^{-1 bc}Y_{c,qr}, with:
  - X ∈ {g^{αβ}, Ω^{αβ}, g^α, Ω^α, g^β, Ω^β}, contracted in either slot;
  - κ ∈ {α, β};
  - Y ∈ {Γ^{αβ}, Γ̃^{αβ}, Γ^α, Γ̃^α, Γ^β, Γ̃^β}, contracted in any slot.

  That is 2,592 contraction columns before rank.
- **L3:** L2 plus T^κ and Im[Q^κ_{x,yz}], κ ∈ {α, β}. By conventions Section 2, Im[Q_{a,ij}] = −½(Ω_abΓ^b_ij +
  Σ_{a′}Ω̃_{aa′}K^{a′}_ij), so L3 contains the Σ_{a′}Ω̃K contractions of α and β.
- **Rows.** Only points where g^α and g^β both have condition number < 1e4. For n = 2, only 2D models: there g^α is
  singular in 3D. At most 300 random (model, pair, letter assignment) blocks per data set. Grids 2D N = 6, 3D N = 4.

**Controls** (all pass): residual of the least-squares fit on the library named.

| Control | 2D n = 2 | 2D n = 3, 4, 5 | 3D n = 3, 4, 5 |
|---|---|---|---|
| Γ^{αβ} in L1 | 5e−16 | ≤ 2.3e−15 | ≤ 1.9e−15 |
| cyclic part of Im[𝒯^{αβ}] in L1 | identically 0 | identically 0 | ≤ 1.9e−13 |
| T^α in L2 | **5.8e−15 (in)** | 0.20, 0.37, 0.57 (**not in**) | 0.06, 0.35, 0.39 (**not in**) |

**Targets**: residual on L1 / L2 / L3. For n ≥ 3, each target is one real function outside every library.

| Target | 2D n = 2 | 2D n = 3 / 4 / 5 (L3) | 3D n = 3 / 4 / 5 (L3) |
|---|---|---|---|
| T^{αβ} | 1.0 / 5.8e−15 / 7.2e−15: **intrinsic** (L2) | 0.11 / 0.25 / 0.36 | 0.03 / 0.22 / 0.24 |
| Re[𝒯^{αβ}] | identically 0 | 0.68 / 0.55 / 0.55 | 0.62 / 0.55 / 0.75 |
| Im[𝒯^{αβ}], cyclic part | identically 0 | identically 0 | ≤ 1.9e−13 in L1: **intrinsic** |
| Im[𝒯^{αβ}], non-cyclic part | identically 0 | 0.68 / 0.75 / 0.73 | 0.68 / 0.73 / 0.89 |
| Re[Ξ^{αβ}] | 6.7e−16 in L1: **intrinsic** | 0.010 / 0.035 / 0.0072 | 0.0037 / 0.046 / 0.029 |
| Im[Ξ^{αβ}] | 4.4e−15 in L2: **intrinsic** | 0.056 / 0.12 / 0.11 | 0.0062 / 0.14 / 0.12 |
| Re[𝒦^{αβ}], Im[𝒦^{αβ}] | identically 0 | 0.58 … 0.72 | 0.56 … 0.85 |

- **Your provisional classification (conventions v10) is confirmed**, for n = 2–5 in 2D and 3D:
  - Γ^{αβ}, Γ̃^{αβ} and the cyclic part of Im[𝒯] are intrinsic.
  - For n ≥ 3, T^{αβ}, Re[𝒯], the non-cyclic part of Im[𝒯], Ξ and 𝒦 are not intrinsic, not even with the inverse-metric
    contractions of L2.
  - For n = 2, all of C^{αβ} is intrinsic. Re[Ξ] lies in L1. Im[Ξ] and T^{αβ} need L2, through the two-band formula
    for T^α.
- **L3 does not help.** Adding the single-state extrinsic content of α and β (T^κ, Σ_{a′}Ω̃K) lowers the residuals
  only slightly and never to roundoff. So the two-state extrinsic content does not reduce to single-state extrinsic
  content.
- **Re[Ξ^{αβ}]** is the closest to intrinsic (residual 0.4–5%). Its extrinsic part is the symmetric torsion term
  −½Re[𝒯^{αβ}_{i,ja} + 𝒯^{αβ}_{j,ia}] of I5.

### 6.3 Labels: complete run, every (n, d), against L1, L2, L3

[T4c] `t4_complete.py` → `results/t4_complete.json` (`labels`). Columns: those of the T3 library (`results/t3_span.json`),
classified as
- **intrinsic L1:** energy factors × forms g, Ω, ∂g, ∂Ω, Re[Q] (= Γ) of any pair or band (third-band sums included), and
  energy factors alone;
- **L2:** L1 + the L2 contractions of the pair (ν, γ) (unit energy factor);
- **L3:** L2 + the single-state extrinsic columns Im[Q^κ] (κ = ν, γ, or a summed μ, with their energy factors; for band
  sums also Σ_{ν∈occ} Im[Q^ν]); with L2, Im[Q] = T + ½Γ̃ spans T^κ and the Σ_{a′}Ω̃K contractions;
- **extrinsic, all:** every other invariant column (Ξ, 𝒯, T^{νγ}, triples; H-inserted words excluded);
- **extrinsic, decomposed:** only Re[𝒯], Im[𝒯] and T of two-state pairs, and the triples (w1 and w2 weights), i.e. no Ξ
  and no Im[Q].

Band-summed = oriented library, every M5 occupation pattern. Points where every g^band has condition number < 1e4
(for 3D n = 2: L1 only, every point; "n/d" = not defined). Grids 2D N = 5, 3D N = 3.

| Data set | Label | Residual on L1 / L2 / L3 | New functions beyond the largest library | ∩ intrinsic (L2) with all extrinsic | ∩ intrinsic (L2) with decomposed extrinsic | Residual on intrinsic + decomposed extrinsic |
|---|---|---|---|---|---|---|
| 2D n = 2 | q⁰ per (ν, γ) | 2.2e−16 / 2.2e−16 / 2.2e−16 | 0 | 0 | 0 | 2.2e−16 |
| 2D n = 2 | q⁰ band-summed | 3.1e−16 / 3.1e−16 / 3.1e−16 | 0 | 0 | 0 | 3.1e−16 |
| 2D n = 2 | q¹ per (ν, γ) | 1.3e−15 / 1.1e−14 / 9.5e−15 | 0 | 4 | 1 | 1.3e−14 |
| 2D n = 2 | q¹ band-summed | 6.3e−16 / 9.4e−15 / 1.2e−14 | 0 | 4 | 1 | 1.5e−14 |
| 2D n = 3 | q⁰ per (ν, γ) | 5.9e−16 / 5.9e−16 / 5.9e−16 | 0 | 0 | 0 | 5.9e−16 |
| 2D n = 3 | q⁰ band-summed | 5.1e−16 / 5.1e−16 / 5.1e−16 | 0 | 0 | 0 | 5.1e−16 |
| 2D n = 3 | q¹ per (ν, γ) | 7.6e−3 / 5.8e−3 / 5.8e−3 | 1 | 15 | 0 | 5.3e−15 |
| 2D n = 3 | q¹ band-summed | 5.3e−3 / 3.1e−3 / 3.1e−3 | 1 | 12 | 0 | 3.1e−15 |
| 2D n = 4 | q⁰ per (ν, γ) | 1.5e−15 / 1.5e−15 / 1.5e−15 | 0 | 0 | 0 | 1.5e−15 |
| 2D n = 4 | q⁰ band-summed | 1.2e−15 / 1.2e−15 / 1.2e−15 | 0 | 0 | 0 | 1.2e−15 |
| 2D n = 4 | q¹ per (ν, γ) | 5.5e−2 / 4.2e−2 / 4.2e−2 | 1 | 16 | 0 | 5.5e−15 |
| 2D n = 4 | q¹ band-summed | 4.2e−2 / 2.7e−2 / 2.7e−2 | 1 | 12 | 0 | 5.8e−15 |
| 2D n = 5 | q⁰ per (ν, γ) | 1.4e−15 / 1.4e−15 / 1.4e−15 | 0 | 0 | 0 | 1.4e−15 |
| 2D n = 5 | q⁰ band-summed | 1.2e−15 / 1.2e−15 / 1.2e−15 | 0 | 0 | 0 | 1.2e−15 |
| 2D n = 5 | q¹ per (ν, γ) | 7.8e−2 / 5.9e−2 / 5.9e−2 | 1 | 16 | 0 | 6.9e−15 |
| 2D n = 5 | q¹ band-summed | 5.7e−2 / 3.6e−2 / 3.6e−2 | 1 | 12 | 0 | 4.0e−15 |
| 3D n = 2 | q⁰ per (ν, γ) | 5.0e−16 / n/d / n/d | 0 | 0 | 0 | 5.0e−16 |
| 3D n = 2 | q⁰ band-summed | 4.5e−16 / n/d / n/d | 0 | 0 | 0 | 4.5e−16 |
| 3D n = 2 | q¹ per (ν, γ) | 2.9e−15 / n/d / n/d | 0 | 3 | 0 | 2.2e−15 |
| 3D n = 2 | q¹ band-summed | 1.5e−15 / n/d / n/d | 0 | 3 | 0 | 1.2e−15 |
| 3D n = 3 | q⁰ per (ν, γ) | 1.3e−15 / 1.3e−15 / 1.3e−15 | 0 | 0 | 0 | 1.3e−15 |
| 3D n = 3 | q⁰ band-summed | 1.3e−15 / 1.3e−15 / 1.3e−15 | 0 | 0 | 0 | 1.3e−15 |
| 3D n = 3 | q¹ per (ν, γ) | 8.9e−2 / 7.3e−2 / 7.3e−2 | 1 | 15 | 0 | 6.0e−15 |
| 3D n = 3 | q¹ band-summed | 7.7e−2 / 5.7e−2 / 5.7e−2 | 1 | 12 | 0 | 6.5e−15 |
| 3D n = 4 | q⁰ per (ν, γ) | 1.2e−15 / 1.2e−15 / 1.2e−15 | 0 | 0 | 0 | 1.2e−15 |
| 3D n = 4 | q⁰ band-summed | 7.9e−16 / 7.9e−16 / 7.9e−16 | 0 | 0 | 0 | 7.9e−16 |
| 3D n = 4 | q¹ per (ν, γ) | 3.0e−2 / 2.5e−2 / 2.5e−2 | 1 | 16 | 0 | 5.1e−15 |
| 3D n = 4 | q¹ band-summed | 2.7e−2 / 1.9e−2 / 1.9e−2 | 1 | 12 | 0 | 2.5e−15 |
| 3D n = 5 | q⁰ per (ν, γ) | 2.5e−15 / 2.5e−15 / 2.5e−15 | 0 | 0 | 0 | 2.5e−15 |
| 3D n = 5 | q⁰ band-summed | 2.1e−15 / 2.1e−15 / 2.1e−15 | 0 | 0 | 0 | 2.1e−15 |
| 3D n = 5 | q¹ per (ν, γ) | 7.7e−2 / 7.0e−2 / 7.0e−2 | 1 | 16 | 0 | 3.9e−15 |
| 3D n = 5 | q¹ band-summed | 6.8e−2 / 5.7e−2 / 5.7e−2 | 1 | 12 | 0 | 3.5e−15 |

- **Order q⁰ is intrinsic** for every n and dimension, per summand and band-summed.
- **Order q¹ is intrinsic for n = 2** (L1 alone, 2D and 3D) and **not intrinsic for n ≥ 3**, per summand and band-summed,
  in 2D and 3D: exactly 1 real function beyond L3 in every data set. L3 lowers the residual nowhere below L2, so the
  single-state extrinsic content (T^ν, T^γ, Σ_{a′}Ω̃K) does not supply it.
- **The split into an intrinsic and an extrinsic part is canonical in the decomposed basis.** For n ≥ 3 the intrinsic span
  meets the decomposed extrinsic columns only in 0 (every data set), and intrinsic + decomposed extrinsic reproduces every
  label to ≤ 6.9e−15. With the composite columns (Ξ, Im[Q]) the spans meet in 12–16 dimensions (I5, I12 put intrinsic
  pieces inside them), so the split is canonical only after decomposing. For n = 2 (2D) the decomposed extrinsic set
  meets the intrinsic span in 1 dimension: T^{αβ} is intrinsic there (L2).
- The pair-resolved order-q¹ rows use the decomposed extrinsic set with w1 and w2 weights; together they contain the
  unit-weight third-band sum of Im[triple], the one independent real function that energy-weighted three-state terms
  alone do not supply (Phase 3b report, Section 1.2).
- The first, pooled run (`t4_intrinsic.py` → `results/t4_intrinsic.json`, `labels`; n = 4 with 5, 2D with 3D, L1 and L2
  only) agrees with this table and is superseded by it.

### 6.4 Jacobian sanity check

Item (a), `t4_intrinsic.py` → `results/t4_intrinsic.json` (`jacobian`), commit f2b76c7. One random point, 3D; θ = the Hermitian Taylor coefficients of H to order 3; fourth-order
central differences in θ, step 1e−3; intrinsic data = g^{αβ}, Ω^{αβ} of all pairs with first and second
derivatives.

| | parameters | rank of the intrinsic data | rank with T^{αβ} / 𝒯^{αβ} / Ξ^{αβ} added | singular-value gap |
|---|---|---|---|---|
| 3D n = 2 (seeded) | 80 | 37 | 37 / 37 / 37 | 4.3e−2 → 6e−14 |
| 3D n = 3 (PHU_M9) | 180 | 112 | 112 / 112 / 112 | 3.9e−3 → 1.9e−13 |

This reproduces the Project-chat statement: the intrinsic data of all pairs, with derivatives, locally determine
T^{αβ}, 𝒯^{αβ} and Ξ^{αβ}. Yet the linear covariant constructions L1–L3 do not reach them. So pointwise
determination is not the criterion, as your definition says.


### 6.5 The totally antisymmetric part of Re[𝒯^{αβ}] (your request, 2026-10-28)

Define A^{αβ}_{aij} = (1/6) Σ over the six orderings (x, y, z) of (a, i, j), with signs, of Re[𝒯^{αβ}_{x,yz}]. In the
code it is the real part of `Torsion_A_ab` (`multistate_invariants.py`) and the library column `AReTorsion`
(`band_library.py`). The rest of Re[𝒯] is `ReTorsionRest`.
- **T2 confirmation** ([T2], `antisymmetric_ReTorsion`; 3D n = 3, 4, 5):
  - A adds exactly 1 real function beyond span (c), with or without the rest of Re[𝒯] in the span.
  - The rest of Re[𝒯] adds 0 beyond (c), and Re[𝒯] adds 0 once A is in the span.
  - So **the extra 3D direction of Re[𝒯^{αβ}] is exactly A^{αβ}**.
  - In 2D, A vanishes identically, as any totally antisymmetric 3-index tensor in two dimensions does.
- **T4 classification** (`t4_intrinsic.py antisym` → `results/t4_antisym.json`, commit bec985d; same libraries, blocks
  and seed as 6.2; 3D n = 2 in 6.1):
  - A is **not intrinsic**: residual on L1 / L2 / L3 = 0.997 / 0.51 / 0.51 (n = 3), 0.998 / 0.62 / 0.62 (n = 4),
    0.999 / 0.67 / 0.67 (n = 5), 3D.
  - The rest of Re[𝒯] is also not intrinsic, in 2D and 3D (residual on L3 0.55–0.75).
- **In the labels:** A cannot enter any order-q¹ label, pair-resolved or band-summed. The order-q¹ label is symmetric
  in ij, and a totally antisymmetric tensor vanishes under ij symmetrization. Its library columns are ≤ 3.5e−18 after
  symmetrization (Phase 3b report, Section 1.2).

## 7. Methods and deviations
- **Rank tests** (`rank_tools.py`): RMS-scaled columns; rank = singular values above 1e−10 × the largest.
  Columns with RMS below 1e−12 × the largest column RMS of the test count as identically zero. That zero test was
  added after the first T2 run, where the identically zero torsion of n = 2 otherwise showed up as rank 2–3.
- **New modules (for the collaborator's review):** `geometry/multistate_invariants.py`, `geometry/band_library.py`,
  `observables/interband_kernel.py` (raw label, no geometry import), `tests/test_phu_interband.py`.
- **No existing file was edited**, apart from the conventions sheet copy (v10, commit ba76387).
- **Tasks G–K:** see `docs/results/phu_phase3b.md`.
- **Conventions v11 (2026-10-28):** building-block rule. The second trace of C^{γν} is not named and is never a building
  block. The term it would describe is written as the unit-weight third-band sum of Im[triple], a combination of
  three-state invariants, so every (ν, γ) order-q¹ summand is expressible in invariants (classification corrected
  2026-10-28).
