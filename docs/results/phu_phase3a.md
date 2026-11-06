# Phase 3a results: the multi-state geometry layer and a label-free identity catalogue

## Conventions v14 note (2026-11-05)

Two-state scope: the projector traces define Q^{αβ} and C^{αβ} for every pair, α = β included. The rank-one form −A^{βα}A^{αβ}, the covariant forms −A^{βα}∇A^{αβ}, band exchange and −Tr[e^{βα}e^{αβ}] hold only for α ≠ β (conventions Section 3); read that restriction into every such statement here.

The checks here (for example B.3.2) were run on pairs of distinct bands. In this file Λ_{a,ijk} (comma; code `Lambda`) means Re[Q_{a,ijk}] and Λ̃_{a,ijk} (code `Lambda_tilde`) means −2Im[Q_{a,ijk}]. Both names are retired in v14. The translation is Re[Q_{a,ijk}] = Λ_aijk + ¾(∂_(i ∂_j g_k)a − ∂_a ∂_(i g_jk)) and −2Im[Q_{a,ijk}] = −2(2∂_(a T_ijk) − ∂_a T_ijk + ¼∂_(i ∂_j Ω_k)a − 3g_(ij Ω_k)a), where Λ_aijk = Re[Q_(a,ijk)] is the kurtosis tensor (no comma).

Every number in this file is unchanged (`docs/results/phu_conventions_v14_migration.md`). The text below is left as written.

*Branch `feature/phu-phase3`, 2026-10-26. Exploratory work in the user's lane, not a ticket.
macOS 15.2 (arm64), Python 3.12.7, NumPy 2.5.4, mpmath 1.3.0. Code written with Claude Code (Opus 5.5) under the
user's direction; disclose as AI-tool use per the course rules. Notation follows `docs/notes/CONVENTIONS.md` v4
and Appendix N of the Phase 3 specification.*

**Blind rule.** The manuscript's multiband conductivity result (Eq. (24), including its q-linear part), the user's
hand expansions of the multiband correlator, Kozii et al., PRL 126, 156602 (2021), Supplemental Material
Section I.C, and manuscript Eqs. (13), (15), (18) were not looked at, reconstructed or used. Phase 3a uses no
labels at all.

**Sources.** Scripts are in `studies/phu/multistate/`; every number names script → output file. Abbreviations
used only in this list: [J] `jets_checks.py` → `results/jets_checks.json`; [I] `identities.py` →
`results/identities.json`; [S] `band_sums.py` → `results/band_sums.json`; [W] `words_rank.py` →
`results/words_rank_<order>.json` (every relation rendered by `summarize.py` → `results/relations.md`);
[N] `named_basis.py` → `results/named_basis.json`; [K] `classify.py` → `results/classify_<order>.json`;
[E] `three_point.py` → `results/three_point.json`; [X] `structure_identity.py` → `results/structure_identity.json`.

**Words used below.**
- A *word* is a trace Tr[∂^{I_1}P^{α_1} ∂^{I_2}P^{α_2} ⋯ ∂^{I_m}P^{α_m}] of band projectors and their momentum derivatives.
  Its *order* is the total number of derivatives.
- A word or form is *single-state*, *two-state*, *three-state* or *four-state* by the number of distinct band
  labels it carries.
- The *triple* is Tr[e^{αβ}_a e^{βλ}_i e^{λα}_k] = A^{αβ}_a A^{βλ}_i A^{λα}_k (code name `triple`; no physical name is given here).
- A *band sum* is always written out with its exclusions, Σ_{μ≠ν,γ} or Σ_{μ∉{ν,γ}}.
- *Relative error* is ‖LHS − RHS‖/max(‖LHS‖, ‖RHS‖) over all grid points, components and band choices of a model,
  maximum over models.

## 1. Headline

- **Exact jets of every band** to fourth order agree with 80-digit finite differences to ≤ 1.2e−15 relative,
  and satisfy P^αP^β = δ^{αβ}P^α, Σ_α ∂^IP^α = 0 and Σ_α ∂^I(ε^αP^α) = ∂^IH to ≤ 1.4e−14 (Section 2).
- **All Background identities B.3.1–B.3.7 hold** on 2D and 3D models with n = 3 and n = 4, worst 2.9e−14
  (Section 4). Every implemented object is gauge invariant to ≤ 3.1e−15 under random eigenvector phases. A lone
  interband connection A^{αβ}_i changes by O(1), as it should (Section 3).
- **Band sums (C2).**
  - Unit weight, one band summed: reduces, for every index placement, to the second word of C^{αβ}:
    Σ_{λ≠α,β} A^{βα}_x A^{αλ}_y A^{λβ}_z = i (C^{αβ}_{x,yz} − Tr[P^β ∂_xP^α ∂_y∂_zP^β]).
  - Energy weight: does **not** reduce to energy factors times two-state forms of the pair. It needs exactly one
    velocity insertion (the B.3.6 form), for n = 3, 4, 5, in 2D and 3D.
  - Two bands summed (with the third band's projector fixed), and the occupied/unoccupied sums (with P_occ
    fixed): **do not reduce**. They change by O(1) when the other bands are changed.
- **The word map through three derivatives (Task D), new independent real functions per band content:**

  | Order | single-state (one band) | two-state (beyond single) | three-state (beyond two) | four-state |
  |---|---|---|---|---|
  | 1 | 0 | 0 | 0 | 0 |
  | 2 | 2 | 4 | 0 | 0 |
  | 3 | 12 | 18 | 12 | 0 |

  - Every four-state word through three derivatives vanishes identically.
  - The three-state content at order 3 is exactly the triple: 6 complex functions, one orientation times six
    index placements.
  - Counts include band sums over the other bands (Section 6).
- **Named basis.**
  - The named forms of conventions Section 3, with single-state forms of each band and band sums over a third
    band, span every word group through three derivatives.
  - ∂Q^{αβ} is redundant: it lies in the span of C^{αβ}, C^{βα} and single-state forms.
  - The band-summed triple (= i × the second word of C^{αβ}, B.3.5) is independent of C^{αβ}. So the two words
    of C^{αβ} are separately independent two-state objects.
- **Every exact relation is elementary**, with the exceptions listed in Section 6.4. Elementary means it follows from
  P^αP^β = δ^{αβ}P^α with its derivatives, rank one, completeness and, in 2D, the vanishing of three-index
  antisymmetrization. The exceptions are band-sum identities of the B.3.5 type, which need intermediate words
  with more than four factors.
- **Three-point invariant (Task E).**
  - Orders zero to two vanish (≤ 1.4e−14 relative to order three).
  - Every third-order coefficient is an exact sum of two triples. For example,
    Tr[∂_a∂_bP^α ∂_iP^β P^λ] = i (A^{αβ}_a A^{βλ}_i A^{λα}_b + A^{αβ}_b A^{βλ}_i A^{λα}_a).
  - The two-state invariant gives Q^{αβ} at order two, and C^{αβ}, C^{βα} plus band-summed triples at order three.
  - Fourth order: 222 new real three-state functions; the expansion reaches 66. Products of two-state forms,
    ∂(triple) and second-derivative triples span all but 2 of those directions (Section 7.3).

## 2. Task A: per-band exact jets

**Models** (`make_models.py`, committed in 5be62ea and 20c054f before anything was evaluated on them):
- Random Fourier Hamiltonians with harmonics (1,0), (0,1), (1,±1), (2,0), (0,2) and the 3D analogues
  (`studies/phu/common/multiband_model.py`).
- Onsite levels spaced by 1.5–3.0 (normal) or 0.6–2.0 (small gap).
- Seeds are redrawn until every adjacent gap min_k (ε^{α+1} − ε^α) clears the threshold on the gap grid
  (2D N = 64, 3D N = 24).

| Set | Models | d | n | Minimum adjacent gap |
|---|---|---|---|---|
| Development | PHU_M1–M3, M4 | 2 | 3 | 0.659, 1.049, 0.840; 0.088 (small gap) |
| Development | PHU_M5–M7, M8 | 2 | 4 | 1.538, 1.220, 0.596; 0.085 (small gap) |
| Development | PHU_M9, M10, M11 | 3 | 3 | 0.611, 1.279; 0.068 (small gap) |
| Development | PHU_M12, M13, M14 | 3 | 4 | 0.712, 1.088; 0.045 (small gap) |
| Development, Task D/E only | PHU_F1, F2 / F3, F4 | 2 / 3 | 5 | 1.164, 1.592 / 0.452, 1.142 |
| Fresh held-out (not evaluated) | PHU_H1–H10 | 2, 3 | 3, 4 | includes four small-gap models |
| Two-band (write-up only) | PHU_T1–T4 | 2 | 2 | 0.704, 1.496, 0.875; 0.094 |

The two small-gap 2D models carry lattice Chern numbers (0, −1, +1) and (0, 0, −1, +1) for bands 1, 2, 3(, 4).
Every other 2D model is trivial in every band (`development.json`, `characterization.chern`).

**Method** (`src/qgeom/geometry/multiband_jets.py`). The Phase 0 recursion is applied to every band in one
eigenbasis; it differentiates P² = P and [H, P] = 0. Energy jets come from ∂^I Tr[HP^α]. Every band must be
isolated from all others at every point, or the code raises.

**Checks** ([J]; maximum over the 14 development models and all bands, derivative orders 1 to 4):

| Check | Result |
|---|---|
| ∂^I(P^αP^β) − δ^{αβ}∂^IP^α, relative to max \|∂^IP\| | ≤ 2.9e−15 |
| Σ_α ∂^IP^α (I nonempty), relative | ≤ 2.2e−15 |
| Σ_α ∂^I(ε^αP^α) − ∂^IH, relative | ≤ 1.4e−14 |
| 80-digit central differences (mpmath, step 1e−12), 3 random points per model, every multi-index to order 4, relative | ≤ 1.2e−15 |
| FFT derivatives of P^α, 2D N = 64 / 128 / 256 (order 1 … 4) | wide gap (PHU_M5, gap 1.54): 2e−11 … 3e−8 at N = 64; ≤ 9e−8 at N = 256 |
| | moderate gap (PHU_M1, 0.66): 8e−5 … 3e−2 at N = 64; 1e−13 … 1e−8 at N = 256 |
| | small gap (PHU_M4, 0.088): 2e−3 … 3e−1 at N = 256 |
| FFT, 3D N = 16 / 24 / 32 (orders 1, 2) | PHU_M13 (gap 1.09): 6e−4, 3e−3 at N = 32; small gaps O(1) |

The FFT path converges exponentially with N until roundoff, which grows like N^p for a p-th derivative. On small
gaps it is limited by grid resolution: P^α varies on a momentum scale ~ gap/velocity. This is the same limitation
as in Phase 0, and the reason exact jets are the primary method. The mpmath check is resolution-free and confirms
the exact jets on every model, small gaps included.

## 3. Task B: named multi-state forms

`src/qgeom/geometry/multistate_forms.py` implements, from projector traces:
- e^{αβ}_i = iP^α ∂_iP^β P^β;
- Q^{αβ}_ij, g^{αβ}_ij, and Ω^{αβ}_ij with the commutator;
- C^{αβ}_{a,ij}, and 𝒯^{αβ}_{a,ij} = C^{αβ}_{a,ij} − C^{αβ}_{a,ji};
- the triple and the Wilson loop W^{αβ}_ij[k, q];
- closed cycles A^{b_0 b_1}_{i_0} ⋯ A^{b_{m−1} b_0}_{i_{m−1}};
- the energy-weighted sum Σ_{μ≠ν,γ} (ε^μ − ε^ν) A^{γν}_i A^{νμ}_j A^{μγ}_h in its cycle and trace forms (B.3.6);
- single-state forms of each band, through the existing `hermitian_forms`.

Every form is a list of trace terms, so momentum derivatives such as ∂_hQ^{αβ}_ij are exact by the Leibniz rule.
A^{αβ} alone is private to the module; only closed cycles are exposed.

**Gauge invariance** ([I], `gauge`; independent random phase per eigenvector and point; each object compared over
all components and band choices):

| Object | Max relative change |
|---|---|
| Q^{αβ}, g^{αβ}, Ω^{αβ}, C^{αβ}, ∂Q^{αβ}, e^{αβ} | ≤ 8.5e−16 |
| 𝒯^{αβ} (on the scale of C^{αβ}; it vanishes identically for n = 2) | ≤ 1.5e−16 |
| triple, 2-cycles, 3-cycles, energy-weighted triple sum | ≤ 1.2e−15 |
| single-state g, Ω, Γ, T, Λ of every band | ≤ 3.1e−15 |
| control: a single A^{αβ}_i | 1.3–1.5 |

## 4. Task C: the Background identities

Worst relative error per identity over all development models ([I], `summary`):

| Identity | 2D n = 3 | 2D n = 4 | 3D n = 3 | 3D n = 4 |
|---|---|---|---|---|
| B.3.1 P^α ∂_iP^λ P^β = 0 (λ ∉ {α, β}), relative to max \|∂P\| | 6.0e−16 | 7.2e−16 | 5.7e−16 | 6.8e−16 |
| B.3.1 P^α ∂_iP^α P^β = −P^α ∂_iP^β P^β | 3.1e−16 | 4.5e−16 | 3.1e−16 | 4.7e−16 |
| B.3.1 P^α ∂_iH P^β = δ^{αβ} ∂_iε^α P^α + (ε^β − ε^α) P^α ∂_iP^β P^β | 6.5e−16 | 8.5e−16 | 6.5e−16 | 8.2e−16 |
| B.3.2 e^{αβ}_a = \|α⟩A^{αβ}_a⟨β\| | 7.5e−16 | 9.3e−16 | 7.5e−16 | 9.1e−16 |
| B.3.2 Q^{αβ}_ij = −A^{βα}_i A^{αβ}_j | 1.3e−15 | 1.4e−15 | 1.1e−15 | 1.3e−15 |
| B.3.3 modulus of the triple (40 random index sets per band triple) | 7.2e−15 | 4.8e−15 | 4.5e−15 | 4.9e−15 |
| B.3.4 three-point leading term | 2.0e−15 | 3.0e−15 | 3.9e−15 | 1.7e−15 |
| triple = A^{αβ}_a A^{βλ}_i A^{λα}_k (conventions Section 3) | 3.0e−15 | 3.4e−15 | 3.8e−15 | 3.5e−15 |
| B.3.5 unit-weight band sum | 1.2e−14 | 2.9e−14 | 2.0e−14 | 6.7e−15 |
| B.3.5 its ij-antisymmetric part = 𝒯^{αβ}_{a,ij} | 1.2e−14 | 4.4e−15 | 1.9e−14 | 3.6e−15 |
| 𝒯 = C_{a,ij} − C_{a,ji} equals the trace definition (on the scale of C) | 3.4e−17 | 3.3e−17 | 4.6e−17 | 4.2e−17 |
| B.3.6 energy-weighted band sum | 2.3e−15 | 2.2e−15 | 2.8e−15 | 2.1e−15 |
| B.3.7 Σ_{β≠α} Q^{βα}_ij = −Q^α_ij | 2.1e−16 | 2.2e−16 | 2.4e−16 | 2.4e−16 |
| B.3.7 connection sum (see below) | 3.1e−16 | 5.3e−16 | 3.1e−16 | 4.1e−16 |

On the two-band models PHU_T1–T4, both the B.3.5 left side and 𝒯^{αβ} vanish identically (≤ 8.7e−17 relative to
C^{αβ}), as they must with no third band.

**B.3.7, connection sum rule.** Mitscherling et al. Eq. (33) is not in the repository, and I did not fetch it.
What is checked is the reduction that follows from Σ_β ∂P^β = 0 and B.3.5 alone:

  Σ_{β≠α} C^{βα}_{a,ij} = −Q^α_{a,ij} − i Σ_{β≠α} Σ_{λ≠α,β} A^{αβ}_a A^{βλ}_i A^{λα}_j,

with Q^α_{a,ij} = Tr[P^α ∂_aP^α ∂_i∂_jP^α]. It holds to ≤ 5.3e−16. The double-sum term vanishes for n = 2
(8.0e−17) and is 3–9% of the left side in norm for n = 3, 4 ([I], `B37_connection_extra_term_norm`). That matches
"the extra term exists only for n ≥ 3". **Please compare this form with their Eq. (33) in the Project chat.**

## 5. Task C2: band-summation tests

Data: development models 3D n = 5, 4, 3 and 2D n = 5, 4, 3 (2D N = 8, 3D N = 5), every ordered choice of the
fixed bands, every component ([S]).

**S1, one band summed, unit weight.** For each of the six placements (x, y, z) of (a, i, j):

  Σ_{λ≠α,β} A^{βα}_x A^{αλ}_y A^{λβ}_z = i Tr[P^β ∂_xP^α ∂_yP^α ∂_zP^β] = i (C^{αβ}_{x,yz} − Tr[P^β ∂_xP^α ∂_y∂_zP^β]),

that is, i times the second term of C^{αβ}_{x,yz}.
- **Reduces**, for every placement, worst residual 1.6e−13 over all data sets.
- Its yz-antisymmetric part is i 𝒯^{αβ}_{x,yz}, since the first term of C^{αβ}_{x,yz} is symmetric in yz.
- A fit to the named two-state forms alone (C^{αβ}, C^{βα}, ∂Q^{αβ}, ∂Q^{βα}, single-state Q^α_{a,ij},
  ∂Q^α_ij) leaves residuals 0.79–0.86. The first word of C^{αβ} is therefore needed separately.

**S2, one band summed, energy weight.**
- Each weight in {ε^μ − ε^ν, ε^γ − ε^μ, ε^γ − ε^ν} splits as (ε^γ − ε^ν) × [S1 sum] plus a multiple of
  R = Σ_{μ≠ν,γ} (ε^μ − ε^ν) A^{x}A^{y}A^{z}.
- R comes in six placements, two orientations ((γ, ν, μ) and (ν, γ, μ)) and Re/Im: 24 real quantities, 12
  independent in 3D and 10 in 2D. The rest are symmetry relations among them, listed in [S].
- **Against (A):** energy factors times two-state forms, i.e. (ε^γ − ε^ν) × (C^{νγ}, C^{γν}, ∂Q, the words of C,
  single-state forms), and v^ν_x, v^γ_x × (Q^{νγ}, Q^{γν}, Q^ν, Q^γ), all placements. Not one combination of
  the R's lies in span(A): dim span(R) ∩ span(A) = 0, on every data set.
- **Against (A + B)**, adding the two-state words with one velocity insertion,
  Tr[P^γ ∂_xP^ν P^ν ∂_yH ∂_zP^γ P^γ] and Tr[P^γ ∂_xP^ν ∂_yH ∂_zP^γ] (and γ ↔ ν), every R lies in the span
  (12 of 12 in 3D, 10 of 10 in 2D).
- **Does not reduce** further than B.3.6. The energy-weighted band sum is a genuinely new two-state object with a
  velocity insertion, and this holds already for n = 3, where the sum has a single term.

**S3, two bands summed:** D_{xyz} = Σ_{β≠α} Σ_{λ≠α,β} A^{αβ}_x A^{βλ}_y A^{λα}_z.
- Invariance test: H′ = ε′P^α + (𝕀 − P^α) M (𝕀 − P^α), with M a random smooth Fourier matrix and ε′ below the rest
  of the spectrum, three draws per band. This keeps P^α[k] exactly; it is recovered to ≤ 4.4e−15.
- Over the six independent real combinations (3D; five in 2D), no combination is invariant.
- The relative change is 1.6–3.3 (minimum over models).
- **Does not reduce** to single-state forms of α.

**S4, occupied and unoccupied sums:** Σ_{ν occ} Σ_{γ unocc} Σ_{μ∈M} A^{νγ}_x A^{γμ}_y A^{μν}_z.
- Variants: n_occ = 1, 2 occupied bands, and M = all bands other than ν, γ; M = unoccupied; M = occupied.
- Invariance test: H′ = P_occ M_1 P_occ + P_unocc M_2 P_unocc. It keeps P_occ[k] (≤ 2.2e−15) and changes the bands
  inside each subspace.
- No invariant combination in any variant (relative changes 1.6–25).
- **Does not reduce** to quantities of P_occ.
- Two variants are empty and are listed as such: n_occ = 1 with M = occupied, and n = 3, n_occ = 2 with M = unoccupied.

## 6. Task D: words and the label-free rank test

### 6.1 Library and method
- **Words** (`src/qgeom/geometry/band_words.py`): m ≤ 4 factors; labels ν, γ, μ, λ; each of the free index
  letters a, i, j used once.
  - Duplicates are removed under cyclic rotation.
  - Each word is paired with its reverse, which is its complex conjugate; Re and Im are kept as real columns.
  - Dropped by rule (B.3.1 and P^αP^β = δ^{αβ}P^α): one-factor words with derivatives, adjacent undifferentiated
    factors, and P^α ∂_iP^λ P^β with λ ∉ {α, β}.
- **Number of word pairs:** 16 at order 1, 124 at order 2, 1,280 at order 3, 7,072 at order 4.
- **Groups.** A group has fixed labels F = (ν), (ν, γ), (ν, γ, μ) or (ν, γ, μ, λ). Its columns:
  - the basis columns already kept for every smaller group, relabeled;
  - its own words;
  - band sums Σ over the bands outside F of words in which the summed label appears at least twice. A label
    that appears once sums linearly and reduces by Σ_α P^α = 𝕀, so those are left out.
- **Rows:** every ordered assignment of distinct bands to F, every component, every grid point, every model.
- **Data sets.** The general set is 3D n = 5 (PHU_F3, F4; 3D N = 5): with n = 5, every group with up to three
  fixed bands has at least two further bands. The special sets are then taken in turn, each among the columns kept
  after the previous ones: 3D n = 4, 3D n = 3, 2D n = 5, 2D n = 4, 2D n = 3.
- **Numerics.**
  - Rows are drawn as at least 400 random (model, assignment, component) blocks.
  - Columns are RMS-scaled; null vectors have scaled singular value < 1e−10.
  - Coefficients are exact fractions, deviation ≤ 1e−12.
  - Every general relation is rechecked on all rows: ≤ 1.9e−13.

### 6.2 Results ([W], tables in `results/relations.md`)

| Order | Group | lower / own / summed columns | identically zero | rank | new beyond lower | general relations | n = 4 only | n = 3 only | 2D only |
|---|---|---|---|---|---|---|---|---|---|
| 2 | ν | 0 / 5 / 12 | 1 | 2 | 2 | 14 | 0 | 0 | 0 |
| 2 | νγ | 4 / 24 / 0 | 0 | 6 | 4 | 22 | 0 | 0 | 0 |
| 2 | νγμ | 12 / 12 / 0 | 12 | 12 | 0 | 0 | 0 | 6 | 0 |
| 2 | νγμλ | 20 / 0 / 0 | 0 | 20 | 0 | 0 | 8 | — | 0 |
| 3 | ν | 0 / 21 / 105 | 44 | 12 | 12 | 70 | 0 | 0 | 1 |
| 3 | νγ | 24 / 170 / 84 | 78 | 42 | 18 | 158 | 0 | 12 | 1 (+1 with n = 3) |
| 3 | νγμ | 90 / 300 / 0 | 72 | 102 | 12 | 216 | 18 | 54 | 1 (+1 with n = 3) |
| 3 | νγμλ | 204 / 144 / 0 | 144 (every own word) | 180 | 0 | 24 | 96 | — | 6 (+2 with n = 4) |

- **Order 1** is empty: every one-derivative word vanishes.
- **Orders 2 and 3, four-state:** every four-state word vanishes identically. Its factors force a band selection
  P^α ∂P^λ P^β = 0 after one insertion of Σ_σ P^σ.
- **The 24 general relations of the four-state group** involve only relabeled lower columns. They are band-sum
  bookkeeping: Σ_{σ∉{ν}} = Σ_{σ∉{ν,γ}} + (σ = γ), and so on.
- **Relations that hold only for n = 3 or n = 4** are the completeness relations of a group with exactly one band
  outside it (or none). For example, at order 2 in the group νγμ with n = 3: Re[Tr[P^γ ∂_a∂_iP^ν]] =
  −½ (Re[Tr[P^ν ∂_a∂_iP^ν]] + Re[Tr[P^γ ∂_a∂_iP^γ]] − Re[Tr[P^μ ∂_a∂_iP^μ]]).
- **The 2D-only relations** vanish by antisymmetrization over three letters. The single-state one is listed in
  `results/relations.md`. It reappears in the larger groups as a lift, because the relabeled lower columns are kept.

### 6.3 The named basis ([N])

Rank of growing sets of named columns on the general data set, against the rank of the full word group. Every
index placement and both band orders are included.

| Order | Group | word rank | single-state forms | + two-state Q / C | + ∂Q^{αβ} | + triple | + band sums of C, ∂Q (or Q) | + band sums of the triple |
|---|---|---|---|---|---|---|---|---|
| 2 | ν | 2 | 2 | — | — | — | 2 | — |
| 2 | νγ | 6 | 4 | 6 | — | — | 6 | — |
| 2 | νγμ | 12 | 6 | 12 | — | — | 12 | — |
| 3 | ν | 12 | 6 | 6 | 6 | 6 | 12 | 12 |
| 3 | νγ | 42 | 12 | 24 | 24 | 24 | 36 | 42 |
| 3 | νγμ | 102 | 18 | 54 | 54 | 66 | 84 | 102 |

Here single-state forms are Q^α_ij at order 2, and Q^α_{a,ij} and ∂_aQ^α_ij at order 3.

**The first map of independent multi-state forms through three derivatives:**
- **Order 2.** Q^α (2 real functions per band) and Q^{αβ} (4 real per pair) span everything. Σ_{β≠α}Q^{βα}
  reduces (B.3.7).
- **Order 3, single band with band sums.**
  - Single-state Q^α_{a,ij} and ∂Q^α give 6.
  - The other 6 are band sums Σ_{μ≠α} of C^{αμ}, C^{μα}. These are exactly the connection-sum extra term of B.3.7,
    which S3 shows is not single-state.
- **Order 3, two-state.**
  - C^{αβ} and C^{βα} give 12 beyond single-state forms. ∂Q^{αβ} adds nothing.
  - Band sums of C over a third band give 12.
  - The band-summed triple gives the last 6.
- **Order 3, three-state.** The triple (one orientation, six placements, Re/Im) gives the 12 new functions. The
  rest are band sums of lower forms.
- **Words not spanned by named forms:** none, once band sums are allowed.
  - Without any band sum, the two-state words have rank 30 but the unsummed named forms only 24 ([N], `unsummed`).
  - The 6 words outside are Tr[P^γ ∂_a∂_i∂_jP^ν], Tr[P^γ ∂_aP^γ ∂_i∂_jP^ν], Tr[P^γ ∂_a∂_iP^γ ∂_jP^ν] and similar.
  - A word with two band labels can hide a sum over all other bands. The second word of C^{αβ} is the prototype (S1).
  - In the three-state group, the unsummed words have rank 84 against 66 for the unsummed named forms.

### 6.4 Classification: which relations are elementary ([K])

**Method.**
- For each group, the full library of words is built in *group semantics*: every word over subsets of F, with
  band sums over the bands outside F.
- Its numerical null space is compared with the span of exact relations generated symbolically
  (`word_algebra.py`, exact fractions):
  - E1, the product rule ∂^I(P^αP^β) = δ^{αβ}∂^IP^α in every context of up to two factors;
  - E2, rank one: Tr[P^α X P^α Y] = Tr[P^α X] Tr[P^α Y] when one factor is a constant;
  - E3/E6, completeness;
  - E4, one band left outside F (only for the n-specific test);
  - E5, three-index antisymmetrization (only for the 2D test).
- Intermediate words with auxiliary summed labels are eliminated by rank arithmetic.
- Every generated relation holds on the data to ≤ 1.3e−15.

| Order | Group | general (3D n = 5) | 3D n = 4 | 3D n = 3 | 2D n = 5 |
|---|---|---|---|---|---|
| 2 | ν, νγ, νγμ | all elementary | all elementary | all elementary | all elementary |
| 3 | ν | all elementary (154) | all (154) | all (156) | all (156) |
| 3 | νγ | 502 of 504 | 505 of 506 | all (497) | all (509) |
| 3 | νγμ | 1348 of 1356 | 1375 of 1377 | all (843) | all (1367) |

**The relations that are not elementary within four factors** are band-sum identities of the B.3.5 type. The two
of the group νγ (general data) are:

  Σ_{μ∉{ν,γ}} Re[Tr[P^γ ∂_aP^μ ∂_iP^μ ∂_jP^ν]] = Re[Tr[P^γ ∂_aP^γ ∂_iP^ν ∂_jP^ν]],

  Σ_{μ∉{ν,γ}} Im[Tr[P^γ ∂_aP^μ ∂_iP^μ ∂_jP^ν]] = ½ Im[Tr[P^γ ∂_aP^γ ∂_i∂_jP^ν] − Tr[P^γ ∂_a∂_iP^γ ∂_jP^ν]
      − Tr[P^γ ∂_iP^γ ∂_a∂_jP^ν] + Tr[P^γ ∂_aP^ν ∂_i∂_jP^ν] − Tr[P^γ ∂_a∂_iP^ν ∂_jP^ν]
      + Tr[P^γ ∂_a∂_jP^ν ∂_iP^ν] − Tr[∂_aP^γ ∂_iP^γ ∂_jP^ν]].

- **Fraction deviation:** ≤ 2e−15.
- **Why they are B.3.5-type.** Written with interband connections, Tr[P^γ ∂_aP^μ ∂_iP^μ ∂_jP^ν] = i A^{γμ}_a A^{μν}_i A^{νγ}_j
  for distinct ν, γ, μ (only ⟨γ|∂_aμ⟩, ⟨∂_iμ|ν⟩ and ⟨∂_jν|γ⟩ survive; checked to 1.7e−15, [X]). So the left side is a unit-weight band sum of the triple, which
  B.3.5 reduces to a two-state word.
- **Why the generator misses them.** The reduction inserts Σ_σ P^σ twice, which needs intermediate words of five
  or six factors.
- **Checks.** They persist on n = 6 and n = 7 diagnostic models (same nullity, same elementary rank), so they are
  not finite-n effects.
- **The eight of the three-state group** (general data):
  - Four are the same band-sum identities with the third band λ outside {ν, γ, μ} summed, e.g.
    Σ_{λ∉{ν,γ,μ}} Re[Tr[P^γ ∂_aP^λ ∂_iP^λ ∂_jP^ν]] = Re[Tr[P^γ ∂_aP^γ ∂_iP^μ ∂_jP^ν]] + Re[Tr[P^γ ∂_aP^γ ∂_iP^ν ∂_jP^ν]].
  - Four are unsummed three-state identities (Re and Im each):
    Tr[P^γ ∂_aP^μ ∂_iP^μ ∂_jP^ν] = −Tr[P^γ ∂_aP^γ ∂_iP^μ ∂_jP^ν] and Tr[P^γ ∂_aP^μ ∂_iP^ν ∂_jP^ν] = Tr[P^γ ∂_aP^γ ∂_iP^μ ∂_jP^ν].
    All three words equal ±i A^{γμ}_a A^{μν}_i A^{νγ}_j, one triple.
  - On 3D n = 4, two remain (the unsummed Re pair); the 1 remaining in the group νγ for n = 4 is the first identity above.
  - Fraction deviations ≤ 7e−14 ([K], `classify_3.json`).
- **Adding E7** (the structure identity below) changes no rank.
- **Verdict:** no relation in the catalogue is new in the sense of the specification. Each is elementary, of B.3.5 or
  B.3.4 type (a triple met in two word forms), a sum rule, a 2D-only identity, or specific to n = 3, 4.
- **2D and n = 3.** In 2D, and for n = 3 where one band is left, they are generated (by E5 and E4 respectively).

**Notable exact identity (elementary, but worth naming).** The two-state Berry curvature is not closed. Its
cyclic derivative is a three-state band sum ([X]):

  ∂_aΩ^{νγ}_ij + ∂_iΩ^{νγ}_ja + ∂_jΩ^{νγ}_ai
    = Σ_{μ≠ν,γ} Σ_{(x,y,z)} sgn[(x,y,z)] Re[A^{νγ}_x A^{γμ}_y A^{μν}_z − A^{γν}_x A^{νμ}_y A^{μγ}_z],

with the inner sum over the six orderings (x, y, z) of (a, i, j) and sgn their sign.
- **Accuracy:** relative error 3.3e−15 on 3D n = 4, 5.
- **Size:** in norm, the left side is 17% of the single component ∂_xΩ^{νγ}_yz. It is far from zero.
- **Word form:** the signed sum over orderings of Tr[∂_aP^γ ∂_iP^ν ∂_jP^γ] equals that of
  Tr[P^ν ∂_aP^γ ∂_iP^γ ∂_jP^ν] − Tr[P^γ ∂_aP^ν ∂_iP^ν ∂_jP^γ] (7.3e−16, [X]).
- **Elementary:** adding this identity to the generator (E7 in `word_algebra.py`) changes no rank in [K], so it
  is already in the elementary span.
- **Interpretation:** it is the two-state analogue of the Bianchi identity, a structure equation of the flag manifold.
- **2D:** it is empty, because a three-index antisymmetrization vanishes there.

## 7. Task E: the three-point invariants ([E])

### 7.1 Vanishing orders
- **Three-state** Tr[P^α[k + x] P^β[k + y] P^λ[k + z]], every split (|I|, |J|, |K|) of orders 0, 1, 2: RMS ≤ 1.4e−14 of
  the order-3 RMS. Every data set (2D, 3D; n = 3, 4, 5), every ordered band triple.
- **Two-state** Tr[P^β[k + x] P^α[k + y] P^β[k + z]]: orders 0 and 1 vanish. Order 2 does not; see 7.2.

### 7.2 Third order: every coefficient as an index expression

Letters: x carries a, b; y carries i, j; z carries k, l. The coefficient of x^I y^J z^K is the word divided by I! J! K!.
Exact fractions; residuals ≤ 8.6e−14 (3D n = 5).

| Split | Word | Expression |
|---|---|---|
| (1,1,1) | Tr[∂_aP^α ∂_iP^β ∂_kP^λ] | i (A^{αβ}_i A^{βλ}_k A^{λα}_a − A^{αβ}_a A^{βλ}_i A^{λα}_k) (B.3.4) |
| (2,1,0) | Tr[∂_a∂_bP^α ∂_iP^β P^λ] | i (A^{αβ}_a A^{βλ}_i A^{λα}_b + A^{αβ}_b A^{βλ}_i A^{λα}_a) |
| (2,0,1) | Tr[∂_a∂_bP^α P^β ∂_kP^λ] | −i (A^{αβ}_a A^{βλ}_k A^{λα}_b + A^{αβ}_b A^{βλ}_k A^{λα}_a) |
| (1,2,0) | Tr[∂_aP^α ∂_i∂_jP^β P^λ] | −i (A^{αβ}_i A^{βλ}_j A^{λα}_a + A^{αβ}_j A^{βλ}_i A^{λα}_a) |
| (0,2,1) | Tr[P^α ∂_i∂_jP^β ∂_kP^λ] | i (A^{αβ}_i A^{βλ}_j A^{λα}_k + A^{αβ}_j A^{βλ}_i A^{λα}_k) |
| (1,0,2) | Tr[∂_aP^α P^β ∂_k∂_lP^λ] | i (A^{αβ}_a A^{βλ}_k A^{λα}_l + A^{αβ}_a A^{βλ}_l A^{λα}_k) |
| (0,1,2) | Tr[P^α ∂_iP^β ∂_k∂_lP^λ] | −i (A^{αβ}_i A^{βλ}_k A^{λα}_l + A^{αβ}_i A^{βλ}_l A^{λα}_k) |
| (3,0,0), (0,3,0), (0,0,3) | | 0 |

- Tr[P^λ ∂_a∂_bP^α ∂_iP^β], mentioned in the specification, is the (2,1,0) entry, by cyclicity.
- At third order, the three-state invariant is spanned by the triples of both orientations. These are the 12 new
  three-state functions of Section 6.3.

**Two-state invariant.**
- **Order 2.** Tr[P^β ∂_iP^α ∂_kP^β] = Q^{αβ}_{ik}, Tr[∂_aP^β ∂_iP^α P^β] = Q^{αβ}_{ai},
  Tr[∂_aP^β P^α ∂_kP^β] = −Q^{αβ}_{ak}, Tr[P^β ∂_i∂_jP^α P^β] = −Q^{αβ}_ij − Q^{βα}_ij. The (2,0,0)-type splits vanish.
- **Order 3**, on C^{αβ}, C^{βα} and the band-summed triples (residuals ≤ 4.5e−14). Single-state forms receive
  no weight. Writing S^{αβ}_{xyz} for Σ_{μ∉{α,β}} Tr[e^{αβ}_x e^{βμ}_y e^{μα}_z] only within this list:
  - Tr[P^β ∂_iP^α ∂_k∂_lP^β] = C^{αβ}_{i,kl} + i S^{βα}_{ikl};
  - Tr[∂_aP^β P^α ∂_k∂_lP^β] = −C^{αβ}_{a,kl} − i S^{βα}_{akl};
  - Tr[∂_a∂_bP^β ∂_iP^α P^β] = C^{βα}_{i,ba} − i S^{αβ}_{iab};
  - Tr[∂_a∂_bP^β P^α ∂_kP^β] = −C^{βα}_{k,ba} + i S^{αβ}_{kab};
  - Tr[P^β ∂_i∂_jP^α ∂_kP^β] = C^{βα}_{k,ij} − i S^{βα}_{ijk} − i S^{βα}_{jik} + i S^{αβ}_{kij};
  - Tr[∂_aP^β ∂_i∂_jP^α P^β] = C^{αβ}_{a,ji} − i S^{βα}_{aij} + i S^{αβ}_{iaj} + i S^{αβ}_{jai};
  - Tr[∂_aP^β ∂_iP^α ∂_kP^β] = i (S^{βα}_{aik} − S^{αβ}_{kai}), a two-state analogue of B.3.4 made of band sums alone;
  - Tr[P^β ∂_i∂_j∂_hP^α P^β]: a symmetric sum of −C^{βα} − C^{αβ} over the three placements, plus six S terms
    ([E], split 030).
  - So the two-state invariant contains Q^{αβ} at order two, and at order three C^{αβ}, C^{βα} and the band-summed
    triple. The latter is the part of the second word of C^{αβ} that C^{αβ} itself does not carry (S1).

### 7.3 Fourth order

Order-4 word rank test of the three-state group (ν, γ, μ) on 3D n = 5 ([E], `three_state_order4`;
`results/words_rank_4.json`). It has 1029 lower columns, 1824 own words, no band-summed words with m ≤ 4, and
1614 general relations.

| Set of columns | Rank | Beyond lower |
|---|---|---|
| lower (single- and two-state words, relabeled) | 1017 | — |
| lower + every three-state word | 1239 | **222** |
| lower + the 156 three-point expansion words | 1083 | 66 |
| lower + products of two-state forms (Q^{xy} Q^{zw}, Q^{xy} Q^{z} covering the three bands; 2880 columns) | 1155 | 138 |
| lower + products + expansion | 1216 | 199 |
| lower + products + ∂_h triple | 1201 | 184 |
| lower + products + ∂_h triple + triples with one second derivative on a link | 1303 | 286 |
| … + expansion | 1305 | 288 |
| … + every three-state word | 1308 | 291 |

- **Independent three-state forms at fourth order:** 222 real functions in the span of single traces with at most
  four factors. The 222 kept columns (real and imaginary parts of words) are listed in [E], `own_basis_words`; the simplest is
  Tr[P^γ ∂_aP^μ ∂_i∂_j∂_kP^ν].
- **The three-point invariant** reaches 66 of them.
- **Named candidates.** Products of two-state forms, the derivative of the triple, and triples carrying one second
  derivative on a link (Tr[P^x ∂_h∂_aP^y P^y ∂_iP^z P^z ∂_kP^x] and the other two links) together span the
  expansion **except for 2 real directions**, and every three-state word except for 5.
- **The leftover is not identified.** The natural candidates are four-state band sums, such as 4-cycles
  A^{xy} A^{yz} A^{zσ} A^{σx} summed over a fourth band σ, which hide inside ⟨λ|∂∂α⟩. I did not test them (open
  point).
- Ranks here use the order-4 data with the same tolerances as Task D; the singular-value gap of the group is
  1.8e−5 → 6.5e−16.

## 8. Methods, deviations and open points
- **Deviation 1:** n = 5 models were added for Tasks D and E only (PHU_F1–F4, committed before use). This lets
  relations that hold only for n = 4 be told apart from general ones. The specification lists n = 3, 4. No n = 5
  model is used anywhere else.
- **Deviation 2:** Task D uses small grids (2D N = 8, 3D N = 5) and randomly drawn row blocks, with the general
  relations rechecked on every row.
- **Open for the user:**
  - B.3.7 against Mitscherling et al. Eq. (33) (Section 4).
  - Whether the band-summed triple, equivalently the second word of C^{αβ}, deserves its own name. Task D shows it
    is independent of C^{αβ}.
  - The 2 fourth-order directions of the three-point invariant that are not spanned by the candidates (Section 7.3).
- **Held-out:** PHU_H1–H10 (`heldout.json`, SHA-256 `ad16bafe…ce13`) are committed and have not been evaluated.
- **Checks:** all 82 user tests pass (8 new in `tests/test_phu_multistate.py`). `python -m qgeom verify` passes
  (H7 8.0065e−4, H8 1.0070e−3). `scripts/check_core.py` is 26/28 with the same two known golden-test failures.
- **For the collaborator's review** (new files only; no existing file edited):
  - `src/qgeom/geometry/multiband_jets.py`, `multistate_forms.py`, `band_words.py`;
  - `studies/phu/common/multiband_model.py`;
  - `tests/test_phu_multistate.py`.
