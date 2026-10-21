# Project brief: Kubo correlators → quantum geometry (10-749 final project)

*Version 5, 2026-10-20 (Phase 0 complete). Updated after reviewing the collaborator's branch `feature/two-band-workflow` and the course guidelines. The master copy lives in the claude.ai Project "AI Neural net for Quantum geometry". A copy goes in the repo as `docs/PROJECT_BRIEF.md`. When they differ, the Project copy wins.*

## 1. Team, repository and logistics
- **Team:** two physics PhD students.
  - **The user** leads mathematics and quantum geometry. They own the framework and its conventions, and decide on definitions, identities and interpretation. They have limited coding experience, but use a terminal on a Mac and read simple code, so spell out commands and explain jargon.
  - **The collaborator** is the stronger applied/computational physicist. He owns the GitHub repo, wrote the `qgeom` research code and its ticketed experiments, decides on code architecture, and reviews merges.
- **Repository:** GitHub `GinGerLicK3r/kubo-identify` (private). It has **two different packages on two branches**:
  - **`feature/two-band-workflow`**: `qgeom` v0.3.0, "quantum-geometry-discovery". This is **the project's working code**: the Q1_2B study, the geometry backends, all learners, and the collaborator's other studies. **All of the user's work branches from here.**
  - **`main`**: `kubo_identify` v0.1.0, an older, separate lightweight package. It is not used for this project's work.
- **How the two work (agreed 2026-10-20).** Each works locally. The user branches `feature/phu-<topic>` from `feature/two-band-workflow` and pushes only that branch, then opens a pull request for the collaborator's review. The lanes:
  - **Collaborator:**
    - example Hamiltonians;
    - the coefficient side and **all learners**: LASSO, coefficient tomography, splines, rational/symbolic fits, the neural (MLP) and KAN pilots;
    - his ticketed studies.
  - **User (with Claude Code):**
    - the geometry side following the user's conventions, including exact higher-derivative projector geometry and the Table I objects;
    - q-dependent observables: q², intraband q⁴;
    - new physics problems.
  - **The interface between the lanes already exists** in `qgeom`. Geometry enters as `StructuralChannel`s (with tensor signatures) in a `StructureGrammar`. Energy quantities enter as named spectral coordinates. Labels, features and coordinates meet in a `DiscoveryDataset`. Anything the user adds in this form works with every one of the collaborator's learners unchanged.
- **Course (10-749 guidelines, read 2026-10-20):**
  - Scientific computing and AI/ML must both be central. **A neural network is not required.**
  - Methodology projects should set baselines and develop or investigate an extension, comparing with classical numerical methods and with ML approaches. Careful negative results and informative reproductions with extensions can receive full credit.
  - Teams of 2–3. Each member's contributions must be described.
  - **Substantive AI-tool use must be disclosed.** Students must be able to verify and explain all claims and code.
- **Deadlines (from the guidelines):**
  - Midway report: 2 pages, NeurIPS format. **Extended to Fri 23 Oct 2026, 12:00 noon** (confirmed by the user).
  - Final presentation: in class during the last week of classes, 10–20 minutes, with slides.
  - **Final report: up to 8 pages, NeurIPS format, due December 11**, with a GitHub repo and README for reproducibility. The team aims to finish several days early (target about 5–7 Dec).

## 2. Goal
A correlator, computed point by point in the Brillouin zone from a microscopic Hamiltonian, is decomposed as

  Y(k) = Σ_α C_α[spectral coordinates] · B_α[geometry],

where each B_α is a gauge-invariant quantum-geometric object built from projectors. The ML part learns which B_α are active and what their coefficients C_α are.

Why ML: at higher orders (the q² term, the intraband correlator to q⁴, multiband systems) the expansions produce thousands of terms. Pen-and-paper or Mathematica bookkeeping becomes impractical there.

**The coefficient side (collaborator's focus).** Up to q², the coefficients are built from band energies and their momentum derivatives. They can be scalars (ε, Δ), vectors (v_i) or tensors (∂_i∂_jε), with indices contracted against the geometric block. For other Hamiltonians or operators, a coefficient may involve several scalars, their derivatives, and nonlinear combinations. In `qgeom` these enter as spectral coordinates. `band_jets.py` already provides exact velocities and energy Hessians.

**Research direction (user):**
1. **q-linear, two-band:** done; the collaborator's Q1_2B study (Section 4).
2. **q², two-band (interband):** a larger basis containing g, Ω, their first and second derivatives, and T. T is extrinsic: it cannot be constructed from g and Ω.
3. **Intraband (metallic) two-band correlator to q⁴:** the denominator vanishes as q → 0, so the correlator must be expanded to fourth order. That produces a massive number of terms, which is a main motivation for the project.
4. **Multiband:** two-state quantum-geometric objects.
5. **Discovery (reach goal):** the Hermitian forms Q_{a,i1…iN} = Tr[P ∂_aP ∂_{i1}…∂_{iN}P]. Fit using every currently known form. If the fit fails beyond numerical precision, a new higher form is needed.
6. **Beyond:** other correlators.

## 3. Conventions
**All quantum-geometric definitions follow the user's notes**, summarized for code in `conventions_quantum_geometry.md` (repo: `docs/notes/CONVENTIONS.md`). The sources:
- **[M]** the Nguyen–Kozii manuscript;
- **[H]** the user's handwritten notes.

Both PDFs are stored in this Project, not in the repo. The essentials:
- **Indices:** Latin = spacetime, Greek = band, primed = normal bundle.
- **Canonical definitions:** [M] Tables I and II, except T and Γ̃, which follow [H] (Γ̃ is the intrinsic part of Im Q_{a,ij}).
- **Immersion:** two-band M → CP³.
- **Building blocks:** tangent-index objects.
- **Units:** e = ħ = a = 1. Brillouin zone [−π, π)².
- **Routing:** [M] Eq. (3).
- **Current:** the midpoint current. The conserved current is out of scope for now.
- **Agreement with the code:** `qgeom` already uses g = ½ Re Tr[∂_iP ∂_jP] and Ω_ij = i Tr[P[∂_iP, ∂_jP]], with the same routing and label. Its conventions match the user's (reviewed 2026-10-20).

## 4. Status of the collaborator's Q1 work (on `feature/two-band-workflow`)
- **Q1_2B T001–T006: the sparse baseline.**
  - Library: 12 candidates (4 blocks × 3 energy weights). LASSO, then an OLS refit.
  - Selected support [0, 3, 7], with coefficients 1.00069951, −1.00045014, −1.00143632, reproducing [M] Eq. (14).
  - Frozen test: H7 0.0800653%, H8 0.100702%. H1–H8 have all been seen.
- **NN001:** an MLP (32-32 tanh) learning four coefficient functions from (Δ, S_x, S_y). It **failed** its 1% target (1.2–2.2%). A post-hoc monomial search found S_x/Δ and −S_y/Δ shapes, but they were not faithful.
- **NN002:** splines versus a MultKAN neural model on 83 controlled Hamiltonians. Neural recovery depended on the random seed.
- **ID001:** isospectral coefficient tomography. Eight geometric textures share the same spectra, so the four coefficients are solved for at each k. Median condition number 4.7. Finite-difference error is the dominant error, which the collaborator noted himself.
- **Review (2026-10-20, this Project):**
  - the branch's Kubo label matches an independent implementation to ~1e−15, including a Chern-phase case;
  - `qgeom verify` passes;
  - 26 of 28 core tests pass; the 2 failures are bitwise roundoff of order 4e−14 across platforms.
- **The common accuracy floor** of all these studies is finite-difference geometry (~3–8e−4 in g).
- **Phase 0 result (user's lane, `feature/phu-phase0`, 2026-10-20).**
    - New modules: exact projector jets (∂ⁿP to any order and for any band count) plus the Table I Hermitian forms.
    - The unchanged Q1 LASSO pipeline then recovers [M] Eq. (14) with coefficients (1, −1, −1) to 1.2e−14.
    - Six fresh held-out Hamiltonians, PHU_X1–X6 (two Chern-phase, two small-gap down to 0.20), are reproduced to ≤ 7.3e−15, against 1e−3 for finite differences.
    - The FD rerun reproduces T005 to 2.2e−15. PHU_X1–X6 have now been seen.
    - Details: `docs/results/phu_phase0.md` and the Project doc "Phase 0 report".

## 5. Course framing this suggests
- **Baselines** already exist: sparse regression (LASSO / OLS) over a supplied library, and the classical analytic derivation in [M].
- **ML comparisons** already exist: the MLP (NN001), KAN versus splines (NN002), and tomography (ID001).
- **The extension:**
  - exact geometry, which shows the accuracy bottleneck was numerical and not the learner;
  - then higher orders (q², intraband q⁴), where the libraries grow large;
  - then the discovery test for new Hermitian forms.
- Both the negative results (NN001) and the positive ones are reportable.

## 6. Repository discipline
- **The collaborator's ticket regime** governs his studies:
  - `AGENTS.md` is his agent's instruction log;
  - he uses an accounted runner (`scripts/run_task.py`) and an append-only `workflow/budget_ledger.csv`;
  - `workflow/state.json` and the immutable evidence in `workflow/outbox/` record exposures.

  The user's work never modifies, reruns or extends any of it.
- **The user's work** lives in new files: `src/qgeom/geometry/` or `src/qgeom/observables/`, and `studies/phu/`, with its own configs, results and tests.
  - It respects the architecture boundaries (`docs/architecture.md`); the import audits must keep passing.
  - Whether a user study is also registered as a ticket is the collaborator's call.
- **Validation:** held-out Hamiltonians are fresh, fixed before evaluation, and never used for tuning.
- **Checks:** `python -m qgeom verify` and `python scripts/check_core.py`. The 2 known roundoff failures appear on non-Windows platforms. Continuous integration runs on pushes to `main`, `feature/**` and `fix/**`, and on every pull request.

## 7. Plan and timeline
| When | Phase | Content |
|---|---|---|
| **Done 20 Oct** | **0: setup + exact geometry + Q1 rerun** | Local Claude Code setup (`CLAUDE.local.md`, docs). Design and implement exact projector derivatives up to 3rd order, giving the Table I objects (g, Ω, Γ, Im Q, T, Γ̃, Λ, Λ̃) as `StructuralChannel`s. Rerun the Q1 sparse baseline with exact geometry on fresh held-out Hamiltonians. Expected: 0.1% → ~1e−10. **For the midway report**, use the quick periodic-FFT route for the Q1 rerun first, and the general exact method after. |
| 21 Oct – ~8 Nov | **1: q², two-band interband (midpoint current)** | Labels from [M] Eq. (12), expanded to second order in q. Hall channel with q ∥ x first ([M] Eq. 15), then the full tensor ([M] Eq. 13). Library from tangent blocks times energy coordinates. Fit with the collaborator's learners. Compare **blind** with Eqs. (13)/(15), including the term where [M] differs in sign from Kozii et al., PRL 2021. |
| ~16 – 29 Nov | **2: intraband to q⁴ (two-band)** | Pointwise q-expansion coefficients of F^{VV}_ij[k,q], orders q⁰ to q⁴ ([H] pp. 12–14), fitted order by order. Λ, Λ̃ and the rank-5 forms enter as needed. This is the new-form discovery demonstration. |
| stretch | **3: multiband** | [M] Table II two-state objects and three-band AAA structures; the q-linear part of [M] Eq. (23). |
| ~30 Nov – 7 Dec | **Final presentation + report** | Presentation in the last week of class; report due 11 Dec, aiming to finish by about 5–7 Dec. |

## 8. How the work is split across tools
- **Code (user's lane):** Claude Code runs locally on the user's Mac, in a clone checked out on `feature/two-band-workflow`.
  - It works on `feature/phu-<topic>` branches, commits locally, and pushes only when the user says so, never to the collaborator's branches.
  - Its standing instructions live in the personal, uncommitted `CLAUDE.local.md`. There is deliberately no shared `CLAUDE.md`, which would change what the collaborator's agents load.
- **Physics, notes, planning, reports:** this claude.ai Project.
  - It cannot see GitHub yet. To review progress here, upload a ZIP of the branch (GitHub → branch → Code → Download ZIP) or the `docs/results/` files.
  - Alternatively, the collaborator can install the Claude GitHub App on the repo.
- **Model:** Opus 5.5 at high effort by default. Fable 5.1 for the hardest steps, if the plan includes it. Sonnet 5.5 for routine edits.

## 9. Open items
- [x] Conventions settled; conventions sheet v2.
- [x] Phase 1: Hall channel first, midpoint current only.
- [x] Local workflow and lanes agreed. The PDFs stay out of the repo.
- [x] The collaborator's branch reviewed; the Q1 code is correct. No rebuild of the q-linear study is needed.
- [x] A neural network is not required by the course. ML is already present (LASSO, MLP, KAN, tomography); learners are the collaborator's lane.
- [x] Midway deadline confirmed: 23 Oct, noon.
- [ ] Collaborator: fix or relax the two bitwise golden tests. CI on ubuntu-latest likely fails them.
- [ ] Collaborator: approve the exact-geometry design note, and say whether user studies should be registered as tickets.
- [ ] User: update [M] Table I so that T and Γ̃ match [H] (in progress).
