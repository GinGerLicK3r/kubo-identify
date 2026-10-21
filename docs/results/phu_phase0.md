# Phase 0 results: exact quantum geometry and the Q1 rerun

*Branch `feature/phu-phase0`, 2026-10-20. Exploratory work in the user's lane, not a ticket.
Run on macOS 15.2 (arm64), Python 3.12.7, NumPy 2.5.4. Code written with Claude Code
(Opus 5.5) under the user's direction; disclose as AI-tool use per the course rules.*

**Sources.** Unless stated otherwise, numbers come from
`studies/phu/q1_exact_geometry/run.py` → `studies/phu/q1_exact_geometry/results/results.json`
(abbreviated **[R]**). The full LASSO paths, refits, Ridge and OLS are in `results/fit_<method>.json`.

## 1. Headline

Using exact projector geometry instead of finite differences, the **unchanged** Q1 sparse
pipeline (same Hamiltonian family, Kubo labels, 12-term library, LASSO path and OLS refit)
selects support **[0, 3, 7]**:

  Y_K = (S_x/Δ) g_xy − (S_y/Δ) g_xx − ∂_x g_xy,

which is [M] Eq. (14). The coefficients are (1, −1, −1) to **1.2e−14**, and the response
on six fresh held-out Hamiltonians, including two Chern-phase and two small-gap models,
is reproduced to **≤ 7.3e−15** relative error. The frozen finite-difference (FD)
result was ~1e−3. The 0.08–0.10% residual of T005/T006 was therefore entirely
finite-difference geometry, not a limitation of the learner or the library. **[R]**

## 2. What was done

| Task | Outcome | Where |
|---|---|---|
| 0 Setup | Clone, `.venv`, install; `qgeom demo all` 5/5 PASS, `qgeom verify` PASS (H7 8.0065e−4, H8 1.0070e−3), `check_core.py` 26/28. The two failures are the known bitwise golden tests (max abs diff 1.7e−18). | command output, 2026-10-20 |
| 1 Orientation | Repo map and inventory of existing geometry | `CLAUDE.local.md` (personal, not committed) |
| 2 Docs | Brief and conventions sheet copied verbatim | `docs/PROJECT_BRIEF.md`, `docs/notes/` |
| 3 Design | Exact jets recommended; FFT as check; measured comparison | `docs/design/phu_geometry_derivatives.md` |
| 4 Implementation | Exact ∂ⁿP (any order, any band count), FFT check path, Table I forms, 20 tests | `src/qgeom/geometry/{projector_jets,periodic_fft,hermitian_forms}.py`, `tests/test_phu_hermitian_forms.py` |
| 5 Q1 rerun | This document | `studies/phu/q1_exact_geometry/` |

### New quantities

- **Exact geometry:** ∂^I P from the recursion that differentiates P² = P and [H, P] = 0,
  using the analytic Hamiltonian derivatives. There is no grid step.
- **FFT geometry:** ∂^I P from Fourier derivatives of P sampled on the N = 256 periodic grid.
- **FD geometry:** the collaborator's centered differences of P and then of g, h = 2π/256, as in T005.
- **Relative error:** ‖x − x_ref‖₂/‖x_ref‖₂ over all 65,536 grid points of one Hamiltonian.
- **Aggregate held-out error:** the RMS over the six models of their relative errors.

## 3. Geometry accuracy on development data (H1–H6)

Relative error against the collaborator's analytic n-vector formulas
(`q1_discovery_geometry.analytic`), maximum over H1–H6 **[R]** (`development.*.geometry_error`):

| Method | g_xx | g_xy | ∂_x g_xy | ∂_y g_xx |
|---|---|---|---|---|
| exact | 8.0e−16 | 8.7e−16 | 9.8e−16 | 1.1e−15 |
| FFT | 5.4e−14 | 1.6e−13 | 1.1e−11 | 1.1e−11 |
| FD (T005) | 7.0e−4 | 5.0e−4 | 2.2e−3 | 1.6e−3 |

Checks **[R]**:
- The study's copy of the Hamiltonian and its derivatives matches the collaborator's
  H, J_x, J_y, H_xx, H_xy on H1–H6 to 7.0e−14 absolute (`model_checks`).
- The study's 12-column assembly equals the collaborator's `features` exactly (`feature_check`, 0.0).
- |Im Y_K|/|Re Y_K| ≤ 8.7e−16.

## 4. Development fit (train H1–H4, select on H5–H6)

All three runs use `discover_formula` with the T005 settings: a 31-point LASSO path over
5 decades, KKT tolerance 1e−9, OLS refit, and acceptance at < 1% on both H5 and H6 **[R]** (`fits`):

| Geometry | Support | β₀ (S_x g_xy/Δ) | β₃ (S_y g_xx/Δ) | β₇ (∂_x g_xy) | max \|β − source\| | H5 | H6 |
|---|---|---|---|---|---|---|---|
| exact | [0, 3, 7] | 0.9999999999999876 | −1.0 | −0.9999999999999927 | 1.2e−14 | 7.2e−15 | 7.4e−15 |
| FFT | [0, 3, 7] | 0.9999999999999888 | −1.0000000000000009 | −0.999999999999997 | 1.1e−14 | 3.8e−12 | 5.7e−12 |
| FD | [0, 3, 7] | 1.0006995085712043 | −1.0004501428789008 | −1.00143632217178 | 1.4e−3 | 1.1e−3 | 8.0e−4 |

- **Reproduction.** The FD run reproduces the frozen T005 coefficients
  (`configs/Q1_2B_T006.json` → `predictors.primary`) to 2.2e−15 (`t005_reproduction`). This
  confirms the study calls the collaborator's pipeline exactly as T005 did.
- **Cleaner LASSO path.** With exact geometry the path visits only three supports,
  [7] → [3, 7] → [0, 3, 7]. FD visits seven, up to [0, 3, 6, 7, 8, 9, 11].
- **Full 12-term OLS.** With exact geometry the nine unselected coefficients are ≤ 1.5e−14;
  with FD they reach 8.8e−2.
- **Freezes.** The selection files `results/selection_freeze_{exact,fft,fd}.json` were
  written before `heldout.json` was read.

## 5. Fresh held-out test

- **Generation.** `generate_heldout.py` drew six new Hamiltonians of the same family from
  seed 20261021, before any evaluation. All parameters except the mass m lie within the
  H1–H8 ranges; m is set per category (normal gap, small gap on the trivial side, or
  between the two largest critical masses for C = ±1), following `config.json`.
- **Commit first.** `heldout.json` (SHA-256 `d013e5f4…cf22`) was committed in 2c448e3 before `run.py` was written.
- **Single use.** They were evaluated once, with each frozen predictor.

Relative error of the frozen prediction **[R]** (`heldout.*`):

| Case | Kind | Min gap | Chern C | exact | FFT | FD refit | T005 frozen FD |
|---|---|---|---|---|---|---|---|
| PHU_X1 | normal gap | 3.428 | 0 | 7.1e−15 | 8.5e−12 | 8.4e−4 | 8.4e−4 |
| PHU_X2 | normal gap | 4.477 | 0 | 7.3e−15 | 5.3e−12 | 8.2e−4 | 8.2e−4 |
| PHU_X3 | small gap | 0.204 | 0 | 7.3e−15 | 7.8e−4 | 1.4e−1 | 1.4e−1 |
| PHU_X4 | small gap | 0.292 | 0 | 7.3e−15 | 6.6e−7 | 4.7e−2 | 4.7e−2 |
| PHU_X5 | Chern | 1.883 | −1 | 7.1e−15 | 4.8e−12 | 1.2e−3 | 1.2e−3 |
| PHU_X6 | Chern | 1.400 | −1 | 7.3e−15 | 2.9e−12 | 3.1e−3 | 3.1e−3 |
| **Aggregate (RMS)** | | | | **7.2e−15** | 3.2e−4 | 5.9e−2 | |
| **Worst** | | | | **7.3e−15** | 7.8e−4 | 1.4e−1 | |

- All six models are insulating at μ = 0. Gaps and Chern numbers come from the exact Berry
  curvature on the N = 256 grid.
- After all freezes, the source coefficients (1, −1, −1) with exact features reproduce
  the held-out labels to ≤ 7.2e−16 (`source_formula_after_freeze`).

## 6. Physics reading

- [M] Eq. (14) holds **pointwise** in the Brillouin zone to machine precision, for every
  model tested. That includes topologically nontrivial bands (C = −1) and gaps 15× smaller
  than the training data. The learner finds it from a 12-term library without being told.
  This is numerical evidence of an exact identity, not a proof.
- The earlier ~0.1% residual of T005/T006 sits on the finite-difference floor. ID001's
  error is dominated by finite differences (as its own doc notes); NN001's 1.2–2.2% error
  is ~10× the FD floor, so it is likely mainly an optimization or identifiability limit.
  Rerunning NN001/NN002 on exact features would separate the two causes.
  FD errors grow sharply as the gap shrinks: 14% on PHU_X3. Exact geometry is
  gap-independent here.
- **FFT is not enough for small gaps.** On N = 256 it is excellent for gaps ≳ 1, but
  only 7.8e−4 at gap 0.20. P varies on a momentum scale ~ gap/velocity, so the grid would
  have to resolve that scale. This is the limit anticipated in the design note, and the
  reason exact jets are the primary method.

## 7. Scope and caveats

- H1–H6 are previously exposed development data. The held-out claim rests on PHU_X1–X6 only.
  These are now exposed and must not be reused as fresh tests.
- Same Hamiltonian family as T005 (two-band S2 family), the q-linear symmetric channel only,
  and the 12-term library supplied by the collaborator's design.
- T005/T006 evidence, configs and executors were read, not modified or rerun.

## 8. For the collaborator's review

- **New generic code** (new files only, no existing file edited):
  - `src/qgeom/geometry/projector_jets.py`, `periodic_fft.py`, `hermitian_forms.py`;
  - the optional `hamiltonian_jet(k, axes, params)` model capability they read
    (`model_jets` falls back to `derivative`/`second_derivative`);
  - `tests/test_phu_hermitian_forms.py`.
- **Design choices:** `docs/design/phu_geometry_derivatives.md`, including whether a
  Fourier-series model belongs in `core/`.
- **Study files:** whether this study should later be registered under the ticket regime.
  It is currently not.
- **Unchanged:** `python -m qgeom verify` passes, `scripts/check_core.py` is still 26/28
  (the same two roundoff failures), and the import-boundary audit passes (tested in
  `tests/test_phu_hermitian_forms.py`).
