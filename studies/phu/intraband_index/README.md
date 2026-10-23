# Phase 2b: intraband correlator and conductivity in general index form (exploratory study, user's lane)

Write-up: `docs/results/phu_phase2b.md` (Task E). Blind rule: the user's hand expansion, Kozii et al.,
PRL 126, 156602 (2021), Supplemental Material Section I.C, and manuscript Eqs. (13), (15), (18) are
not consulted here.

Model class: H = ε^C 𝕀 − Δ P with P the lowest band of a random n × n Fourier H₀ (n = 3, 4 for fits),
ε^V and Δ > 0 independent random Fourier scalars (`studies/phu/common/two_energy_model.py`).

| Script | Output | Role |
|---|---|---|
| `make_models.py` | `development_2d.json` (PHU_A1–A12), `development_3d.json` (PHU_B1–B6), `heldout.json` (PHU_W1–W6), `two_band.json` (PHU_N1–N4) | Model sets, generated once and committed (baeebbd) before any label |
| `labels.py` | — | Exact multivariate series: every component of F^{VV}_{ij,h…} and of the centred C0–C4 |
| `label_checks.py` | `results/label_checks.json`, `results/log_label_checks.txt` | Task A checks |
| `common.py` | — | Shared model loading and I/O |

The independent cross-check route (directional Rayleigh–Schrödinger series, literal finite q,
polarization, exact Laurent coefficients of the Kubo integrand) is the raw observable
`src/qgeom/observables/intraband_index.py`.

Run from this folder with the project environment active, e.g. `python label_checks.py`.

Task B: `library_rank.py` → `results/library_rank.json` (relations, kept columns), rendered by
`summarize_rank.py` → `results/library_rank.md`; logs `results/log_library_rank_*.txt`. Library
generator: `src/qgeom/geometry/index_library.py` (tests: `tests/test_phu_index_library.py`).

Task C: `library_freeze.py` → `library_frozen.json` (commit 4cc21b0, with `config.json`, before any
fit); `fit.py` → `results/fit_C<n>.json`, `results/selection_freeze_C<n>.json`, `results/fits/C2_lasso.json`,
logs `results/log_fit_*.txt`; `formulas.py` → `results/formulas.md`. Held-out PHU_W1–W6 not yet read.

Task D: `assemble.py` → `results/assembly_check.json` (log `results/log_assembly.txt`): σ^{intra}_ij
from 1/q to q² assembled from the frozen C1–C3 with exact directional derivatives, against the exact
Kubo integrand (`integrand_laurent`); `assembly_error_location.py` → `results/assembly_error_location.json`.

Held-out (once): `heldout_eval.py` → `results/heldout.json` (log `results/log_heldout.txt`), PHU_W1–W6
at N = 64, after the C1–C4 predictors and the assembly were committed (df0e3a1).

Two-band check: `two_band_check.py` → `results/two_band_check.json` (general C1–C4 on PHU_N1–N4;
symbolic conversion to the uncentred q ∥ x coefficients and comparison with the Phase 2 formulas,
reduced with the Phase 2 rank-test relations); `two_band_identities.py` → `results/two_band_identities.json`
(each difference written exactly through named two-band identities, each identity verified on n = 2, 3, 4).

Write-up support: `two_band_index_form.py` → `results/two_band_index_form.json` (index-form two-band
factorization identity and the C2 rewrite). Write-up: `docs/results/phu_phase2b.md`.
