# Phase 2: intraband correlator to q⁴ (exploratory study, user's lane)

Write-up: `docs/results/phu_phase2.md`. Blind rule: the user's hand expansion and Kozii et al.,
PRL 126, 156602 (2021), Supplemental Material Section I.C, are not consulted here.

| Script | Output | Role |
|---|---|---|
| `rank5_components.py` | `results/rank5_components.json` | Independent components of ReQ5, ImQ5 (22 S2 models) |
| `label_checks.py` | `results/label_checks.json` | Task C checks on H1–H6, PHU_X1–X6; Laurent coefficients of K^VV |
| `make_models.py` | `development_general.json`, `heldout.json` | General two-band models PHU_G1–G12 and fresh held-out PHU_Z1–Z6 (generated once) |
| `library_rank.py` | `results/library_rank.json` (`--s2-only`: S2 run) | Rank and exact relations of the q ∥ x libraries |
| `library_freeze.py` | `library_frozen.json` | Canonical libraries and Δ^r controls, frozen before any fit |
| `fit.py` | `results/fit_n<n>.json`, `results/fits/`, `results/selection_freeze_*.json` | Fits per order, freeze, one held-out evaluation |
| `formulas.py` | `results/formulas.md` | All fitted formulas with nearest fractions |
| `assemble.py` | `results/assembly_symbolic.json`, `results/assembly_check.json` | Laurent coefficients of K^VV from F^(n) (sympy) and pointwise check |
| `summarize.py` | `results/summary.md` | Tables for the write-up |
| `common.py`, `config.json` | — | Shared model code; targets, splits, settings and amendments |

Order of commits: general models and held-out set (2458e55) → frozen libraries and config
(ec53203) → fits n = 0–2 (8a2930e) → n = 3 (2e55f9f) → n = 4 and the assembly.

Run from this folder with the project environment active, e.g. `python fit.py 0 1 2`,
`python fit.py 3 4 --ols-only`, `python assemble.py --check`, `python formulas.py`.
