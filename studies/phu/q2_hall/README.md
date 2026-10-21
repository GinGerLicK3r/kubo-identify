# Phase 1: Hall q_x² coefficient of the interband kernel (exploratory study, user's lane)

Not a ticket. Write-up: [`docs/results/phu_phase1.md`](../../../docs/results/phu_phase1.md).
Blind rule: the manuscript's q² result is not consulted here; comparison happens in the Project chat.

| File | Role | Output |
|---|---|---|
| `config.json` | Target, model seeds, splits, fit settings (committed before any fit) | — |
| `label_checks.py` | Task B checks on H1–H6, PHU_X1–X6 | `results/label_checks.json` |
| `make_models.py` | PHU_R1–R10 (development) and PHU_Y1–Y6 (fresh held-out), generated once | `extra_models.json`, `heldout.json` |
| `rank_test.py` | Rank, exact relations (also on 3-/4-band models), library freeze | `results/rank_test.json`, `library_frozen.json` |
| `fit.py` | Labels + columns, `discover_formula` on main and Δ^r control libraries, freeze, one held-out evaluation | `results/results.json`, `results/fit_*.json`, `results/selection_freeze_*.json` |
| `control_analysis.py` | Δ-power weights of the control full OLS | `results/control_analysis.json` |
| `identity_scan.py` | Exact Λ/Λ̃ identities for all five 2D index contents, two-band vs 3-/4-band | `results/identity_scan.json` |
| `data.py` | Shared model/column/label code | — |

Order of work (each step committed before the next): config + models + held-out (38a4e0a) →
frozen library (13ffcd5) → fit and held-out evaluation.

Run from this folder with the project environment active: `python label_checks.py`
(~25 s), `python rank_test.py` (~15 s), `python fit.py` (~2.5 min), `python control_analysis.py`, `python identity_scan.py` (~1 min).
`make_models.py` will not regenerate existing model files.
