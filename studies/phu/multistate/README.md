# Phase 3a: multi-state geometry layer and label-free identity catalogue (exploratory study, user's lane)

Write-up: `docs/results/phu_phase3a.md`. Blind rule: manuscript Eq. (24), the user's multiband hand expansions,
Kozii et al. PRL 126, 156602 (2021) SM I.C and manuscript Eqs. (13), (15), (18) are not consulted. No labels here.

| Script | Output | Role |
|---|---|---|
| `make_models.py` | `development.json` (PHU_M1–M14), `development_n5.json` (PHU_F1–F4), `heldout.json` (PHU_H1–H10, not evaluated), `two_band.json` (PHU_T1–T4) | model sets, committed before use |
| `jets_checks.py` | `results/jets_checks.json` | Task A |
| `identities.py` | `results/identities.json` | Tasks B (gauge) and C (B.3.1–B.3.7) |
| `band_sums.py` | `results/band_sums.json` | Task C2 (S1–S4) |
| `words_rank.py` | `results/words_rank_<order>.json` | Task D rank test (order 4 for Task E) |
| `summarize.py` | `results/relations.md` | every relation in readable form |
| `named_basis.py` | `results/named_basis.json` | named-form span of each group |
| `classify.py` (+ `word_algebra.py`) | `results/classify_<order>.json` | elementary-relation classification |
| `structure_identity.py` | `results/structure_identity.json` | identities found during classification |
| `three_point.py` | `results/three_point.json` | Task E |

Library code: `src/qgeom/geometry/{multiband_jets,multistate_forms,band_words}.py`; models
`studies/phu/common/multiband_model.py`; tests `tests/test_phu_multistate.py`. Run from this folder with the
project environment active, e.g. `python identities.py`.
