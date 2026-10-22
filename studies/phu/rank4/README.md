# Phase 1b: rank-4 identities and the normal frame (user's lane)

Write-up: `docs/results/phu_phase1b.md`. Geometry only; no Kubo labels or fits here.

| Script | Output | What it does |
|---|---|---|
| `identities.py` | `results/identities.json` | I4, I1, L10, L11, manuscript Eqs. (9)–(11) as printed, the two-band forms, diagnostics, on 20 models |
| `summarize.py` | `results/summary.md` | Tables rendered from `identities.json` |
| `normal_frame_checks.py` | `results/normal_frame_checks.json` | Recorded numbers for the frame checks (F0–F6, Eq. (9), counter-test, B2) |
| `phase1_components.py` | `results/phase1_components.json` | Exact comparison of the 2D components of I4 with the Phase 1 relations |

Run from this folder with the project environment active:
`python identities.py` (~20 s), `python summarize.py > results/summary.md`,
`python normal_frame_checks.py`, `python phase1_components.py`.
