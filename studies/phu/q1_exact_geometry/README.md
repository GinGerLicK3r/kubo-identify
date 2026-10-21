# Q1 sparse baseline with exact geometry (exploratory study, user's lane)

Not a ticket: no accounted runner, no budget, no change to T005/T006 or their evidence.
Write-up: [`docs/results/phu_phase0.md`](../../../docs/results/phu_phase0.md).

Same Hamiltonian family, Kubo labels (`q1_kernel.direct_derivative`), 12-term library
and fitting (`discovery.sparse_baseline.discover_formula`) as T005, called unchanged.
Only the four geometric blocks change source:

- `exact`: `geometry/projector_jets.py` + `hermitian_forms.py` (primary result);
- `fft`: `geometry/periodic_fft.py` on the N = 256 grid (independent cross-check);
- `fd`: the collaborator's finite differences (reproduces T005 on H1–H6; diagnostic on held-out).

| File | Role |
|---|---|
| `config.json` | Everything fixed before running: H1–H6, splits, library, LASSO/OLS settings (read-only copy from `configs/Q1_2B_T005.json`), held-out recipe |
| `generate_heldout.py` → `heldout.json` | Six fresh Hamiltonians from seed 20261021 (2 normal gap, 2 small gap, 2 Chern C = −1); generated and committed (2c448e3) before any held-out label or prediction |
| `study.py` | Study copy of the Hamiltonian jets (checked against the collaborator's on H1–H6), geometry per method, feature assembly |
| `run.py` | Stage A: fit on H1–H4, select on H5–H6, write `results/selection_freeze_<method>.json`. Stage B: read `heldout.json`, predict once |
| `results/results.json` | All reported numbers; `results/fit_<method>.json` hold the full LASSO path, refits, Ridge and OLS |

Run from this folder with the project environment active (about 10 s):

```sh
python run.py
```

`generate_heldout.py` refuses to run again once `heldout.json` exists.
