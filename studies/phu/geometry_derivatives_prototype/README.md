# Geometry-derivative method comparison (exploratory prototype)

Evidence for [`docs/design/phu_geometry_derivatives.md`](../../../docs/design/phu_geometry_derivatives.md).
This is throwaway comparison code, not library code. It does not modify or rerun any
ticket, and it uses only previously exposed Q1 parameters (H1) and its own
random models; no held-out Hamiltonian is touched.

| Script | Output | What it measures |
|---|---|---|
| `compare_methods.py` | `compare_methods_results.json` | (i) exact divided-difference ∂ⁿP, (ii) stencils + Richardson, (iii) periodic FFT, and the existing Q1 finite differences, against the analytic n-vector metric on H1, an H1 variant with m = 1.0 (Chern C = −1) and one with m = 1.95; Γ and [H] Eq. (37) identities on random 2-, 3-, 4-band models |
| `compare_exact_variants.py` | `compare_exact_variants_results.json` | Recursive sum-over-states vs divided differences vs contour trapezoid (48 nodes), up to 4th order, N = 64 |

Run from this folder with the project environment active:

```sh
python compare_methods.py compare_methods_results.json   # ~1 min
python compare_exact_variants.py                         # ~3 min
```

Recorded run: macOS 15.2 (arm64), Python 3.12.7, NumPy 2.5.4, 2026-10-20.
Timings in the JSON are wall-clock seconds from that run.
