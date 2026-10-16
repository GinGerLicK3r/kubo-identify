# Recover a one-sided zero-frequency response limit

Status: **VALIDATED_ON_HELD_OUT_MODELS**

Recovered candidate integrand (numerical coefficients in the supplied units):

```text
I(k) = (2) * sum(m!=0, (E[m]-E[0])^1 * real(T[0,m;0,0])) + (0.7) * sum(m!=0, (E[m]-E[0])^1 * real(T[0,m;1,1]))
```

Reference: Susceptibility on the positive imaginary-frequency axis. Units: energy for dimensionless k.

Convention: hbar=1; omega=i*eta; eta -> 0+

Target rule:

```json
{
  "rule": "limit",
  "offsets": [
    0.08,
    0.04,
    0.02,
    0.01,
    0.005,
    0.0025
  ],
  "powers": [
    2.0,
    4.0
  ],
  "at": 0.0,
  "atol": 1e-07,
  "rtol": 1e-05,
  "strict": true
}
```

Data mode: **pointwise**. Each row compares a local reference target with local candidate functions.

## Coefficients

| Candidate | Coefficient | Selected | Units of candidate |
|---|---:|:---:|---|
| `sum(m!=0, (E[m]-E[0])^1 * real(T[0,m;0,0]))` | 2 | yes | energy^1*momentum^-2 |
| `sum(m!=0, (E[m]-E[0])^1 * real(T[0,m;1,1]))` | 0.7 | yes | energy^1*momentum^-2 |
| `sum(m!=0, (E[m]-E[0])^1 * real(T[0,m;0,1]))` | 0 | no | energy^1*momentum^-2 |
| `g[0;0,0]` | 0 | no | momentum^-2 |
| `1.0` | 0 | no | 1 |

## Separate-Hamiltonian validation

Coefficients and options were frozen before validation evaluation. All acceptance tolerances are explicit; target error estimates do not relax them.

| Split / Hamiltonian | Rows | RMSE | Maximum absolute residual | Pass |
|---|---:|---:|---:|:---:|
| training / train_A | 49 | 9.7924e-13 | 6.6172e-12 | True |
| training / train_B | 49 | 2.0885e-13 | 5.3357e-13 | True |
| training / train_C | 49 | 3.6944e-13 | 1.5463e-12 | True |
| validation / held_second_harmonic | 72 | 2.9166e-13 | 6.9023e-13 | True |
| validation / three_band_holdout | 72 | 3.3812e-13 | 6.3083e-13 | True |

## Identification diagnostics

Method: stlsq; scaled threshold: 0.002; real coefficients.

Full design rank: 5/5; selected rank: 2/2. Scaled full-design condition number: 9.65804124822011.

Acceptance: abs(residual) <= 2e-07 + 5e-05 * abs(label).

Maximum target error estimate: training 3.4819e-10; validation 2.3461e-11.

Training-only leave-one-Hamiltonian-out sensitivity:

| Omitted training Hamiltonian | Prediction RMSE | Selected candidate indices |
|---|---:|---|
| train_A | 1.0536e-12 | [0, 1] |
| train_B | 5.622e-13 | [0, 1] |
| train_C | 5.4271e-13 | [0, 1] |

Coefficient standard deviations and selection frequencies across these folds are stored in report.json. These are sensitivity diagnostics, not confidence intervals.

## Scope and limitations

- Finite sampled agreement is evidence for a candidate expression, not an analytic identity or a complete library.
- Independent evaluation means separate code paths and no label access through the feature API. It cannot prove independence of arbitrary user callbacks.
- IDs/callbacks and identical-grid matrix hashes detect common split leakage; the user remains responsible for physically distinct validation Hamiltonians.
- Built-in geometry assumes Hermitian matrices and isolated requested bands/subspaces. No gap regularization or band tracking across crossings is implicit.
- Target refinement estimates exclude Hamiltonian truncation, quadrature, external solver error and any missing physics. Check those separately.
- Singular-library null directions are expressed in scaled coefficient coordinates in report.json. Coefficients are never rounded to exact rational identities.

## Evidence

- `data.npz`: features, independently computed labels, target errors, predictions and residuals for both splits (load with allow_pickle=False).
- `report.json`: full rules, candidate library, coefficients, rank/singular values, model split, per-row diagnostics, grids, source excerpts and environment.
- `MANIFEST.sha256`: checksums of this report, JSON and numerical arrays.

Timing (wall seconds, measured around each evaluation pass):

- training: labels 0.055988; features 0.017234.
- validation: labels 0.058637; features 0.017553.
