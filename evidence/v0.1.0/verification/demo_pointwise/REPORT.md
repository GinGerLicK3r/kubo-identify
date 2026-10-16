# Recover the omega^2 coefficient of a matrix-resolvent response

Status: **VALIDATED_ON_HELD_OUT_MODELS**

Recovered candidate integrand (numerical coefficients in the supplied units):

```text
I(k) = (2) * sum(m!=0, (E[m]-E[0])^-1 * real(T[0,m;0,0])) + (0.7) * sum(m!=0, (E[m]-E[0])^-1 * real(T[0,m;1,1]))
```

Reference: Ground-state symmetric resolvent susceptibility. Units: inverse energy for the omega^2 coefficient with dimensionless k.

Convention: hbar=1; omega is an energy; chi_xx + 0.35 chi_yy; ground state; no broadening

Target rule:

```json
{
  "rule": "derivative",
  "order": 2,
  "at": 0.0,
  "steps": [
    0.06,
    0.03,
    0.015
  ],
  "radius": 3,
  "taylor_coefficient": true,
  "atol": 2e-07,
  "rtol": 2e-05,
  "strict": true
}
```

Data mode: **pointwise**. Each row compares a local reference target with local candidate functions.

## Coefficients

| Candidate | Coefficient | Selected | Units of candidate |
|---|---:|:---:|---|
| `sum(m!=0, (E[m]-E[0])^-1 * real(T[0,m;0,0]))` | 2 | yes | energy^-1*momentum^-2 |
| `sum(m!=0, (E[m]-E[0])^-1 * real(T[0,m;1,1]))` | 0.7 | yes | energy^-1*momentum^-2 |
| `sum(m!=0, (E[m]-E[0])^-1 * real(T[0,m;0,1]))` | 0 | no | energy^-1*momentum^-2 |
| `g[0;0,0]` | 0 | no | momentum^-2 |
| `Omega[0;0,1]` | 0 | no | momentum^-2 |
| `1.0` | 0 | no | 1 |

## Separate-Hamiltonian validation

Coefficients and options were frozen before validation evaluation. All acceptance tolerances are explicit; target error estimates do not relax them.

| Split / Hamiltonian | Rows | RMSE | Maximum absolute residual | Pass |
|---|---:|---:|---:|:---:|
| training / train_A | 49 | 5.0946e-13 | 1.927e-12 | True |
| training / train_B | 49 | 2.8022e-13 | 8.7894e-13 | True |
| training / train_C | 49 | 8.2974e-13 | 2.7538e-12 | True |
| validation / held_second_harmonic | 72 | 4.1351e-13 | 1.2671e-12 | True |
| validation / three_band_holdout | 72 | 4.8544e-13 | 1.8166e-12 | True |

## Identification diagnostics

Method: stlsq; scaled threshold: 0.002; real coefficients.

Full design rank: 6/6; selected rank: 2/2. Scaled full-design condition number: 25.785621838739242.

Acceptance: abs(residual) <= 2e-07 + 5e-05 * abs(label).

Maximum target error estimate: training 1.421e-10; validation 2.8707e-12.

Training-only leave-one-Hamiltonian-out sensitivity:

| Omitted training Hamiltonian | Prediction RMSE | Selected candidate indices |
|---|---:|---|
| train_A | 5.4103e-13 | [0, 1] |
| train_B | 2.8421e-13 | [0, 1] |
| train_C | 8.6418e-13 | [0, 1] |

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

- training: labels 0.104083; features 0.016452.
- validation: labels 0.106044; features 0.019236.
