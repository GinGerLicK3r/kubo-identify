# Custom one-dimensional susceptibility

Status: **VALIDATED_ON_HELD_OUT_MODELS**

Recovered candidate integrand (numerical coefficients in the supplied units):

```text
I(k) = (2) * sum(m!=0, (E[m]-E[0])^-1 * real(T[0,m;0,0]))
```

Reference: Symmetric ground-state susceptibility. Units: inverse energy.

Convention: hbar=1; frequency in energy units

Target rule:

```json
{
  "rule": "derivative",
  "order": 2,
  "at": 0.0,
  "steps": [
    0.04,
    0.02,
    0.01
  ],
  "radius": 3,
  "taylor_coefficient": true,
  "atol": 1e-07,
  "rtol": 1e-05,
  "strict": true
}
```

Data mode: **pointwise**. Each row compares a local reference target with local candidate functions.

## Coefficients

| Candidate | Coefficient | Selected | Units of candidate |
|---|---:|:---:|---|
| `sum(m!=0, (E[m]-E[0])^-1 * real(T[0,m;0,0]))` | 2 | yes | energy^-1*momentum^-2 |
| `g[0;0,0]` | 0 | no | momentum^-2 |
| `1.0` | 0 | no | 1 |

## Separate-Hamiltonian validation

Coefficients and options were frozen before validation evaluation. All acceptance tolerances are explicit; target error estimates do not relax them.

| Split / Hamiltonian | Rows | RMSE | Maximum absolute residual | Pass |
|---|---:|---:|---:|:---:|
| training / train_0 | 12 | 6.234e-13 | 1.0971e-12 | True |
| training / train_1 | 12 | 1.0719e-12 | 2.3093e-12 | True |
| training / train_2 | 12 | 4.9967e-13 | 1.0714e-12 | True |
| training / train_3 | 12 | 1.1322e-12 | 2.3112e-12 | True |
| validation / held_out | 17 | 2.0288e-12 | 4.4293e-12 | True |

## Identification diagnostics

Method: stlsq; scaled threshold: 0.001; real coefficients.

Full design rank: 3/3; selected rank: 1/1. Scaled full-design condition number: 10.701375292418932.

Acceptance: abs(residual) <= 1e-07 + 0.0001 * abs(label).

Maximum target error estimate: training 2.3127e-12; validation 3.9015e-12.

Training-only leave-one-Hamiltonian-out sensitivity:

| Omitted training Hamiltonian | Prediction RMSE | Selected candidate indices |
|---|---:|---|
| train_0 | 7.3314e-13 | [0] |
| train_1 | 1.0723e-12 | [0] |
| train_2 | 4.9982e-13 | [0] |
| train_3 | 1.1715e-12 | [0] |

Coefficient standard deviations and selection frequencies across these folds are stored in report.json. These are sensitivity diagnostics, not confidence intervals.

## Scope and limitations

- Finite sampled agreement is evidence for a candidate expression, not an analytic identity or a complete library.
- Some dH matrices use finite differences; vary difference_step and grid separately to assess discretization error.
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

- training: labels 0.027830; features 0.006509.
- validation: labels 0.010006; features 0.002341.
