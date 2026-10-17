# Controlled spectral-function comparison — Q1_2B_NN002

Wen authorized the recommended spline/MultKAN comparison with a 300-second
aggregate calculation ceiling on 2026-10-16. It completed on 2026-10-17 and is
READY_FOR_REVIEW. The sparse baseline and the negative NN001 pilot are preserved.

The functions are learned from raw `(Delta,Sx,Sy)`, multiplying the same four
numerical geometric features. No inverse-gap feature, energy-power library,
known coefficient teacher, analytical metric input or imposed tilt factorization
enters training. The source law is inspected after every model is frozen.

## Design

The experiment reuses the six valid NN001 H1-H6 caches and adds 77 controlled
Hamiltonians. Four training geometries have two positive gap scales and seven
tilts each. One validation geometry and two fresh geometries have seven tilts
each. All siblings remain in their assigned split. There are 60 training,
9 validation and 14 fresh-test cases in total. The fresh cases represent two
independent geometry families, not fourteen independent geometries.

Training uses 512 fixed points per Hamiltonian, equal-case normalized squared
loss and a normalized loss on opposite-tilt response differences. Validation
selects on 1024 fixed points per case. Final validation/fresh-test diagnostics
use complete N256 grids. Source coefficient values never select a model.

The spline model uses generic cubic tensor-product basis functions, with three
predeclared smoothness penalties. The neural model is a small local bounded
spline MultKAN implementation using PyTorch, not the external pykan package.
It has 444 parameters, learned univariate spline edges, sums, two products and
tanh-bounded hidden subnodes. Three seeds each completed 5000 Adam updates and
the prescribed L-BFGS phase. All seeds are retained.

## Frozen fresh-test findings

| Model | Aggregate response error | Worst case | C1 error | C2 error | C3 error | C4 absolute RMS |
|---|---:|---:|---:|---:|---:|---:|
| Spline | 0.07470% | 0.09735% | 0.2440% | 0.0930% | 0.0608% | 0.0001742 |
| MultKAN 1103 | 0.19460% | 0.27245% | 6.0045% | 1.2029% | 0.1706% | 0.0013248 |
| MultKAN 2207 (validation-selected) | 0.14623% | 0.17402% | 3.5222% | 0.8662% | 0.1201% | 0.0007743 |
| MultKAN 3301 | 0.19771% | 0.28088% | 9.4285% | 1.5923% | 0.0837% | 0.0006792 |

Response aggregation is the RMS of per-case relative L2 errors. Coefficient
errors are relative L2 across all fresh points, with absolute errors from
zero-reference cases retained in the numerator. C4 has zero source coefficient
and therefore has no defined relative error.

All models meet the fixed 1% response criterion on every fresh case. The spline
and validation-selected seed meet the fixed coefficient diagnostics (5% for
C1-C3 and 0.01 absolute RMS for C4). The other two neural seeds fail C1 recovery.
C1 dispersion across the three seeds is 5.31% of its source RMS. The finite
spline design has effective rank 459/512 at relative eigenvalue threshold 1e-10;
regularization is material. These findings favor the spline for this experiment
and show that neural coefficient recovery still depends on initialization.

This is numerical function recovery on the prescribed domain, not discovery
of an exact symbolic equation or a uniqueness proof. Both data design and
architecture changed from NN001, so the improvement cannot be assigned solely
to MultKAN. No symbolic-regression or higher-order experiment was started.

## Verification and use

The original batch completed all physics/training and passed seven of eight
software tests. A text-only no-teacher check falsely matched the metadata name
`source_coefficients_used=False`. Its failed log remains intact. The corrected
structural AST audit passed four checks without repeating any calculation,
training or prediction. The exact original source and later test correction
are distinguished in the return.

- [Full report](../workflow/outbox/Q1_2B_NN002/report.md)
- [Machine-readable results](../workflow/outbox/Q1_2B_NN002/metrics.json)
- [Return package](../workflow/outbox/Q1_2B_NN002_return.zip)
- [Fixed experiment configuration](../configs/Q1_2B_NN002.json)
- [Function models](../src/qgeom/q1_function_model.py)

The actual commands were `scripts/run_task.py --task Q1_2B_NN002 --phase controls`,
then `--phase science`, then `--phase audit`, using the configured Python 3.13
executable. They are completed historical commands; do not bypass the runner
to replay an exposed experiment. Full new labels, numerical family bases and
validation/test predictions are retained locally with hashes in the report's
cache manifest. Sample datasets and numeric checkpoints are in the return ZIP.

![Response comparison](../workflow/outbox/Q1_2B_NN002/response_comparison.png)
![Coefficient comparison](../workflow/outbox/Q1_2B_NN002/coefficient_comparison.png)
