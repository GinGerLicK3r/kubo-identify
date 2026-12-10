# OPTICAL_T002: continuous optical coefficients

## Subsequent OPTICAL_T003 exposed-data method development

The generic rational/Shepard extension is implemented. The bounded comparison
**FAILED** its exposed-development targets; no method was nominated. The return
is `workflow/outbox/OPTICAL_T003_METHOD_DEV_return.zip`.

This study reused only the saved 736-row T002R TRAIN and 128-row exposed
DEVELOPMENT tables. It did not calculate Kubo labels, geometric structures,
tomography or fresh Hamiltonians. All reserved spectra, independent jets and
OPT_F1/OPT_F2 remain sealed. Earlier failures and artifacts are unchanged.

The fixed pool contained eight Chebyshev-numerator/positive-Bernstein-denominator
rational models and six positive-weight Shepard models. Rational candidates
used the two prescribed degree pairs, two ridge strengths and both output
transforms, with exactly two bounded weighted solves each. Shepard used every
TRAIN center and the three prescribed widths. Both reuse the existing chart
once and restore TRAIN-only output scales. Denominator positivity is guaranteed
by the model construction; it does not guarantee approximation accuracy.

| Exposed-development Hall comparator | Maximum response error | Equal-spectrum RMS |
|---|---:|---:|
| Unchanged 16x28 IDENTITY spline | 2.134958% | 0.306150% |
| Best new rational: A2, LOG_FIXED_SIGN, ridge 1e-6 | **8.029332%** | **1.797662%** |
| Best Shepard: LOG_FIXED_SIGN, rho 0.05 | 163.963711% | 32.485925% |
| Required development target | <0.8% | <0.4% |

All ten synthetic/integrity tests, both saved spline comparator checks and all
16 rational solver executions passed. All 14 models produced finite values
on the exposed table and 2,748 predetermined diagnostic points, retained
positive denominators, enforced raw bounds, and roundtripped with zero measured
prediction discrepancy. These implementation properties did not produce an
accurate Hall approximation. Every large error and all 1,792 candidate/spectrum
response rows are retained; no candidate path was extended after inspection.

The unchanged longitudinal spline remains a read-only partial control. Earlier
raw Q1/DC/Xiang/optical fixture results were reused by source/evidence hashes,
not rerun, to respect the explicit zero-Kubo rule. Only the two exposed NPZ roles
are accepted by the development loader; negative access tests passed.

Five accounted commands used 12.540964499930851 seconds. Cumulative use is
662.9472033001203/900 seconds, leaving 237.0527966998797 seconds. The scientific
STOP closes this task; remaining time does not authorize another method or test.
No result here is fresh validation, accepted optical discovery or an exact
formula. The next step is advisor review of the approximation assumptions.

For inspecting a returned diagnostic model (not a new executed test):

```python
from qgeom.discovery.rational_coeff import PositiveBernsteinRationalCoefficient

model = PositiveBernsteinRationalCoefficient.load(
    "workflow/outbox/OPTICAL_T003_METHOD_DEV/models/"
    "rational_A2_LOG_FIXED_SIGN_ridge1e-06.json"
)
values = model.predict({"Delta": [2.4], "omega": [0.8], "eta": 0.12})
```

This model failed development targets and must not be used to open sealed tests.

## Subsequent OPTICAL_T002R robust revision

The separately authorized v1.0 revision is implemented and **FAILED** its fresh
validation gate. Its return is `workflow/outbox/OPTICAL_T002R_return.zip`.
The original T002 result below and every original evidence file remain unchanged.

T002R pools the original 416 TRAIN and 96 VALIDATION spectra as exposed training
data, adding exactly 224 new points. It freezes 128 fresh validation and 96 new
reserved points before computing labels. The old 96 reserved points are excluded
from training and selection. Activity is recomputed from all 736 TRAIN rows;
it again identifies g_xx for the longitudinal target and Omega_xy for Hall.

The shared response evaluator and reranking hook test the prescribed 12x20,
14x24 and 16x28 cubic spline resolutions, three penalties and two transforms:
18 candidates per active coefficient, 36 total. The optimizer, raw optical
kernel, geometry, chart, and sealed final-model definitions are unchanged.
Worst-case validation response error must be <0.8%, and equal-spectrum RMS <0.4%.

| Fresh validation result | Longitudinal | Hall |
|---|---:|---:|
| Passing candidates | 6 / 18 | **0 / 18** |
| Smallest maximum response error | 0.129664% | **2.134958%** |
| RMS for that candidate | 0.041836% | 0.306150% |
| Basis | 12x20 | 16x28 |
| Transform | LOG_FIXED_SIGN | IDENTITY |
| Penalty | 1e-9 | 1e-7 |

The Hall row is the best rejected diagnostic candidate, not an accepted model.
It fails at four of 128 spectra. Its coefficient aggregate L2 is 0.178802% and
q95 is 0.571792%, illustrating why those statistics alone do not enforce a
uniform response limit. Every candidate and every validation response error
is retained. No threshold, sampling rule, basis or penalty was changed.

All nine generic implementation/regression tests and all 704 newly measured
target/spectrum tomography cases passed. No new selection or continuous-function
freeze exists. The 96 new reserved spectra, independent bank's 24 probes and
OPT_F1/OPT_F2 remain unopened. New TRAIN/VALIDATION data are now exposed.
The later-stage implementation is present but its numerical execution is gated
off by this failure.

Six accounted commands consumed 14.083032400056254 seconds out of the task's
120-second ceiling. Cumulative use is 650.4062388001895/900 seconds, leaving
249.5937611998105 seconds. No repair, extra experiment, source-answer comparison,
symbolic step, dependency installation or GitHub update occurred. Review is the
next action; unused budget is not authorization to retune.

## Historical OPTICAL_T002 result

The implementation is complete; the bounded experiment **FAILED** its
fresh-geometry transfer gate and stopped before periodic Hamiltonian tests.
The full report, models, arrays, diagnostics, tests and provenance are in
`workflow/outbox/OPTICAL_T002_return.zip`.

The existing optical Kubo labels and all six structural channels are unchanged.
The common tomography solver measures coefficients at 416 training, 96 validation
and 96 reserved spectral points. A reusable affine/asinh chart conditions raw
gap and frequency. The existing spline fitter now supports a training-selected
fixed-sign logarithmic target transform, preserving legacy model loading.
The chart, knots, noise rules, activity decisions and model selection were
frozen before their respective reserved data were opened.

Training selected g_xx for the longitudinal target and Omega_xy for the Hall
target; the other ten target/channel pairs remain in all diagnostics. Both
active functions selected LOG_FIXED_SIGN, with penalties 1e-9 and 1e-7.

| Measured relative error | Longitudinal g_xx | Hall Omega_xy |
|---|---:|---:|
| Validation coefficient L2 | 0.461799% | 0.356019% |
| Validation coefficient q95 | 0.189257% | 3.975979% |
| Reserved coefficient L2 | 0.135715% | 0.152129% |
| Reserved coefficient q95 | 0.142827% | 3.717211% |
| Worst of eight fresh-jet response L2 values | **1.047244%** | 0.956497% |

One of 16 target/spectrum fresh-jet blocks failed the unchanged strict 1% limit:
`real_absorptive_xx`, `spectral_final_073`, gap 2.3749337181448937 and frequency
2.2711314004659653. L2 and q95 coefficient gates do not bound maximum local
error; their success does not imply success of every response block.

Ten generic integrity/regression tests passed. All 1,228 six-channel tomography
cases passed rank, conditioning, reconstruction and subset-stability gates.
All rejected fits, including an ill-conditioned zero-penalty fit and a
nonfinite Hall log candidate, are retained. No setting was changed after the results were obtained.

`OPTICAL_FUNCTION_SELECTION_FREEZE.json` records the validation-selected models.
It is retained evidence of an unsuccessful transfer experiment, not an accepted
`functional_learned` model. There is no continuous-function freeze. All 96
spectral-final points and eight independent-jet probes are exposed for future
work; OPT_F1/OPT_F2 eigenvalues, features and responses remain unopened.

For inspection, the prediction API accepts raw variables and enforces the
declared domain and fixed broadening internally:

```python
from pathlib import Path
from qgeom.validation.freeze import require_frozen_record
from qgeom.benchmarks.optical_tensor.functional_learning import predict_coefficients

packet = Path("workflow/outbox/OPTICAL_T002")
selection = require_frozen_record(packet / "OPTICAL_FUNCTION_SELECTION_FREEZE.json")
coefficients = predict_coefficients(
    selection, "real_absorptive_xx",
    {"Delta": [2.4, 3.4], "omega": [0.8, 1.0], "eta": 0.12},
)
# Shape (2, 6), in the original six-channel order.
```

This is an API illustration, not an additional executed experiment. The same
prediction path was executed in the saved spectral/fresh-jet tests; the generic
saved-model roundtrip was tested separately. Do not use these models to open
the gated periodic data or claim an exact formula.

The user added 300 seconds to the cumulative allocation, raising its ceiling
from 600 to 900 seconds. The tighter 75-second task and 25-second command caps
were retained. Four commands consumed 48.22833600000013 seconds including
startup/imports; cumulative use is 636.3232064001332 seconds, leaving
263.6767935998668 seconds. Unused budget does not authorize another experiment.
No source-answer comparison, symbolic regression, neural training, dependency
installation, GitHub push or merge occurred.
# Subsequent symbolic checkpoint

OPTICAL_SYMBOLIC_T001 identified C_L and C_H independently from the saved
tomography tables using raw-variable rational reconstruction. Both were frozen
before prospective evaluation, and all 260 reserved response blocks passed
1e-6. The worst periodic error was 7.80818e-10. The previously sealed T002R
spectra, independent jets and OPT_F1/OPT_F2 are therefore now exposed. This does
not revise any earlier spline/rational-approximation failure. See
[OPTICAL_SYMBOLIC_DISCOVERY.md](OPTICAL_SYMBOLIC_DISCOVERY.md) and the separate
symbolic return for formulas, candidate diagnostics and limitations.

