# Archived pre-refactor README

Historical narrative retained below; publication links and repository-relative links were updated for the code-only repository. Exposure/status statements describe their original task, not current authorization. Consult workflow/state.json and the current README.

# Two-band Kubo-to-geometry machine learning

This is the user's **machine learning program**: the Q1_2B experiment based on
the Nguyen-Kozii conductivity manuscript. It learns a sparse geometric expression
from independently calculated two-band Kubo data. The GitHub repository keeps
its existing name, `GinGerLicK3r/kubo-identify`; the Python package is `qgeom`.

The preserved sparse baseline below now has a separate, explicitly requested
[neural coefficient-function pilot](NEURAL_PILOT.md). Its network receives
raw Delta, Sx and Sy, and learns four coefficient functions without supplied
inverse-gap features. The first frozen neural test errors are **2.23% and 1.73%**;
the 1% target was not met. Post-training symbolic fitting suggests the expected
Sx/Delta and -Sy/Delta structures but does not establish reliable coefficient
recovery. See its [report](../workflow/outbox/Q1_2B_NN001/report.md) and
[return-archive index](../workflow/ARTIFACT_INDEX.json).

## Physics and learned expression

Use a gapped two-dimensional two-band Hamiltonian `H(k) = d0(k) I + d(k).sigma`,
with the valence band full, conduction band empty, `mu = 0`, and `e = hbar = a = 1`.
The target is `Y_K = (1/i) dK_S/dq_x | q=0`, where `K_S = (K_xy + K_yx)/2`
is the note's **reduced static interband paramagnetic kernel**. This is not the
complete symmetric conductivity or a nonzero linear-q Hall signal.

Independent projector differences supply geometry; energy-dependent weights
combine with four metric/derivative blocks to form 12 candidate columns.
LASSO selects support, then ordinary least squares refits its coefficients.
There is no neural network in this completed **sparse baseline**. The later
neural pilot and its distinct results are documented separately above.

The measured expression, frozen before the final test, is

```text
Y_ML =  1.0006995085712065 (Sx/Delta) gxy
       -1.000450142878902  (Sy/Delta) gxx
       -1.0014363221717797 partial_x gxy
Delta = epsilon_C - epsilon_V
Si = partial_i epsilon_V + partial_i epsilon_C
```

The manuscript comparison is `(Sx/Delta) gxy - (Sy/Delta) gxx - partial_x gxy`.
It is used after selection; it does not generate the Kubo labels or fix the fit.

| Split | Hamiltonians | Mesh per model | Relative L2 error |
|---|---|---|---|
| Training | H1-H4 | 256 x 256 | 0.0849%-0.1415% |
| Validation used for selection | H5 / H6 | 256 x 256 | 0.108976% / 0.079907% |
| Frozen final test | H7 / H8 | 256 x 256 | 0.0800653% / 0.100702% |

T001-T005 have scoped acceptance. T006 passes its prescribed numerical criteria
and awaits scientific review. H1-H8 are all exposed; new tuning needs new tests.

Read the [two-band code and evidence guide](../deliverables/q1_two_band/README.md)
for the implementation, sparse-model architecture, frozen results, and usage.
The six-page physics supplement and its build sources remain local publication
materials, outside the code repository.

## Run on this computer

The subsequent [controlled spline/MultKAN comparison](FUNCTION_COMPARISON.md)
learns spectral coefficient functions without supplied inverse-gap features.
Its frozen fresh-test response errors are 0.0747% for the spline and 0.1462% for
the validation-selected neural model. Neural coefficient recovery remains seed
dependent. The [NN002 report](../workflow/outbox/Q1_2B_NN002/report.md) preserves all
results, the corrected static-test audit, and the cumulative 300-second task
accounting. This is a separate pilot; the sparse-model supplement is unchanged.

The later [matched-spectrum identifiability pilot](ISOSPECTRAL_IDENTIFIABILITY.md)
separates the spectral inputs from eigenstate geometry. Direct coefficient
recovery gives 0.06527% aggregate response error on four new geometry families;
its median geometric condition number is 4.66 versus 772.8 for narrow controls.
It returns sampled coefficient tables, not another trained neural network.
See the [ID001 report](../workflow/outbox/Q1_2B_ID001/report.md) for refinement,
limitations, and the preserved cumulative budget.

The user-supplied [Mitscherling DC benchmark](MITSCHERLING_DC.md) adds a
separate homogeneous, finite-broadening longitudinal response to the same
repository. Raw matrix Kubo labels and independent spectral/projector features
produce a frozen four-term empirical formula. All twelve final-test blocks
pass 1%, with 0.1088% aggregate error; grid-refinement sensitivity remains.
The paper's final formula was not used or compared locally. The
[example](../examples/mitscherling_dc_metric/README.md) documents the reusable APIs.

The subsequent [spectral-projector backend intervention](SPECTRAL_PROJECTOR_BACKEND.md)
reuses those labels and replaces only the metric construction. The old D1
coefficient collapses to floating-point zero in the forced old-support refit;
the selected model reaches roundoff-scale validation error. Its five-term
support includes two coefficients around 1e-13, which are retained as selected.
This supports finite-difference compensation, without proving an exact minimal
formula. M5/M6 are previously exposed diagnostics. The
[T002 return](../workflow/outbox/MITS_DC_T002/report.md) preserves the full results.

The new [smooth coefficient discovery layer](SMOOTH_COEFFICIENT_DISCOVERY.md)
learns generic spectral functions from raw coordinates with cubic splines and
whole-channel sparsity. It is the primary functional-discovery method; the
sparse energy-library workflow remains available as a baseline. Its fixed
T003 benchmark failed validation (335.8% aggregate relative error), so no model
was frozen and M7/M8 remain reserved. The
[T003 report](../workflow/outbox/MITS_DC_T003/report.md) preserves the failed fits,
passing implementation checks, and unchanged experimental settings.

```powershell
Set-Location "D:\Machine Learning And Quantum Geometry\quantum_geometry_discovery"
$qgeomPython = "C:\Users\goose\AppData\Local\Programs\Python\Python313\python.exe"
$env:PYTHONPATH = "$PWD\src"
$env:PYTHONDONTWRITEBYTECODE = "1"
$env:OPENBLAS_NUM_THREADS = "1"
$env:OMP_NUM_THREADS = "1"
& $qgeomPython -m qgeom summary
& $qgeomPython -m qgeom verify
& $qgeomPython -m unittest discover -s tests -p test_evidence.py -v
```

`summary` displays the saved sparse model and split results. `verify` checks frozen
packet hashes, recomputes residuals from saved sufficient statistics, checks
saved witness predictions and retained source definitions, and reports current
exposure. Neither command solves Hamiltonians, fits coefficients, or alters
the scientific record. The repository checkout is needed to locate its evidence;
use `--root PATH` when running from elsewhere.

Elsewhere use Python 3.10+ with NumPy 1.24+, then `python -m pip install -e .`
from this checkout. The equivalent command is `qgeom summary --root PATH`.

## Source and evidence

- `src/qgeom/q1_kernel.py`: direct matrix Kubo labels.
- `q1_discovery_model.py`: the fixed two-band Hamiltonian family.
- `q1_geometry.py`, `q1_discovery_geometry.py`: numerical projector geometry and 12 columns.
- `q1_discovery_fit.py`: LASSO coordinate descent and OLS support refits.
- `workflow/outbox/Q1_2B_T005/SELECTION_FREEZE.json`: selected coefficients.
- `workflow/outbox/Q1_2B_T006/`: frozen final-test results.
- `workflow/inbox/Q1_2B_restart/source/`: the colleague's manuscript.
- `docs/PHYSICS.md`: full definitions, conventions, and numerical protocol.

Historical `scripts/prepare_q1*.py`, `package_q1*.py`, and `tests/test_q1*.py`
belong to completed, individually authorized tickets. Their guards deliberately
prevent replay over existing evidence. Do not bypass them or run unrestricted
test discovery. A new scientific experiment requires a new explicit request.

The former generic susceptibility/STLSQ package and optical-absorption workflow
were removed from the active tree on 2026-10-16. Original Git history and frozen
Q1 packets remain intact. See `docs/CLEANUP.md` for the scope and verification.

## Latest DC coefficient-function revision

MITS_DC_T003R implements generic local-jet coefficient tomography followed by
a smooth coefficient-table spline. Tomography passed; the fixed functional fit
FAILED C_plus validation (1.072816570% against <1%). There is no accepted
coefficient-function freeze. Reserved spectral targets and M7/M8 remain unexposed.
See [the method and limits](COEFFICIENT_TOMOGRAPHY.md) and
[the complete return](../workflow/outbox/MITS_DC_T003R/report.md). Preserve the
failed result; no further experiment is authorized.

## Latest dependency-selection revision

MITS_DC_T003R2 automatically selected which raw energies each coefficient uses.
Validation and the reserved spectral coefficient test passed, but frozen M7/M8
response prediction FAILED: 57.70755% equal-block RMS and nine failing blocks.
The two intermediate freezes are preserved; M7/M8 and the spectral-final points
are now exposed. See [method and limits](SPECTRAL_DEPENDENCY_SELECTION.md)
and [the return](../workflow/outbox/MITS_DC_T003R2/report.md). No next task is authorized.

## Latest continuous-domain revision

MITS_DC_T003R3 passed continuous coefficient validation and all ten fresh
M9/M10 response blocks: **0.205864% equal-block RMS**, **0.384592% worst block**.
Generic LOG_POSITIVE targets were validation-selected for all three spline
functions, with measured-support guards. See [method and limits](CONTINUOUS_COEFFICIENT_FUNCTIONS.md)
and [the return](../workflow/outbox/MITS_DC_T003R3/report.md). Scientific review is
pending; M9/M10 and the continuous-final points are now exposed. No next task
is authorized. Prior failed returns remain preserved.
