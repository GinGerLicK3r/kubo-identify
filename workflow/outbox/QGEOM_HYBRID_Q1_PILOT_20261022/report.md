# QGEOM_HYBRID_Q1_PILOT_20261022: combined-method comparison

Status: **COMPARISON_COMPLETE_READY_FOR_REVIEW**. Implementation and the fixed
pilot passed. This is a controlled Q1 comparison, not universal scientific
acceptance, an analytical proof, or authorization for another experiment.

## Implemented

Four attributed generic modules were ported from Phu's commit
82601666d111b70e87805df7a5553cbe5b177708: projector/energy jets, projector-trace
forms, and the interband/intraband candidate grammars. Their mathematical source
is unchanged. The new factorization bridge separates supplied energy products
from pure geometry without dividing by geometric values. It supports zero and
constant geometry, maps fitted constants into coefficient tables, and connects
to the existing tomography and smooth-learner representations.

The Q1 adapter uses our independent microscopic Kubo label implementation. All
previous scientific source files, archived outcomes, failures and task records
are preserved. No colleague study runner/fitting fallback or whole branch was
merged. The generic jet engine is multiband; the supplied grammars remain scoped
to the colleague's two-band, two-dimensional studies.

## Frozen comparison

H=(Sx sin kx+Sy sin ky)/2 I + Delta/2 n(k).sigma, evaluated at k=(0,0).
Raw domain: Delta in [1.5,4.5], Sx,Sy in [-0.6,0.6]. These are periodic,
noncrossing constant-gap models. TRAIN/validation/test contain 144/72/72 distinct
spectra. I01-I08 provide eight geometric probes; I09-I12 are additional exposed
geometry controls. All textures were already exposed by ID001. This does not
constitute fresh Hamiltonian-family validation or arbitrary-momentum validation.

Both arms receive identical microscopic labels and analytic geometry. Arm A fits
the known 12-term dictionary with LASSO plus OLS refitting. Arm B first measures
four coefficients by overdetermined tomography, then fits cubic tensor splines
in all three raw coordinates for every output. It receives no inverse-gap
feature, oracle dependency assignment, fixed constant/zero channel or analytic
coefficient teacher. Three fixed regularization values are compared on validation.
The coefficient identity is used only for diagnostics after both models freeze.

| Measured result | Supplied dictionary | Raw-coordinate spline hybrid |
|---|---:|---:|
| Worst relative response error, all 864 test labels | 1.1345135214394224e-15 | 4.650976246957529e-4 (0.04651%) |
| Worst relative response error, I09-I12 controls | 1.0005016006058543e-15 | 3.672396881763185e-4 (0.03672%) |
| Nonconstant coefficient relative error | approximately 1e-15 | 4.71354449936e-4 each |
| Constant coefficient absolute RMS error | 2.22e-16 | 9.42e-16 |
| Zero coefficient absolute RMS error | 0 | 2.80e-16 |
| Learned parameters | 3 selected constants from 12 candidates | 448 spline parameters |

The sparse support is [0,3,7], with unrounded coefficients approximately
(1,-1,-1). Tomography has maximum condition number 9.029686005760253 and maximum
relative reconstruction residual 2.092970702738534e-15. Both four-probe subsets
passed their rank, conditioning and consistency gates. Test labels were generated
only after PREDICTOR_FREEZE.json and a durable exposure record. Frozen model hashes
remain unchanged; serialization agrees and out-of-domain prediction is rejected.

All 14 focused tests passed, including exact complex three-band projector
derivatives through order five, gauge invariance, existing low-order agreement,
library rules and factorization. All 128 pilot correctness checks and four
declared outcome gates passed. There was no failed run, repair or changed gate.
The independent finite-q errors were 9.31756e-8 and 2.32930e-8 under step halving;
the 1e-15 regression residual is not independent physical accuracy at that precision.

## Interpretation

The prescribed dictionary is more compact and precise when it contains the
correct functional family. The hybrid is more flexible with respect to unknown
energy dependence; this experiment establishes accurate in-domain interpolation,
not extrapolation or automatic discovery of all geometric structures. High-order
grammar growth, linear dependencies and the need to match all relevant energy
derivatives remain. The same spline need not generalize beyond its declared box.
No new neural network, high-order response fit, symbolic distillation or
Brillouin-zone integral was computed. Historical finite-difference/NN results are
context, not a matched causal comparison. See docs/HYBRID_METHODS.md for the full
implementation map, comparison and future architecture assessment.

## Reproduction and accounting

Actually executed from the canonical repository:

```powershell
& 'C:/Users/goose/AppData/Local/Programs/Python/Python313/python.exe' -B scripts/run_framework_checks.py --task QGEOM_HYBRID_Q1_PILOT_20261022 --timeout 20 unit-checks-01 scripts/check_hybrid_methods.py
& 'C:/Users/goose/AppData/Local/Programs/Python/Python313/python.exe' -B scripts/run_framework_checks.py --task QGEOM_HYBRID_Q1_PILOT_20261022 --timeout 25 comparison-01 scripts/run_hybrid_comparison.py
```

Python 3.13.1, NumPy 2.2.2, SciPy 1.15.3; two CPU threads, one worker. Matplotlib
was already available; comparison.png/pdf were produced and the PNG inspected.
No dependency was installed. Numerical/test subprocess use: **7.182089400012 s** of
the chosen 60-second task cap. Cumulative use: **1136.739739200200/1200 s**;
remaining **63.260260799800 s**. The ledger is appended,
never reset. The prior active scientific task and review status are preserved.

The task is now closed. Commands above are execution records; further execution
needs separate authorization within the live budget. Do not replace live state
with the packet snapshots. The return contains configurations, commands/logs,
models, development/test arrays, diagnostics, figure, executed source, source diff,
hash manifests and state/ledger snapshots. The local branch is
feature/hybrid-geometry-learning-2026-10-22; no GitHub push is part of this task.
