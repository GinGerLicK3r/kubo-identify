# Return — Q1_2B_NN002, version 1.0

Status: **READY_FOR_REVIEW**. Local completion is not scientific acceptance.
This experiment compared free spectral coefficient functions within the four
fixed Q1 geometric structures. It did not attempt geometric-basis discovery,
symbolic regression, higher-order q response or nonlinear response.

## Measured result

Selected neural checkpoint: `multkan_2207`, chosen only by validation sample error.
All three seeds are retained and reported. Full fresh-test N256 results:

| Model | Equal-case response R | Worst-case response R | C1 relative error | C2 relative error | C3 relative error | C4 absolute RMS | All response <1% | Coefficient criteria |
|---|---:|---:|---:|---:|---:|---:|---|---|
| spline | 0.07470% | 0.09735% | 0.244% | 0.093% | 0.061% | 0.000174163 | PASS | PASS |
| multkan_1103 | 0.19460% | 0.27245% | 6.005% | 1.203% | 0.171% | 0.00132477 | PASS | FAIL |
| multkan_2207 | 0.14623% | 0.17402% | 3.522% | 0.866% | 0.120% | 0.000774255 | PASS | PASS |
| multkan_3301 | 0.19771% | 0.28088% | 9.429% | 1.592% | 0.084% | 0.000679176 | PASS | FAIL |

Coefficient errors use the known source law only after all model freezes.
C1/C2/C3 are aggregated over all 14 fresh cases, including zero-reference cases
in their absolute numerator. C4's reference is zero, so relative error is
undefined. The fixed diagnostic goals are 5% for each nonzero coefficient and
0.01 absolute RMS for C4. Meeting these goals is empirical recovery on this
design, not a uniqueness theorem or proof of an exact formula.

The source expression with the same FD geometry has fresh-case response errors
from 0.10570% to 0.14742%.
Neural seed dispersion: `{"coefficient_std_rms": [0.0017897558016779095, 0.00030873804696045974, 0.0008250911085367561, 0.0005415774650650057], "coefficient_std_relative": [0.05314629022526895, 0.00884322783631373, 0.0008250911085367561, null], "definition": "RMS population standard deviation across all three frozen seeds on full fresh-test grids; not a calibrated confidence interval"}`.
Finite spline conditioning: `{"parameters": 512, "unregularized_rank": 459, "rank_relative_tolerance": 1e-10, "unregularized_condition": 1.365744900279181e+17, "eigenvalue_minimum": 5.133548466109056e-17, "eigenvalue_maximum": 7.011117637924455, "note": "Conditioning of the finite spline representation; regularization does not prove unique physical functions"}`.
Rank deficiency/regularization and finite-difference feature error remain
separate issues even if response errors are small.

## Fixed design and independent labels

Reuse: six hash-verified NN001 H1-H6 full datasets; no NN001 fit or old scientific
evaluator was rerun. Controlled additions: four training geometry families at
s=0.8 and 1.2, one validation family at s=1.0, and two newly reserved geometry
families at s=0.95 and 1.1. Each family/scale has zero tilt, opposite x tilts,
opposite y tilts, and opposite mixed tilts. Geometry siblings remain in their
assigned split. Training/validation base geometries were already exposed;
F7/F8 are new geometry families. All 14 F7/F8 outcomes are now exposed forever.

There are 60 training cases (56 new plus 4 reused), 9 validation cases (7 new
plus 2 reused), and 14 fresh cases. The fixed Hamiltonian parameters and exact
sample indices are returned. Each new label is evaluated by the independent
matrix Kubo derivative, not from the source geometric identity. Eigenvectors
are reused under scalar-I shifts and positive rescalings, checking the actual
eigenvalue equation for every case. Exactly 9 diagonalizations
were made: seven N256 geometry bases and two N128 refinement bases. There were
77 new full-grid case-label evaluations. Existing
validated numerical geometry was reused for five matching families after an
independent numerical-projector comparison.

All fits use raw Delta/Sx/Sy and the fixed FD geometry. No inverse-gap feature,
source coefficient target, analytical geometry input, imposed linear tilt
factorization, momentum coordinate or Hamiltonian-ID input is supplied.
Training uses 512 fixed points per case, with equal-case normalized pointwise
MSE plus equally normalized opposite-tilt difference MSE (24 training pairs).
Checkpoint/regularization selection uses 1024 fixed points per validation case.
After freezes, all validation and fresh-test cases use the full 65,536-point grid.
Training diagnostics use 1024 points and are explicitly labeled, not presented
as full-grid training accuracy. Three-seed dispersion is not a calibrated
uncertainty interval. No isolated comparison of the new data design versus the
new architecture is claimed; both changed relative to NN001.

## Models and optimization

Spline: cubic tensor-product basis with 8/4/4 basis functions for Delta/Sx/Sy,
four coefficient functions (512 parameters); three prescribed smoothness
strengths with a small positive ridge floor. Solve the linear regularized
normal equations and check stationarity. This uses generic polynomial pieces,
not prescribed physical energy shapes. Selected smoothness:
`0.01`. All candidate results are in metrics.json.

Neural: a local bounded spline MultKAN implementation in installed PyTorch,
not a claim of running or reproducing pykan. Learned cubic spline edges plus
linear residual edges feed eight summed subnodes, tanh bounds, four direct nodes
and two product nodes; a second spline layer outputs four coefficients.
Each function can depend on all three spectral inputs. Three fixed seeds:
1103, 2207, 3301. Up to 5000 Adam steps and a fixed L-BFGS phase per seed, with
a cooperative 48-second optimization window. The task runner enforces the hard
aggregate/command limits; loop-level timing can exceed its window by a current
operation. Exact step/closure counts, stops and times:

```json
[
  {
    "name": "multkan_1103",
    "seed": 1103,
    "adam_steps": 5000,
    "lbfgs_closures": 90,
    "seconds": 45.23927900000126,
    "best_validation_score": 0.002455268264665397,
    "best_stage": "lbfgs",
    "stop": "fixed_iteration_limit",
    "parameters": 444
  },
  {
    "name": "multkan_2207",
    "seed": 2207,
    "adam_steps": 5000,
    "lbfgs_closures": 92,
    "seconds": 45.23542589999852,
    "best_validation_score": 0.0017154068699287725,
    "best_stage": "lbfgs",
    "stop": "fixed_iteration_limit",
    "parameters": 444
  },
  {
    "name": "multkan_3301",
    "seed": 3301,
    "adam_steps": 5000,
    "lbfgs_closures": 88,
    "seconds": 46.02101880000555,
    "best_validation_score": 0.002402160181878815,
    "best_stage": "lbfgs",
    "stop": "fixed_iteration_limit",
    "parameters": 444
  }
]
```

Input scaling uses training samples only, with a 10% domain margin. The neural
spline branches clamp beyond their domain while retaining linear residuals;
the spline baseline extrapolates its boundary polynomial. Full-case input
out-of-domain fractions are reported, so any such limitation remains visible.

## Verification and failures

Original science-runner status `FAILED`; 1115
numerical/implementation checks passed; 0 required
checks failed. The initial unittest batch passed 7 of 8 tests. Its remaining
static test incorrectly searched for the substring `source_coefficients` and
matched the metadata keyword `source_coefficients_used=False`. This exact failed
output is retained. A separate accounted stdlib-only source audit passed all
4 tests, checked executable AST calls/imports, verified the original NN001
cache hashes, and verified immutable scientific source, weights and chronology.
The current static test now inspects executable calls. No physics, fitting,
prediction or scientific test batch was rerun. Both the original executed test
and its later correction are returned separately. The initial runner failure
is not erased or relabeled as an initially passing eight-test batch.
Tests cover Torch splines against independent SciPy splines, partition of unity,
autograd and geometric-head gradients, Kubo contraction checks, gaps/occupations,
projector-metric accuracy, N128/N256 refinement, gauge tests, checkpoint reload,
training-only normalization, freeze/exposure chronology, full fresh prediction
errors, and unchanged prior evidence. Every scientific goal flag is preserved
even when the software tests pass. No post-test retraining was performed.
Stop reason: `None`.

The initial read-only lookup of addendum/charter under workflow/ was absent;
the actual starter-kit files were located and read before implementation.
No calculation depended on those failed path lookups.

## Actual execution and accounting

Executed from the canonical repository in PowerShell:

```powershell
& 'C:\Users\goose\AppData\Local\Programs\Python\Python313\python.exe' -B scripts\run_task.py --task Q1_2B_NN002 --phase controls
& 'C:\Users\goose\AppData\Local\Programs\Python\Python313\python.exe' -B scripts\run_task.py --task Q1_2B_NN002 --phase science
& 'C:\Users\goose\AppData\Local\Programs\Python\Python313\python.exe' -B scripts\run_task.py --task Q1_2B_NN002 --phase audit
```

These are recorded reproduction commands, not instructions to rerun exposed
tests in the current ledger. The live runner refuses duplicate valid evidence.
New task consumption: **186.893017/300 seconds**. Prior project consumption:
119.132121 seconds. Updated project:
**306.025138/600 seconds**, leaving 293.974862 seconds. No reset.
The configured science command limit is 295 seconds. Controls, failed attempts,
tests and plots count; editing/packaging and unmeasurable AI usage are separate.
CPU only; two numerical threads, one worker; Windows Job containment and timeout.
No dependency installation, paid service or external training API was used.

## Artifacts and interpretation

The return includes metrics, all 83 sampled datasets, numeric model checkpoints,
coefficient samples, configuration, exact executed source, source hashes,
provenance, test output, commands, state and cumulative ledger. Full new labels,
base eigenvectors/geometry and full validation/test predictions remain locally
with paths and hashes in cache_manifest.json. No scientific arrays are rebuilt
by packaging. Existing sparse and NN001 results remain immutable.

![Response errors](response_comparison.png)
![Coefficient functions](coefficient_comparison.png)
![Training histories](training_history.png)

The next scientific decision should use coefficient errors and seed stability
alongside response errors. Accurate but seed-dependent coefficients indicate
remaining ambiguity. Stable accurate functions would justify a separately
authorized symbolic-regression task. This return starts no next experiment.
