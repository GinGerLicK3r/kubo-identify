# MITS_DC_T003 return — version 1.0

Status: **FAILED — no acceptable validation model.** The generic smooth
coefficient implementation is complete, but this fixed benchmark does not
meet the scientific accuracy requirement. No final selection was frozen.
M7/M8 response/features remain uncomputed and reserved. Stop for review.

## Result

The best post-group refit has equal-condition RMS validation relative L2
**335.783926%** (fraction
3.35783925583), with worst block
**723.747948%**. Every M4 block
must be below **1%**. None of the three support refits is acceptable.
The selected smoothness is **lambda_s=1e-05**; no final
lambda_g, active-channel set, or coefficient surface was selected.

All seven smoothness fits and 17 group-path points converged. This is an
accuracy failure despite successful solver and geometry checks, not a timeout
or a KKT failure. The fixed setup was not changed to improve the result.
There is no claim of numerical functional recovery, exact formula discovery,
source blindness, or analytical proof.

The user's instruction to implement the supplied handoff authorizes T003 only.
The attachment supplies the numerical specification and information boundary;
its acceptance wording does not itself promote prior checkpoints. Historical
starter-kit observable/finite-difference restrictions are superseded for this
task by its explicit DC/spectral-projector specification. Prior baselines and
evidence remain intact.

## Implementation and information boundary

The generic model uses a 16-by-10 tensor-product cubic B-spline basis on fixed
xi_bar=[-2.6,2.6], gap=[1,12.5]. Knots are uniformly spaced and clamped.
Raw xi_bar and gap are the only spectral inputs. Structural channels are
vpx2, vmx2, gxx, gyy and gxy. No transformed gap coordinate, spectral primitive,
old learned coefficient, source answer, or neural initialization enters the
learner. The existing raw matrix Kubo code and spectral projector backend are
byte-identical. The model imports no physics or neural module.

Knot construction and second-difference roughness were extracted from the
earlier NN002 implementation into spline_basis.py. Its existing wrappers now
call those helpers, and accounted tests verified exact equality against the
preserved old functions. Earlier NN002 experiment tests and output archives
were not rerun or modified. The optional functional dependency is SciPy, which
was already installed; no package was installed.

The sparse training matrix has 61440 rows,
800 columns and
4914960 stored nonzeros. A dense samples-by-parameters
array is not constructed. The saved 800-by-800 quadratic sufficient statistics
are reused by all fits. Structural/y scaling uses training RMS only, without
centering or an intercept; all scales and group weights are recorded.

The exact specified objective combines response least squares, second
differences in both coefficient-grid directions, and a weighted group L2
penalty. A deterministic FISTA solver uses restarts and objective-decreasing
active-group Newton polishing, with global block KKT checking. No extra ridge
term is added. Positive-definite quadratic solves fall back to minimum-norm
least squares if necessary; the actual solve method is recorded per refit.
The KKT normalization and numerical solver limits were frozen before outcomes.
No source-dependent channel pruning or individual-spline LASSO is performed.

The generic public model supports coefficient evaluation in physical units,
prediction, serialization, and domain validation. functional_discovery.py
provides reusable validation/path/refit orchestration. This is the primary
functional-discovery layer; the old energy-library LASSO remains an optional
baseline. The numerical success of this architecture is not established by
the failed benchmark.

## Data, provenance and exposure

All 18 eligible exposed-model cache files were hash-verified during preparation.
Only the 12 M1-M4 blocks needed before selection were loaded as labels; eight
missing mu=-0.8/+0.8 blocks were generated through the existing raw matrix
resolvent/spectral trace. T=.15, Gamma=.18, N64, energy GL160 on [-4,4], and
mu=-1.5/-0.8/0/.8/1.7 stayed fixed. No valid cached label was regenerated.

Training contains 15 blocks from M1-M3; validation contains five M4 blocks.
M5/M6 remain previously exposed diagnostics but were not reevaluated in T003.
M7/M8 have only parameter-based safety bounds checked: 2(m-bx-by) equals
3.4 and 3.16, respectively.
Their eigensystems, features and responses were not evaluated. No new final
response data exists in this return. All observed training/validation spectral
coordinates lie within the fixed domain; ranges are returned without clipping.

Data caches contain only xi_bar, gap, the five raw structures and the target.
Each reused target links to its original T001 file hash and raw-label quality
record. Geometry caches, new raw-label diagnostics, array dimensions and source
hashes are returned. Candidate energy-library columns are not learner inputs.

## Complete fixed validation outcomes

Stage A uses all five channels and lambda_g=0. The minimum RMS M4 error chooses
lambda_s, with the supplied 1e-6 tie window favoring larger smoothness.

| lambda_s | RMS validation relative L2 | Normalized KKT |
|---:|---:|---:|
| 1e-06 | 390.694701% | 4.51931e-16 |
| 1e-05 | 335.783926% | 2.41439e-16 |
| 0.0001 | 458.663918% | 2.83382e-16 |
| 0.001 | 613.658904% | 1.15335e-15 |
| 0.01 | 731.738150% | 6.94851e-15 |
| 0.1 | 782.075019% | 3.57972e-14 |
| 1 | 2060.426863% | 3.22901e-13 |

Stage B then uses the frozen smoothness and all 17 descending group penalties
from lambda_g,max to 1e-5 times that value. Group weights and lambda_g,max are
computed from training data alone. The exact path, supports, objectives,
iterations and KKT residuals are preserved in group_path.csv and full JSON.
The gxy channel is inactive throughout; no answer-derived removal was applied.

Every distinct nonempty active-channel support was refitted with lambda_g=0
and the selected roughness penalty:

| Refit channels | RMS validation relative L2 | Worst block | Acceptable |
|---|---:|---:|---|
| gyy | 963.251553% | 2115.556363% | No |
| vmx2, gyy | 571.612601% | 1171.013578% | No |
| vpx2, vmx2, gxx, gyy | 335.783926% | 723.747948% | No |

Best candidate block errors (this is an unsuccessful candidate, not a selected model):

| M4 block | Relative L2 | Absolute RMS | Maximum absolute |
|---|---:|---:|---:|
| M4_G0.18_U-1.5 | 83.757968% | 0.03747765009 | 0.2155600281 |
| M4_G0.18_U-0.8 | 723.747948% | 0.01297342407 | 0.1182971511 |
| M4_G0.18_U0.0 | 166.293384% | 0.009743299656 | 0.0655099103 |
| M4_G0.18_U0.8 | 28.051460% | 0.07584957402 | 0.5617200081 |
| M4_G0.18_U1.7 | 66.987756% | 0.6916989689 | 6.325405675 |

Every candidate's full scaled coefficient array and all block errors are saved.
All structural scales, target scale, knots and physical-restoration rule are
included. Poor results and the failed acceptance test have not been removed.

## Numerical verification and actual failure

Generic synthetic polynomial recovery has response relative error
1.61836740705e-14 and coefficient norm relative discrepancy
1.64675358094e-14; both pass 1e-10. Its quadratic KKT
residual is 1.25328001858e-16. A separate group-sparse synthetic fit with
an identically zero structural channel passes KKT at
2.5295878968e-14, eliminates that channel, and repeats
deterministically with exactly identical output. The fixture is generic,
exactly representable by cubic splines, and unrelated to the target formula.

Partition of unity including boundaries, local tensor support, roughness
vectorization, preserved NN002 helper behavior, physical-unit restoration,
serialization/prediction round-trip, reserved-data gating, no-extra-coordinate
validation, information boundaries and source separation all passed.

For M1/M2/M4, spectral projector vs interband vs analytic diagnostics and both
gauge constructions have maximum relative discrepancy 9.59632012137e-16,
below 1e-10. Largest raw-label imaginary residual is 9.1429066643e-17; minimum
real label is 2.0381435716e-05. Gap and positivity checks pass. All group
KKT residuals are <= 8.97691162766e-09, below 1e-8. There are
105 recorded passing numerical checks.

Across seven stage commands: 45 test-method
executions passed, 31 were stage-specific skips,
and 1 failed. The failed test is the freeze-stage
completion assertion after the intentional scientific stop:

```text
NO_ACCEPTABLE_VALIDATION_MODEL: preserve fixed path; no final exposure
```

Its traceback and original stdout/stderr are preserved. No numerical repair,
retuning or successful-stage rerun occurred. The selected-benchmark refit
reproduction and post-freeze tests were not run because no acceptable selected
model exists. Generic solver determinism was tested as described above.

An administrative packaging attempt failed on a percentage-formatting typo
(`TypeError: int object is not callable`). Its log is preserved. The typo was
corrected and the incomplete packet resumed with idempotent state bookkeeping;
no scientific source, result, threshold or numerical ledger entry changed.

## Freeze-dependent artifacts intentionally absent

No SMOOTH_SELECTION_FREEZE.json was created. Creating one for an unacceptable
candidate would incorrectly open the reserved-data gate. Consequently the
post-freeze 81-by-81 coefficient surfaces and samples were not computed, and
M5-M8 prediction stages did not run. UNPRODUCED_ARTIFACTS.json records each
unavailable artifact and its reason. SMOOTHNESS_FREEZE.json is only the earlier
Stage A regularization choice, not a model-selection freeze. All candidate
spline coefficient blocks remain available for scientific inspection.

## Commands actually executed

From `D:\Machine Learning And Quantum Geometry\quantum_geometry_discovery`:

```powershell
& 'C:\Users\goose\AppData\Local\Programs\Python\Python313\python.exe' -B scripts/prepare_mits_dc_smooth.py
& 'C:\Users\goose\AppData\Local\Programs\Python\Python313\python.exe' -B scripts/run_task.py --task MITS_DC_T003 --phase controls
& 'C:\Users\goose\AppData\Local\Programs\Python\Python313\python.exe' -B scripts/run_task.py --task MITS_DC_T003 --phase preflight
& 'C:\Users\goose\AppData\Local\Programs\Python\Python313\python.exe' -B scripts/run_task.py --task MITS_DC_T003 --phase data
& 'C:\Users\goose\AppData\Local\Programs\Python\Python313\python.exe' -B scripts/run_task.py --task MITS_DC_T003 --phase fit
& 'C:\Users\goose\AppData\Local\Programs\Python\Python313\python.exe' -B scripts/run_task.py --task MITS_DC_T003 --phase groups_0
& 'C:\Users\goose\AppData\Local\Programs\Python\Python313\python.exe' -B scripts/run_task.py --task MITS_DC_T003 --phase groups_1
& 'C:\Users\goose\AppData\Local\Programs\Python\Python313\python.exe' -B scripts/run_task.py --task MITS_DC_T003 --phase groups_2
& 'C:\Users\goose\AppData\Local\Programs\Python\Python313\python.exe' -B scripts/run_task.py --task MITS_DC_T003 --phase freeze
```

The preflight command actually executed synthetic deterministic reproduction;
the remaining commands generated the fixed data and saved paths above. These
are provenance records, not authorization to replay stopped scientific work.
Per-command argv, thread environment, stdout/stderr, timing and return status
are included. The runner refuses further stages while STOP.json exists and
rejects duplicate successful stages.

## Resources and integrity

Task numerical/test use **54.599911300/120 seconds**. Cumulative project use
**456.831187000/600 seconds**, leaving **143.168813000 seconds**. The previous
402.231275700 seconds are preserved. All failed-command time and
the control probe are counted. No command exceeded its 35-second cap; two
numerical threads, one worker, CPU only. Peak recorded working set:
333713408 bytes. AI usage is unavailable. No network, external paper lookup,
new dependencies, agents, neural training or symbolic work was used.

Base Git commit `f2ce675afe1b07170bcbbd4a4144618d31c70abf`; checkout was already dirty. Incoming
archive SHA-256 `54bdca35503fc22e3343c9c2d42cecea89c980d4e5b4e0a705d1787e0b632cab`; final execution configuration
SHA-256 `153e39578534580ad6d0f72228f8f3c6df1b28282ed6f2180b88060cdb3d78f1`. Supplied configuration is included unchanged
alongside the executable config's predeclared implementation details.
Versions: `{"python": "3.13.1 (tags/v3.13.1:0671451, Dec  3 2024, 19:06:28) [MSC v.1942 64 bit (AMD64)]", "platform": "Windows-11-10.0.26200-SP0", "numpy": "2.2.2", "scipy": "1.15.3", "matplotlib": "3.10.1"}`. All executed source hashes match
the current scientific source; no post-execution scientific code correction
was made. All prior protected source/config/outbox hashes and the historical
ledger byte prefix remain intact. No prior checkpoint was promoted.

## Remaining uncertainties

The result does not establish a reliable coefficient surface or compact
physical channel set. Possible limitations include the fixed basis resolution,
joint spectral/structural coverage and the difference between pooled squared
training loss and relative blockwise validation criteria. Small-response blocks
can have large relative errors, but substantial absolute errors also occur.
This task does not isolate a cause: no alternate basis, weighting, sampling,
penalty path or source-answer comparison was attempted. Good synthetic recovery
and small KKT residuals verify numerical implementation aspects; they do not
establish suitability for this physical dataset. Any diagnostic redesign needs
a separately authorized task. This return ends T003 without final exposure.
