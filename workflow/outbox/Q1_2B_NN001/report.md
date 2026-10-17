# Return — Q1_2B_NN001, version 1.0

Status: **READY_FOR_REVIEW — completed neural pilot with negative accuracy and coefficient-recovery findings.**
Eight implementation tests and 370 numerical checks passed. The neural
1% validation/fresh-test goal was NOT met. Formula recovery is not established.
No scientific checkpoint or Q1 stage was promoted.

## 1. Authorized change and actual computation

The user's 2026-10-16 request explicitly authorized neural learning without
prescribing energy-function shapes, using Sx/Delta as an example. This superseded
the previous documentation-only restriction for this pilot. The target remains
the Nguyen–Kozii two-band reduced static interband q_x symmetric xy/yx pointwise
Kubo coefficient. No retired absorption or generic-susceptibility task was used.

One 3→32→32→4 tanh MLP with linear output (1,316 parameters) maps raw
(Delta,Sx,Sy) to four coefficient functions. Its prediction is

`Y_hat=C1*gxy + C2*gxx + C3*Dx(gxy) + C4*Dy(gxx)`.

There is no supplied inverse gap, energy power/ratio, momentum coordinate,
Hamiltonian ID, geometry input to the coefficient network, coefficient target,
source-expression penalty, old sparse coefficient initialization, or additive
response intercept. The four geometric structures remain supplied assumptions.
Sx/Sy are energy derivatives; energies alone do not specify them.

Exactly eight N256 eigensolves generated the new task inputs: H1–H4 training,
H5–H6 validation, then NN_H9/NN_H10 as newly reserved tests. H1–H6 are already
exposed; their previous full arrays were transient RAM only. They were rebuilt
once because four saved witnesses and linear sufficient statistics cannot train
this nonlinear model. The prior labels/raw quantities/geometry witnesses agree
within 1e-12. No prior scientific evaluator, LASSO trial or H7/H8 solve was rerun.
Full pointwise caches are now retained for reuse, with hashes and shape/dtype records.

One initialization, seed 20261016, received 4000 Adam updates and
112 L-BFGS closure evaluations under the predeclared schedule.
The final L-BFGS checkpoint won validation selection. Training took
5.040377400 s within the accounted science subprocess. No repair,
architecture search, retry after test exposure or threshold change occurred.

## 2. Measured response accuracy

Each R is ||prediction-complex Y_K||_2/||complex Y_K||_2 over all 65,536 points
of one Hamiltonian. The denominator is the full vector norm, not a pointwise
relative error. case_metrics.csv also gives absolute L2, RMS, maximum error and
reference norm. Imaginary label residuals passed QA before fitting the real part.

| Case | Role | Neural R | Post-hoc distilled R | Source expression with FD geometry R |
|---|---|---:|---:|---:|
| H1 | training | 1.250065% | 0.346382% | 0.101752% |
| H2 | training | 0.241529% | 0.403745% | 0.217020% |
| H3 | training | 0.522817% | 0.349024% | 0.087114% |
| H4 | training | 0.409348% | 0.286715% | 0.115306% |
| H5 | validation | 1.971022% | 0.352989% | 0.174974% |
| H6 | validation | 1.154357% | 0.311625% | 0.079860% |
| NN_H9 | fresh_test | 2.231728% | 0.329621% | 0.109668% |
| NN_H10 | fresh_test | 1.730859% | 0.333752% | 0.150187% |

The equal-H validation neural score is 1.615158%.
The two NEW test errors are 2.231728% and 1.730859%, above the fixed 1% target.
These failures are preserved. The distilled expression's two response errors
are approximately 0.33%, but that is a different frozen predictor, and it does
not replace the neural test flag. The original LASSO model has separate evidence
and its old H7/H8 results are not reused as fresh tests here.

## 3. Coefficient-function interpretation

After freezing neural weights and scales, the interpretation module fitted
zero or one monomial c*Delta^p*Sx^a*Sy^b to TRAIN neural outputs, with p=-2,...,2
and a,b=0,1,2. It ranked 46 candidates per coefficient using validation NEURAL
outputs. This symbolic grammar is an explicit post-training assumption, never
an input feature basis or teacher for the neural network. All 184 candidates
and their errors are returned. Symbolic choices were frozen before test access.

| Channel | Highest-ranked post-hoc formula | Discrepancy from validation NN outputs | <5% coefficient approximation |
|---|---|---:|---|
| C1 | `0.9423411544288105 Sx/Delta` | 38.893850% | FAIL |
| C2 | `-0.9902168083479062 Sy/Delta` | 11.904199% | FAIL |
| C3 | `-0.9980611663316925` | 2.033133% | PASS |
| C4 | `-3.128769181945754e-5 Delta^2` | 86.218163% | FAIL |

Thus Sx/Delta and -Sy/Delta are the preferred first-two term structures in this
small grammar, but their 38.89% and 11.90% discrepancies mean that the network
has not learned those coefficient functions accurately enough for reliable
formula recovery. C3 is near -1. C4 retains a small spurious term; it was not
rounded to zero. The distilled predictor is not a faithful compression of all
four NN functions even though it happens to predict the held-out response better.

The source comparison was evaluated only after both freezes and never entered
the optimizers. metrics.json includes each channel's error against the source
law on every case, plus geometry-weighted contribution error. The exact zero
source channel uses absolute RMS/max; a relative coefficient error is undefined
there and is recorded as null. `coefficient_samples.csv` saves 1024 deterministic
rows per case containing raw inputs, source diagnostics, learned coefficients
and distilled coefficients. It demonstrates the mismatch rather than hiding it.

One scalar response constrains the sum of four flexible functions. A small
response residual does not uniquely determine each function, particularly where
a geometric contribution is weak or correlated. Optimization error and limited
coefficient identifiability are both possible explanations; this single pilot
does not isolate their relative importance. This is conditional coefficient
learning in a known geometry basis, not unrestricted tensor discovery or proof.

## 4. Independent numerical verification and implementation tests

q1_kernel.py produces labels by differentiating the matrix Kubo expression,
without geometric input. q1_geometry.py constructs projector differences; the
additional metric derivative uses the same periodic central-difference rule.
q1_neural_data.py extends the SAME Hamiltonian matrix family to the two new IDs,
without weakening an old evaluator's whitelist. Analytical geometry is QA only.

For all eight cases: finite arrays; gap >=0.5 and occupied/empty separation at
mu=0; Hermitian/current, eigenpair, normalization and projector algebra;
independent trace/amplitude contractions; and imaginary residuals <=1e-10.
Geometry relative L2 <0.0075 uses the accepted N256 protocol, with absolute
RMS/max <=1e-10 for analytic RMS <=1e-12. Full values and denominators appear in
metrics.json and cache_metadata/. All 370 checks passed.

The eight tests share one batch. They verify the tiny head gradient and autograd
gradient check before physics, raw-input contract, training-only scaling,
checkpoint reload, validation-only selection, freeze/exposure chronology,
all eight cases' saved full-vector errors, the complete symbolic search, two
thread caps, cache hashes and unchanged historical evidence. A failed scientific
goal is reported as false rather than being misclassified as a software failure.

![Neural response results](neural_response.png)

![Coefficient-function diagnostics](neural_coefficients.png)

Both figures were generated from saved run diagnostics with existing Matplotlib
and visually inspected. No extra physics or optimization was run for plotting.

## 5. Accounting and preservation

Control: 1.017061700 s including overhead, 1.0 s configured
intentional timeout. Science/tests/diagnostics/plots: 20.018513700 s.
Task total 21.035575400/240 s. Project total 119.132120700/600 s, preserving
the prior 98.096545300 s. Remaining project
allowance 480.867879300 s. No budget was reset and no repair cycle was consumed.
AI interaction usage is unavailable. Editing/packaging time is separate.

The runner enforces a 180-second command cap, remaining cumulative time,
project-wide lock and one-worker Windows Job containment. All seven numerical
thread variables were 2 before imports; Torch used two intra-op and one inter-op
threads. CPU only. PeakWorkingSetSize was 459927552 bytes
(438.621 MiB); the 2 GiB target is advisory.
All command records, captured output and STARTED/terminal ledger rows are saved.

Full data caches (30398094 compressed bytes) and full
prediction vectors remain local with hashes in cache_manifest.json. The compact
packet includes weights, all scalar metrics, coefficient samples, plots, source,
tests and state. It does not duplicate the large data/prediction arrays.
The packaging validator checks return <=10 MiB, cache <=40 MiB and incremental
retained artifacts <=60 MiB. Final sizes/hash/CRC appear in the sibling
Q1_2B_NN001_return.validation.json to avoid a self-referential archive hash.

## 6. Reproduction and provenance

Actually executed from the canonical repository in PowerShell:

```powershell
& 'C:\Users\goose\AppData\Local\Programs\Python\Python313\python.exe' -B scripts\run_task.py --task Q1_2B_NN001 --phase controls
& 'C:\Users\goose\AppData\Local\Programs\Python\Python313\python.exe' -B scripts\run_task.py --task Q1_2B_NN001 --phase science
```

These document the completed commands; the live runner refuses a duplicate
success. Do not reset its ledger to replay training. docs/NEURAL_PILOT.md gives
saved-model inference usage through q1_neural_model.load_weights/predict.
Weights use numeric-only NPZ, loaded with allow_pickle=False.

Python 3.13.1, NumPy 2.2.2, PyTorch
2.7.0+cpu; available Matplotlib 3.10.1.
No install or download occurred. Full configuration is preserved with seed,
all parameters/splits, loss scaling, architecture and optimizer settings.
The execution source digest is `a573a28ab890915cbe99f905ccc559b001b78ddda356f35babc6d13768e4895a`; source_manifest.json records
every component and executed_source/ contains byte-matched source files.
Source files were not changed after the run. Documentation and optional-dependency
metadata were updated afterward and are distinguished in changes.diff.

The base Git commit is `f2ce675afe1b07170bcbbd4a4144618d31c70abf`.
The new work is local, not committed or pushed. Historical scientific modules,
frozen sparse coefficients, outbox packets and paper files remain byte-identical.

## 7. Failures and exposure

No software/numerical test failed. Negative scientific findings are the neural
validation/test accuracy flags and three unsuccessful coefficient-distillation
adequacy checks. No parameter was rejected or replaced. Two initial read-only
path guesses (q1_features.py/q1_kubo.py) were absent; the actual existing modules
were found before coding. No numerical action depended on those failed reads.

The chronological events.jsonl persists plan freeze, access before every solve,
data completion, training, neural freeze, symbolic freeze, source inspection,
fresh-test access and completion. H1–H8 remain historically exposed. NN_H9/NN_H10
are now exposed too, and cannot be fresh tests after retuning. The known manuscript
identity was already known to the project; the claim is a withheld training
target/formula, not investigator blindness to the answer.

## 8. Returned state and next scientific decision

State 24 → 25 authorized → 26 returned. Q1 stages 1–5 remain
accepted; T006 still awaits its separate review. The neural pilot is
READY_FOR_REVIEW with neural_accuracy_goal_met=false and
coefficient_recovery_established=false. No local acceptance is implied.

Review the distinction between response fitting and coefficient identification
before another run. A useful proposed follow-up would independently vary scalar
band-energy tilts across fixed geometric families to improve separation of the
four contributions, then reserve new untouched Hamiltonians. That design and
any further training require a separate decision. This pilot stops here.
