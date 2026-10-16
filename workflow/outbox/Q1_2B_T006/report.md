# Return - Q1_2B_T006, version 1.0

Status: **READY_FOR_REVIEW**. numerical_quality=True; frozen_prediction_success=True.
Both frozen predictions pass the prescribed 1% criterion. H7/H8 status: **EXPOSED**. T006 awaits online scientific review.
Scoped Q1_2B stages 1-5 are accepted; no local promotion of stage 6.
State: 21 before -> 22 authorized -> 23 returned.
Ticket SHA-256: `f6868b4eab23217a2441c95f3ddf476e7f8670aceefa7b21da7b1bb954f649cb`.
Plan SHA-256: `cc5ad850be24ebf093d44c0428db55547108b5babf709f7999c9cd44645da60f`.
Selection SHA-256: `8c04c93c1523cf8f651d6ea887e4efd66116d21ff2bf04a6a8b368fd8ceab4b4`.
Reserved-manifest SHA-256: `18d23f74f91297a2014a330f8389d2929864f0c8c5025a15bf589716d1f2f93a`.
Executed-source digest: `bc6125ffa04965f66af173de48a6f218ec6e3840623840fefe6cb05ebd52cd99` (component hashes in provenance.json).

## 1. What actually ran - MEASURED

One control probe and 1 shared science/test batch. Exactly
2 base eigensolves/model blocks, 131,072 momentum samples,
zero shifted-q solves, zero fits/SVDs/optimization problems. Only H7/H8 at N256
were authorized. No H1-H6 or prior suites were rerun. The call audit intercepts
all eigensolves, checks case IDs and parameters, and rejects fitting decompositions.
8 test methods and 93/93 numerical checks passed.
Attempt IDs, timestamps and execution status appear in execution.json, the
control_probe folder and the append-only budget ledger. No dependency was installed.

## 2. Scientific result - MEASURED, with limited scope

Both frozen predictions pass the prescribed 1% criterion. The equal-Hamiltonian aggregate relative L2 is
0.0009097062737850954. These are two deterministic, previously
untouched Hamiltonians from the frozen manifest, evaluated without fitting.
This supports only the prescribed fixed-library, first-q two-band experiment;
it does not establish basis-independent uniqueness, population-wide generalization,
unrestricted tensor discovery, higher-order response or novel physics.

The primary original-unit coefficient vector was loaded verbatim from the
unchanged T005 selection, including its zeros. Exact values and binary float64
hashes are in FROZEN_COEFFICIENTS.json. No normalization was estimated, and no
intercept, source-coefficient substitution or coefficient snapping was applied.

## 3. Evidence table - full periodic N256 grid

| case | R (relative L2) | threshold | absolute RMS | max absolute | label L2 | label RMS | mean residual (complex) | absolute integrated residual |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| H7 | 0.000800653100174 | < 0.01 | 3.228516935806625e-06 | 8.446411125444947e-06 | 1.0322826894535928 | 0.004032354255678099 | [6.784147858007245e-09, -3.588752168129721e-21] | 6.784147858007245e-09 |
| H8 | 0.0010070181837 | < 0.01 | 9.64861475620053e-06 | 5.6974213170263126e-05 | 2.4528309593200603 | 0.00958137093484398 | [6.650805946211881e-09, -3.2335653367434255e-21] | 6.650805946211881e-09 |

Every one of 65,536 points per case contributes to the relative L2, RMS and max
errors. Complex labels are retained. The signed complex mean and absolute
integrated residual use dkx*dky/(2*pi)^2, so the integral is the arithmetic mean.
No per-point relative errors or omitted near-zero points are used.

| case | gxx R | gxy R | Dx(gxy) R | Dy(gxx) R | min gap | mu margin |
| --- | --- | --- | --- | --- | --- | --- |
| H7 | 0.00039621454537355105 | 0.0002697358888812652 | 0.0011642661960044487 | 0.000807700482733574 | 3.7600000000000002 | 1.8217758067599212 |
| H8 | 0.0005389802163897211 | 0.0003548015546647923 | 0.0015606103407279047 | 0.0013149084989759932 | 3.6330000000000005 | 1.7920260000441028 |

Geometry relative errors must be strictly below 0.0075. The unchanged near-zero
rule applies when analytical RMS <=1e-12: absolute RMS and max must both be
<=1e-10. The observed direct gap must be >=0.5 and the global mu margin positive.
Hermiticity, eigenpair, orthonormality, projector/completeness and direct-label
algebra checks use the accepted 1e-10 normalized-max criterion. Raw residuals,
normalizers, complex means and PASS/FAIL are retained in metrics.json/checks.csv.

Post-primary diagnostics (cannot change the primary decision):

| case | source analytic R | source FD R | stored full OLS R | stored selected Ridge R |
| --- | --- | --- | --- | --- |
| H7 | 7.251122637180568e-16 | 0.001101705465662865 | 0.0005805998157899874 | 0.0005806397958016522 |
| H8 | 6.410903241482118e-16 | 0.0015467876835509329 | 0.0011271668616778766 | 0.0011274547932928326 |

The analytical design lower bounds, specified before any solve, were H7 gap
3.04/mu margin 1.16 and H8 gap 3.633/mu margin 1.4665. These are analytical
expectations, distinct from the observed values above.

## 4. Independent verification and chronology

The independent Kubo label uses the accepted numerical eigenvectors, matrix
currents and direct q derivative. Numerical features use centered differences
of projectors with the exact T005 12-column ordering and E0=1. Analytical
normalized-d geometry enters only after both primary predictions have been saved
and hashed. It does not replace labels or prediction features.

The final exposure event precedes the first matrix evaluation and marks BOTH
cases exposed forever. Each PRIMARY_H*.json is immutable and initially labelled
pending numerical QA. Both geometry checks precede interpretation of the 1%
criterion. PRIMARY_TEST_RESULT.json is saved/hashed before importing the source
comparison module or applying the exact stored secondary OLS/Ridge predictors.
The chronology tests and exposure_events.jsonl record this ordering. Primary
failure is a valid negative result, with no retuning or replacement cases.

Sufficient statistics contain G, v, t, imaginary-label energy, row counts,
column norms/means and label norms/means. Tests reconstruct primary and stored
baseline squared errors and complex means. Four deterministic witness points per
case include k, complex labels, all 12 columns, the selected three columns and
predictions. Full grid arrays exist only transiently in RAM; shape/dtype/hash
metadata are retained. No full N256 arrays were cached. These tests do not add
new grid convergence, shifted-q or gauge experiments.

## 5. Resource accounting - MEASURED

Control subprocess: 1.009041900 s. Science/test subprocess:
2.013760200 s. Total T006: 3.022802100/45 s.
Retained project total: 98.096545300/600 s. Repairs: 0.
Per-command cap 30 s (the control intentionally hits its 1 s timeout); measured
overhead is charged. One CPU worker, numerical thread environment capped at 2
before NumPy import, Windows Job process limit and kill-on-close timeout enabled.
Peak measured worker memory: 153513984 bytes. The 2 GiB memory target is advisory.
AI usage/cost is unavailable. Editing and packaging are not numerical subprocess time.

Baseline project: 100,416,476 bytes. Authorized targets: 6 MiB ZIP,
8 MiB incremental, 128 MiB whole retained project. Final exact sizes and ZIP
SHA-256 are in the adjacent Q1_2B_T006_return.validation.json, verified after
sealing. All prior evidence was retained; no old artifact was removed.

## 6. Reproduction and changes

Actual completed commands from the project root:

```powershell
& 'C:\Users\goose\AppData\Local\Programs\Python\Python313\python.exe' -B scripts/run_task.py --task Q1_2B_T006 --phase controls
& 'C:\Users\goose\AppData\Local\Programs\Python\Python313\python.exe' -B scripts/run_task.py --task Q1_2B_T006 --phase science
```

Versions: {"python": "3.13.1", "numpy": "2.2.2", "platform": "Windows-11-10.0.26100-SP0"}. Deterministic grid and witnesses;
no randomness. Reuse this evidence; the runner refuses another science attempt
after FINAL_TEST_EXPOSURE_START. New files provide the T006 evaluator, tests,
configuration and administrative preparation/packaging. The only in-memory
adaptation to accepted scientific modules is their case authorization globals,
temporarily restricted to H7/H8 and restored in finally. All old scientific
files/formulas remain unchanged. 1493 prior immutable files were
verified unchanged. This project was already untracked with no commits;
executed-source snapshots, exact hashes and changes.diff document the code.

## 7. Failure analysis and integrity

Stop reason: None. Worker exception: None.
Required failures: [].
Tests passed: True. Control status: CONTROL_VERIFIED.
No post-exposure scientific correction or rerun occurred. During pre-exposure
administration, a console display used the Windows default codec and failed
after successful archive extraction; explicit UTF-8 reads resolved that display.
It did not run science or change frozen input bytes.

The accepted T005 return, selection and reserved manifest were hash-verified
before authorization was recorded. Prior acceptance is scoped to T005 H1-H6
feature identification. The old RESERVED_UNTOUCHED manifest remains immutable
as historical evidence; the T006 exposure record and live state supersede its
status for current use. Logs establish local chronology, not activity outside
this project. Passing local tests is not online scientific acceptance.

## 8. State and proposed next step

State version 23 is READY_FOR_REVIEW. Retain the ZIP, frozen T005 selection, primary
records, sufficient statistics, witnesses, chronology, code and cumulative ledger.
Remaining T006 numerical allowance: 41.977197900 s; project allowance:
501.903454700 s. Balances authorize no additional work.
Proposed next step: online review of this final-test evidence and a decision
on how to report the bounded fixed-library recovery result. No further experiment
is proposed for execution here. No neural work, refitting, q^2 calculation,
new models, new grid or later ticket was implemented. Stop after this return.
