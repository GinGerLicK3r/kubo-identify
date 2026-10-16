# Quantum Geometry Discovery

A CMU 10-749 project to study whether interpretable machine learning can recover
known quantum-geometric response formulas from independently computed data.
The first benchmark is a broadened positive-frequency interband absorption
spectrum for a two-band Bloch Hamiltonian.

## Current status

Q1_2B stage 1 has been accepted within its fixed three-control scope, as recorded
in `workflow/inbox/Q1_2B_review_fit_proposal/Q1_2B_T001_REVIEW_RECORD.json`.
Wen authorized Q1_2B_T002 v1.0: six least-squares fits using only the saved
pointwise arrays, with N128 predeclared primary and no new physics evaluation.
The preserved specification and review take precedence over historical text below.

Q1_2B_T002 is now **READY_FOR_REVIEW**. The six prescribed fits completed with
eight tests and 415 checks passing, zero new physics calls and zero repairs.
The frozen N128 coefficients are approximately (1.002046, -1.003663, -1.007715).
The largest coefficient error is 0.772%; worst calibration relative L2 error is
0.671%, satisfying the declared 5%/2% pilot targets. All controls share one
geometry; this is not unseen-Hamiltonian generalization. See
`workflow/outbox/Q1_2B_T002/report.md` and `Q1_2B_T002_return.zip` in the outbox.

On 2026-10-15, the matching online CP4 scoped acceptance was supplied and checked.
Wen authorized Q1_2B_T001 v1.0: a separate two-band reduced static interband
paramagnetic-kernel validation through first order in q. Its scope and immutable
source are in `workflow/inbox/Q1_2B_restart/`. It tests the symmetric xy/yx
coefficient; no coefficient fit or later-stage calculation is authorized.
The task uses `scripts/run_task.py --task Q1_2B_T001 --phase controls` followed by
the single `--phase science` batch, with persistent shared budget accounting.
The live state and latest return take precedence over historical details below.

Q1_2B_T001 is now **READY_FOR_REVIEW**: eight tests and all 2,207 checks passed
in a single science batch, with 63 prescribed eigensolves and no repairs or fits.
The maximum N128 feature error is 1.018% (gate 2%); maximum finest-q error is
0.00370% (gate 0.05%). The source comparison agrees to numerical precision.
The actual arrays, report and provenance are in `workflow/outbox/Q1_2B_T001/`
and the sibling `Q1_2B_T001_return.zip`. These are calibration controls and do
not establish coefficient recovery or transfer to new Hamiltonians.

CP1 is accepted within the fixed solver benchmark's scope, as recorded in the
[online review](workflow/reviews/CP1_review_CP2_proposal/CP1_REVIEW.md).
The CP2_T001 v1.0 integration/convergence pilot is accepted within the
[online review's scope](workflow/reviews/CP2_review_dataset_proposal/CP2_REVIEW.md).
Checkpoint 2 was subsequently accepted within the restricted dataset scope in
the [dataset review](workflow/reviews/CP2_dataset_review_CP3_proposal/CP2_T002_REVIEW.md).

The accepted CP2_T002 v1.0 return has 576 training and 192 validation rows at
provisional N=64, plus 192 separate N=128 training-sentinel rows. Its single
science batch passed eight tests and 1,814 checks. All 20 geometry groups and
40 intended Hamiltonians were frozen before physics; the four reserved-test
groups had parameters only at that stage, with zero computed responses or features.
Read the [dataset report](workflow/outbox/CP2_T002/report.md) and
[return package](workflow/outbox/CP2_T002_return.zip).

At N=128, the same-grid FD spectrum errors are 0.1204% (B1), 0.1278% (B2), and
0.1072% (B3). The largest 64-to-128 velocity quadrature discrepancy is 0.00316%.
Read the [CP2 return report](workflow/outbox/CP2_T001/report.md),
[metrics](workflow/outbox/CP2_T001/metrics.json), and
[calibration spectra](workflow/outbox/CP2_T001/spectra.csv).

CP3_T001 v1.0 is accepted within the restricted scope of its
[online review](workflow/reviews/CP3_review_CP4_proposal/CP3_REVIEW.md).
The saved-data fit batch passed eight tests
and 241 checks. The prescribed compact-model rule selected
`y_hat = 1.0048489926797093 * X_q1`; its validation score is 0.175378% and its
largest per-Hamiltonian validation error is 0.242102%. The unconstrained
validation-best support has two terms, with score 0.157894%. All model choices
were frozen before analytical and N=128 training-sentinel diagnostics.
Read the [fitting report](workflow/outbox/CP3_T001/report.md) and
[CP3 return package](workflow/outbox/CP3_T001_return.zip).

The [CP1 return](workflow/outbox/CP1_T001/report.md) remains intact. Live state
and ledger preserve all tickets' consumption. CP2_T001 used one science batch,
one control probe, and one plotting command, without repairs or physics reruns.
CP2_T002 added only raw energy-weight features and train/validation data.
CP3_T001 subsequently performed only the prescribed OLS/Ridge/LASSO fits,
training-only RMS scaling and validation selection on these saved data.
No neural training or data replacement ran. Coefficient agreement does not
establish a unique integrand or new physics.

CP4_T001 v1.0 is **READY_FOR_REVIEW**, with 16 solves of the eight reserved
Hamiltonians at N=64/128, zero fits, eight passing tests and 633 passing checks.
The frozen primary predictor's N=64 equal-Hamiltonian score is 0.193430%, with
worst error 0.243758%; all eight satisfy the fixed 1% goal. Its N=128 score is
0.377149%, showing sensitivity to the feature discretization. Both scaling and
periodic-derivative controls passed. These are four held-out geometry groups at
already-seen scales; no OOD claim is supported. All reserved outcomes are now
exposed and cannot be reused as fresh tests after retuning. Read the
[CP4 report](workflow/outbox/CP4_T001/report.md) and
[CP4 return package](workflow/outbox/CP4_T001_return.zip).

This folder is the project root intended for eventual Git hosting. It is
self-contained; the original starter kit remains untouched in the parent
workspace. Continue development here and upload this folder rather than the
whole parent workspace.

## Scientific starting point

The reference response uses velocity matrix elements calculated from the
Hamiltonian derivative and numerical eigenvectors. Geometric features use
centered finite differences of occupied-band projectors. The analytical metric
is diagnostic only; it never replaces a label or numerical feature.

The five planned checkpoints are physics validation, dataset generation, sparse
formula identification, generalization and identifiability, and an optional
neural extension. The roadmap is context; each execution ticket needs its own
authorization.

Read the [project charter](workflow/PROJECT_CHARTER.md), the preserved
[original brief](workflow/source/ORIGINAL_PROJECT_BRIEF.txt), and the proposed
[first task](workflow/inbox/CP1_T001.md) for the exact definitions and scope.

## Layout

```text
quantum_geometry_discovery/
  AGENTS.md                 Local executor instructions
  pyproject.toml            Python package metadata and initial dependencies
  src/qgeom/                Independent physics/geometry, response paths, bounded ticket batches
  tests/                    Fixed ticket tests using stdlib unittest
  configs/                  Exact versioned ticket configurations
  scripts/                  Accounted Windows runners and saved-evidence plotting
  results/                  Curated figures, tables, and reports
  workflow/
    PROJECT_CHARTER.md      Scientific contract and workflow clarifications
    LOCAL_AGENT_ADDENDUM.md Local executor rules
    ONLINE_ADVISOR.md       Separate scientific advisor instructions
    source/                Preserved original project brief
    inbox/                 Canonical task specifications
    reviews/               Preserved online review and next-ticket handoff
    work/                  Local intermediate artifacts, ignored by Git
    outbox/                Small review packets
    templates/             Formats for future tasks and returns
    state.json             Live progress and authorization record
    budget_ledger.csv      Live append-only numerical execution ledger
    MANIFEST.json          Hashes of the original supplied kit files
```

The kit's original setup guide is retained as `workflow/README.md`. The paths
above are the adopted layout for this project; there is no second active inbox
or state file in the parent kit.

## Development and execution

The verified execution used the already installed Python 3.13.1, NumPy 2.2.2,
and Matplotlib 3.10.1. No packages were installed or downloaded. Pytest was
unavailable, so the tests use Python's built-in `unittest`; the optional pytest
extra in package metadata is not required for this ticket. The default Python
3.10 environment lacks NumPy and must not be used for the numerical batch.

The exact successful PowerShell commands, run from this project root, were:

```powershell
& 'C:\Users\goose\AppData\Local\Programs\Python\Python313\python.exe' -B scripts/run_cp1.py --phase verify-controls
& 'C:\Users\goose\AppData\Local\Programs\Python\Python313\python.exe' -B scripts/run_cp1.py --phase science
& 'C:\Users\goose\AppData\Local\Programs\Python\Python313\python.exe' -B scripts/run_cp1.py --phase plot
```

The final command repairs plot tick labels using saved metrics, without repeating
physics. These commands document the completed run, not a request to rerun it.
The runner is Windows-specific, retains the cumulative ledger, refuses unresolved
interrupted starts, and enforces the ticket's remaining time and repair limits.
It sets numerical thread limits before importing NumPy and limits its Windows
Job Object to one worker. Memory is measured, with a 2 GiB advisory target.

The successful CP2 commands, also run from this project root, were:

```powershell
& 'C:\Users\goose\AppData\Local\Programs\Python\Python313\python.exe' -B scripts/run_task.py --task CP2_T001 --phase controls
& 'C:\Users\goose\AppData\Local\Programs\Python\Python313\python.exe' -B scripts/run_task.py --task CP2_T001 --phase science
& 'C:\Users\goose\AppData\Local\Programs\Python\Python313\python.exe' -B scripts/run_task.py --task CP2_T001 --phase plots
```

The CP2 runner accounts for its 180-second allowance and 90-second command cap
within the retained 600-second project ceiling. It uses a project-wide lock and
the accepted Windows containment helpers. The plots phase reads saved evidence
only. Valid per-grid caches remain local with parameter/code hashes and explicit
array roles; the analytic metric is marked diagnostic-only.

These commands document completed runs and do not authorize repeats. The
scientific advisor and Wen review the evidence before further work. Each
return includes exact executed source, configuration, versions, and hashes.

The completed CP2_T002 commands were:

```powershell
& 'C:\Users\goose\AppData\Local\Programs\Python\Python313\python.exe' -B scripts/run_task.py --task CP2_T002 --phase controls
& 'C:\Users\goose\AppData\Local\Programs\Python\Python313\python.exe' -B scripts/run_task.py --task CP2_T002 --phase science
```

They consumed 19.173074300 seconds including the intentional one-second control
timeout; project consumption is 44.477032900 seconds of the retained 600-second
ceiling. No repair or physics rerun occurred. The optional plot was omitted;
full numerical tables and vectors are saved. The runner refuses a repeated
successful dataset batch. Its reserved-test guard remains unchanged.

The completed CP3_T001 commands were:

```powershell
& 'C:\Users\goose\AppData\Local\Programs\Python\Python313\python.exe' -B scripts/run_task.py --task CP3_T001 --phase controls
& 'C:\Users\goose\AppData\Local\Programs\Python\Python313\python.exe' -B scripts/run_task.py --task CP3_T001 --phase science
```

The task consumed 12.335003100 seconds, including its single control probe;
cumulative project consumption is 56.812036000 seconds. There were no repairs
or repeated valid fits. The 90-second task and 45-second command limits remain
inside the unchanged 600-second project ceiling. The completed evidence must
be reused; it did not authorize subsequent fitting or final-test computation.

The separately authorized, completed CP4_T001 commands were:

```powershell
& 'C:\Users\goose\AppData\Local\Programs\Python\Python313\python.exe' -B scripts/run_task.py --task CP4_T001 --phase controls
& 'C:\Users\goose\AppData\Local\Programs\Python\Python313\python.exe' -B scripts/run_task.py --task CP4_T001 --phase science
```

CP4 consumed 13.015709500 seconds including its single control probe, with no
repairs or solver repeats. Project consumption is now 69.827745500 of 600 seconds.
The immutable evaluation plan preceded every test outcome, and the exposure log
persists every first access. The accepted scientific modules, training data and
selected coefficients remain byte-identical. Optional plots were omitted; full
numeric tables and the 64x64 null-density arrays are included. Checkpoint 4 awaits
online review. No CP5 task or further computation is authorized.

## Git contents

Keep source, tests, configurations, instructions, state, ledger, and small
reviewable results in version control. `.gitignore` excludes virtual
environments, caches, credentials, raw data, intermediate work, and model
checkpoints. Large artifacts should be referenced by path and hash in a return
packet. Review the files before a later commit or upload; no remote repository
or public publication is configured by this setup.


Q1_2B_T003 completed one control probe and one shared science/test batch:
six base blocks, twelve shifted solves, 18 total eigensolver calls and
110,592 matrix samples; zero fits, repairs or old-suite reruns. Eight tests
and 630 numerical checks passed. All three N128 frozen predictions met the
predeclared 2% relative L2 criterion. Stage 3 is READY_FOR_REVIEW, not
scientifically accepted; stages 1 and 2 retain scoped acceptance. All three
transfer cases are EXPOSED for future development. Retain the original
FULL_N128 coefficients. Reuse `workflow/outbox/Q1_2B_T003/` and its return ZIP;
do not rerun completed evidence or begin another stage without authorization.


Q1_2B_T004 completed one control and one shared science/test batch: six N256
base solves, zero shifted solves, one calibration OLS and one raw-design SVD
diagnostic. Eight tests and 238 numerical checks passed without repairs.
All refinement, recovery and exposed-transfer criteria passed. FULL_N256
and diagnostic Richardson estimates were frozen before source comparison.
Only compact statistics and witnesses persist; no full N256 arrays were
cached. Stage 4 is READY_FOR_REVIEW, not scientifically accepted. Retain
the stage-3 EXPOSED record and historical FULL_N128 freeze unchanged.
Reuse `workflow/outbox/Q1_2B_T004/` and its return ZIP. No rerun, N512 or
later work is authorized.


Q1_2B_T005 completed one control and one shared science/test batch: six N256
H1-H6 base solves, one full OLS, eleven Ridge fits, 31 LASSO problems and
seven distinct-support OLS refits. Eight tests and 306 checks passed with
zero repairs. The smallest validation-acceptable support was [0,3,7],
frozen before its match to the source support was inspected. H1-H4 are
training-exposed and H5-H6 validation-exposed. H7/H8 remain UNTOUCHED,
with zero numerical evaluation. T005 is READY_FOR_REVIEW, not accepted.
Reuse `workflow/outbox/Q1_2B_T005/` and its ZIP; no reserved final test,
new learning, neural work or later task is authorized.


Q1_2B_T006 returned READY_FOR_REVIEW: 2 N256 base solves, 131072 samples, zero fits or shifted solves. 8 test methods and 93 checks passed. Frozen primary success: True. H7/H8 are EXPOSED. T005 retains scoped acceptance; T006 awaits online review. Reuse the return ZIP and frozen records. No scientific rerun, retuning, new test cases or later task is authorized.
