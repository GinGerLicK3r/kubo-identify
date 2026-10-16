# Local project instructions

## Current ticket Q1_2B_T006 (2026-10-15)

Wen supplied `Q1_2B_feature_finaltest.zip` and requested implementation, which
authorizes Q1_2B_T006 v1.0 only (`workflow/inbox/Q1_2B_T006.md`). The matching
review accepts T005 within its fixed-library H1-H6 training/validation scope.
Evaluate exactly H7/H8 at N256 with the original T005 frozen coefficients,
12 numerical FD columns and accepted scientific modules. No fitting or tuning.
The task-specific adapter may change only the old in-memory case allowlists;
preserve all previous files and restore those globals after evaluation.
Record FINAL_TEST_EXPOSURE_START for BOTH cases before any solve. Save/hash
both primary predictions before analytical geometry and source diagnostics.
H7/H8 remain exposed forever after that event, including on any partial failure.
Use `scripts/run_task.py --task Q1_2B_T006`: 45 aggregate seconds, 30 per command,
remaining 600 project seconds; one administrative repair at most. Scientific
correction after exposure requires STOP/HOLD, never a rerun. Targets: 6 MiB ZIP,
8 MiB incremental, 128 MiB whole project; preserve all prior evidence.
No old-suite reruns, new cases/grids, installations, subagents or later tasks.
Return the compact packet and stop. This authorization supersedes historical
paragraphs below only for the now-authorized H7/H8 frozen final test.

## Current ticket Q1_2B_T005 (2026-10-15)

Wen supplied `Q1_2B_feature_discovery.zip` and requested implementation. This
authorizes Q1_2B_T005 v1.0 only, canonical `workflow/inbox/Q1_2B_T005.md`.
The matching T004 acceptance applies only to its N256 refinement scope.
Evaluate H1-H6 at N256 only: H1-H4 training, H5-H6 validation. Freeze H7/H8
parameters before science and never pass them to a numerical path in T005.
Use the supplied 12 columns, one full OLS, 11 fixed Ridge penalties, 31 fixed
LASSO penalties and deduplicated support OLS refits. Freeze selection before
source-support or coefficient comparison; a negative result is valid.
Preserve all old evidence and exposed cases. Run through `scripts/run_task.py
--task Q1_2B_T005`: 120 aggregate task seconds, 45 per command, remaining
600 project seconds; one diagnosed implementation repair. This ticket explicitly
sets 120 MiB project storage, 10 MiB incremental and 6 MiB return ZIP targets.
No dependency installation, subagents, reserved-test evaluation, new library,
neural work or later task. Return the compact packet and stop. Historical
paragraphs below do not override this current authorization.

## Current ticket Q1_2B_T004 (2026-10-15)

Wen supplied `Q1_2B_N256_refinement.zip` and requested implementation. This
authorizes Q1_2B_T004 v1.0 only, canonical `workflow/inbox/Q1_2B_T004.md`.
The matching supplied acceptance closes stage 3 within its frozen-transfer scope.
Run exactly C0,CX,CY,Tmix,Tani,Tcoupled at N256, six base solves, no shifted solves.
Fit once on C0/CX/CY only using accepted scaling/OLS, freeze before transfer
diagnostics; preserve transfer EXPOSED status and all prior evidence. Freeze the
diagnostic Richardson estimates before comparison to the source coefficients.
Use `scripts/run_task.py --task Q1_2B_T004`, 60 aggregate task seconds, 30 per
command, retained 600 project seconds, one diagnosed implementation repair.
Keep compact sufficient statistics and witnesses rather than persistent N256
arrays, within 4 MiB ZIP, 6 MiB incremental target and 100 MiB project cap.
Stop after return; no N512, additional fit, new models or later ticket authorized.
Historical paragraphs below do not override this current authorization.

## Current ticket Q1_2B_T003 (2026-10-15)

Wen supplied `Q1_2B_fit_review_transfer_proposal.zip` and explicitly requested
implementation. This authorizes Q1_2B_T003 v1.0 only; its canonical ticket is
`workflow/inbox/Q1_2B_T003.md`. The matching review accepts stage 2 within its
calibration scope. Historical paragraphs below do not override this authorization.
Preserve the original FULL_N128 freeze and all accepted scientific code/data.
Evaluate exactly Tmix, Tani, Tcoupled on N64,N128, no fits or SVDs. Use only
`scripts/run_task.py --task Q1_2B_T003`, with 60 task seconds, 30 per command,
the retained 600-second project ceiling, and one diagnosed implementation repair.
Numerical-quality failure stops remaining evaluations; primary predictive failure
is a valid outcome and never a reason to retune. All evaluated outcomes become
exposed. Return the compact packet and stop; no later stage is authorized.

## Current ticket Q1_2B_T002 (2026-10-15)

Wen supplied `Q1_2B_review_fit_proposal.zip` and explicitly requested its
implementation. This authorizes Q1_2B_T002 v1.0 only. Its canonical specification
is `workflow/inbox/Q1_2B_T002.md`; the preserved review package is in
`workflow/inbox/Q1_2B_review_fit_proposal/`. The matching review accepts Q1_2B
stage 1 within its three-control calibration scope. Historical paragraphs below
describe earlier handoffs; they do not override this newer ticket or live state.

Use the nine immutable T001 arrays for exactly six prescribed fits, with
FULL_N128 fixed as primary. Freeze coefficients before source/geometry
diagnostics. Do not run any Hamiltonian/eigensolver, regenerate projectors,
rerun prior suites, fit analytical features, or start stage 3. The entry point
is `scripts/run_task.py --task Q1_2B_T002`, with 30 seconds aggregate, 15 per
command, the remaining 600-second project ceiling, and one allowed repair.
All accepted scientific code/data and exposed-test records remain immutable.

Q1_2B_T002 completed one control probe and one shared fit/test batch: exactly
six least-squares fits and three SVD-only conditioning diagnostics, zero physics
calls, eight passing tests and 415 passing checks, without repairs. FULL_N128
was frozen before diagnostics; both descriptive pilot targets passed. Its
return is `workflow/outbox/Q1_2B_T002/`, with `FIT_FREEZE.json` also retained in
the task work directory. Reuse this evidence. Stage 2 is READY_FOR_REVIEW and
is not scientifically accepted; no stage-3 task is authorized.

## Current additive branch authorization (2026-10-15)

Wen explicitly authorized implementation and execution of Q1_2B_T001 v1.0 only.
The frozen supplied package is `workflow/inbox/Q1_2B_restart/`; the canonical
ticket is `workflow/inbox/Q1_2B_T001.md`. Its `SCOPE_AMENDMENT.md` supersedes only
the old absorption-observable restriction for this new two-band reduced static
interband paramagnetic q^1 branch. Preserve the original charter/addendum and
all old scientific modules. The nontrivial channel is symmetric xy/yx; the
Hall-linear channel is a zero control. No fitting or later ticket is authorized.

The matching historical CP4 scoped acceptance is supplied in
`workflow/inbox/Q1_2B_restart/prior_evidence/CP4_REVIEW_RECORD.json`; its hashes
were checked against the local CP4 return, frozen selection and exposure record.
The historical paragraphs below describe previous handoffs; live state governs.
Use `scripts/run_task.py --task Q1_2B_T001` for the single charged control probe
and science batch, with 90 task seconds, 45 per command, and the remaining
600-second cumulative project ceiling. Preserve the lock, ledger and budgets.
Stop after returning this ticket for online review.

Q1_2B_T001 subsequently completed one control probe and one science batch:
63 eigensolves, nine case/grid blocks, 64,512 base rows, eight tests and 2,207
passing checks; zero fits, repairs or old-suite reruns. Its return is
`workflow/outbox/Q1_2B_T001/`. Reuse this valid evidence; do not rerun it.
The branch is READY_FOR_REVIEW, not scientifically accepted. No later work is
authorized. See live state and the append-only ledger for consumed time.

## Role and sources

Act as Wen's local coding executor for the CMU 10-749 quantum-geometric
formula-discovery project. Read `workflow/LOCAL_AGENT_ADDENDUM.md` and follow its
local execution rules. Read `workflow/PROJECT_CHARTER.md` and
`workflow/source/ORIGINAL_PROJECT_BRIEF.txt` for scientific context.
`workflow/ONLINE_ADVISOR.md` describes the separate scientific advisor's role.

Before editing or running, inspect Git status, current code, applicable
instructions, `workflow/state.json`, `workflow/budget_ledger.csv`, and previous
returns. Preserve existing work and cumulative budgets.

## Authorization and execution

Implement and execute one ticket explicitly authorized by Wen at a time. A
ticket in the inbox or a milestone in the brief is not execution authorization.
Record authorization and check remaining limits before numerical work. Follow
current user instructions; do not ask again for authorization already given.

The initial folder setup did not authorize CP1_T001. Its proposed specification
is `workflow/inbox/CP1_T001.md`. Once authorized, follow its exact scope, resource
limits, stopping rules, and required return. Use `scripts/run_cp1.py` for the
CP1 timeout, worker/thread limits, and persistent accounting. Inspect the live
state before running it: CP1_T001 was explicitly authorized after folder setup,
and its completed return is in `workflow/outbox/CP1_T001/`. Reuse valid evidence;
do not rerun completed checks without a new instruction. The later CP1 review
and Wen's instruction authorized CP2_T001 v1.0; that integration pilot was
accepted by the online advisor within its tested scope. The review is preserved
in `workflow/reviews/CP2_review_dataset_proposal/`.

For CP2, the task-aware entry point is `scripts/run_task.py --task CP2_T001`,
which preserves task/project consumption and uses a project-wide execution lock.
Its `controls`, `science`, and `plots` phases have already run. The unchanged
`scripts/run_cp1.py` remains the historical CP1 entry point and provides shared
Windows process-control helpers.

Wen subsequently authorized CP2_T002 v1.0 only. Its entry point is
`scripts/run_task.py --task CP2_T002`; the single control probe and science batch
are complete. The frozen manifest and local caches are in
`workflow/work/CP2_T002/`, and its return is in `workflow/outbox/CP2_T002/`.
The fixed 32 train/validation Hamiltonians and eight N=128 refinements passed
local checks. The advisor subsequently accepted Checkpoint 2 within this
restricted four-energy-weight dataset scope, as recorded in
`workflow/reviews/CP2_dataset_review_CP3_proposal/`. Broader tensor/curvature
features, parameter coverage and final-test outcomes remain deferred.

Wen's next-step instruction authorized the supplied CP3_T001 v1.0 only.
`scripts/run_task.py --task CP3_T001` completed one control probe and one saved-data
fitting batch, without repairs. Its return is `workflow/outbox/CP3_T001/`.
OLS, nine Ridge fits, 25 LASSO problems and only the reached-support refits are
complete. Model selection was frozen before analytical/refinement diagnostics.
Checkpoint 3 was subsequently accepted within the restricted four-energy-weight
training/validation scope in `workflow/reviews/CP3_review_CP4_proposal/`.

Wen's instruction to proceed on CP4 authorized only CP4_T001 v1.0. Its single
control probe and science batch completed through `scripts/run_task.py --task
CP4_T001`: 16 reserved model/grid solves, zero fits, eight passing tests and 633
passing checks. The return is `workflow/outbox/CP4_T001/`. The frozen primary
model met the N=64 held-out goal; the N=128 and integral-null diagnostics are
saved without changing any coefficients. All eight reserved Hamiltonians are
now exposed and cannot be fresh tests for a retuned model. Preserve the immutable
evaluation plan and append-only exposure record in `workflow/work/CP4_T001/`.
CP4_T001 is READY_FOR_REVIEW; Checkpoint 4 is not accepted. Reuse these results.
No refitting, new cases, CP5 or other task is authorized. Prior test batches must
not be rerun to check later changes.

Use one coding agent, without subagents, research-code model/API calls, or cloud
jobs. Dependency installation requires explicit authorization. Do not change
scientific definitions, tolerances, or budgets silently. Do not create future
research modules or start later checkpoints ahead of their tickets.

## Paths and evidence

- Python source: `src/qgeom/`; scientific tests: `tests/`; configurations: `configs/`.
- Canonical task specifications: `workflow/inbox/<TASK_ID>.md`.
- Local task artifacts: `workflow/work/<TASK_ID>/` (ignored by Git).
- Compact review packets: `workflow/outbox/<TASK_ID>/` (tracked when added).
- Persistent record: `workflow/state.json` and append-only `workflow/budget_ledger.csv`.
- Curated scientific outputs: `results/`; large raw data: `data/` (ignored by Git).

Keep the copied source brief, original ticket, templates, and kit manifest intact;
create versioned follow-ups rather than rewriting historical specifications.
The initial kit manifest covers the supplied kit files, not new project files.
Do not replace live state or ledger with templates. Return actual evidence using
the supplied return template, update state and ledger, and stop after the ticket.
Local passing tests do not constitute scientific checkpoint acceptance.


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
