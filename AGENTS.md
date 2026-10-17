# Canonical machine learning program

## Subsequently authorized framework reorganization

On 2026-10-17 Wen supplied qgeom_framework_reorg_handoff.zip and explicitly requested
reorganization and a GitHub update. QGEOM_FRAMEWORK_REORG authorizes API refactoring,
bounded tests, documentation and pushing the existing feature/two-band-workflow review
branch, with no merge or new physics task. This supersedes earlier task-specific no-push
restrictions for this update. Read maintenance_task in the live state and its return report.
Preserve the scientific active task, all previous outbox bytes, failures, freezes and budgets.

Generic code lives in core/, observables/, geometry/, discovery/, validation/, results/;
paper-specific code is in benchmarks/. Old flat paths are deprecated aliases to one
implementation. Use scripts/run_framework_checks.py for bounded accounted checks.
Never run historical experiment tests through unrestricted discovery. See
docs/architecture.md and docs/discovery_workflow.md for current APIs and limits.

"Machine learning program", "machine learning project", "Kubo identity repository",
and "kubo-identify" mean this Q1_2B two-band project exclusively. Remote:
https://github.com/GinGerLicK3r/kubo-identify.git

## Scientific scope

Use the supplied Nguyen-Kozii manuscript's reduced static interband paramagnetic
kernel, through first order in external q_x, in the symmetric xy/yx channel.
Generate labels through the independent matrix/Kubo path. Construct geometry
from numerical projector differences. Learn coefficients in the fixed 12-term
energy/geometric library using LASSO and least-squares refits, then test frozen
coefficients on separate Hamiltonians. This remains the preserved sparse baseline.
After the documentation request, the user explicitly requested neural learning
of energy dependence on 2026-10-16. Q1_2B_NN001 implements that separate pilot:
raw (Delta,Sx,Sy) enter a 3-32-32-4 coefficient network multiplying numerical
geometry, without prescribed inverse-gap features in the neural loss.

## Current evidence and authorization

Read workflow/state.json and workflow/budget_ledger.csv before scientific work.
Q1_2B_T001-T005 have scoped acceptance. T006's frozen H7/H8 predictions passed
their numerical criteria and await scientific review. H1-H8 are already exposed;
none are fresh tests for a newly tuned model. Preserve frozen Q1 outbox packets,
selection/exposure records, and the cumulative historical ledger.

The earlier 2026-10-16 request authorized cleanup and sparse-model documentation.
The later explicit request superseded its no-neural restriction for Q1_2B_NN001.
That pilot completed one initialization, 4000 Adam updates and a fixed L-BFGS
phase. Eight tests and 370 numerical checks passed, but new-test neural response
errors were 2.23% and 1.73%, failing its 1% goal. Post-hoc symbolic fitting ranks
Sx/Delta and -Sy/Delta highest for the first two channels; coefficient-recovery
errors remain too large to claim reliable formula discovery. The result is
READY_FOR_REVIEW, with all negative findings preserved. NN_H9/NN_H10 are now
exposed and cannot be fresh tests after retuning. Do not repeat the completed
pilot, spend its remaining allowance, or start a new experiment without a new
explicit request. No prior scientific acceptance was added by this local run.
Do not run tests/test_q1*.py casually: these are accounted historical experiments.
Use python -m qgeom verify and tests/test_evidence.py for portable, read-only checks.

## Project organization

- src/qgeom/q1*.py: scientific implementation and historical ticket evaluators.
- configs/Q1_2B_*.json: frozen numerical experiment specifications.
- workflow/inbox/Q1_2B*: source manuscript, specifications, and reviews.
- workflow/outbox/Q1_2B*: immutable results and exact executed-source snapshots.
- workflow/work/Q1_2B*: local historical working files, ignored by Git.
- docs/: current physics and usage; output/pdf/: current paper.
- docs/NEURAL_PILOT.md: the separate neural method, limitations and saved-model usage.
- workflow/outbox/Q1_2B_NN001/: frozen neural weights, metrics, plots and provenance.

Old instruction copies inside immutable evidence describe past execution only;
they do not override these current instructions or authorize reruns. The generic
susceptibility/STLSQ package and optical-absorption branch are retired from the
active source. Do not reintroduce them as this project. Preserve unrelated user
work and the original starter kit outside the repository. Use one coding agent.

## Subsequent controlled function comparison

Wen explicitly authorized Q1_2B_NN002 with a 300-second aggregate calculation
ceiling. The comparison completed on 2026-10-17 and awaits review. Read the live
state and docs/FUNCTION_COMPARISON.md. A generic spline coefficient model and
three local bounded spline MultKAN seeds used controlled scalar tilts and gap
scales. Fresh-test aggregate response errors were 0.0747% (spline) and 0.1462%
(validation-selected neural seed). All seeds passed response criteria, but two
failed the C1 coefficient criterion. Preserve those negative findings and the
initial static-test false positive together with the passing saved-source audit.
NN002 F7/F8 are now exposed geometry families. Do not reuse them as fresh tests,
repeat training, or spend the unused task allowance without a new request.
This task did not run symbolic regression or promote any scientific checkpoint.

## Matched-spectrum identifiability pilot

On 2026-10-17 Wen authorized the proposed matched-spectrum/different-geometry
pilot, Q1_2B_ID001. It completed within its 180-second calculation cap and awaits
review. Read workflow/state.json and docs/ISOSPECTRAL_IDENTIFIABILITY.md.
Eight diverse textures reduced the median scaled condition number from 772.8
for narrow controls to 4.66. Direct pointwise coefficient recovery transferred
to four new geometry families with 0.06527% aggregate response error and passed
the fixed coefficient goals. This is a coefficient table at sampled spectra,
not a new neural model or symbolic discovery. N128/N256 coefficient errors
decrease by approximately fourfold. I09-I12 are now exposed; preserve all
prior returns and the ledger. No further task, training, or rerun is authorized.

## Subsequently authorized homogeneous DC benchmark

Wen supplied mitscherling_dc_next_handoff.zip and requested implementation on
2026-10-17, authorizing MITS_DC_T001 only. This explicitly adds the finite-Gamma,
q=0 longitudinal DC benchmark in place while preserving the q1 branches.
It completed under its 150-second task/45-second command limits and awaits
review. Read docs/MITSCHERLING_DC.md and live state. The frozen four-term library
fit passes all final-test blocks; N96 diagnostics reveal mesh sensitivity.
No source final-formula comparison was performed locally. Preserve the strict
source boundary in workflow/inbox/mitscherling_dc_next/SOURCE_BOUNDARY.md for
this return. M5/M6 are exposed; do not rerun or retune. No next task, Hall
benchmark, neural extension, dependency install, push, or merge is authorized.

## Spectral-projector backend intervention

Wen's subsequent mits_dc_bias_handoff.zip request authorized MITS_DC_T002 only.
It completed using all 36 provenance-matched N64 label blocks from T001 and
awaits review. Read docs/SPECTRAL_PROJECTOR_BACKEND.md and the T002 return.
The general spectral projector derivative agrees with independent matrix
elements, phase tests and analytical diagnostics below 1e-10. The forced old
support's D1 coefficient collapses to zero in floating point. The unchanged
LASSO path selects five terms, including two approximately 1e-13 coefficients;
preserve them and do not claim exact minimal support or a proved identity.
Report category A concerns the finite-difference compensation hypothesis only.
The initial, overly restrictive category B calculation and its reporting-only
correction are preserved in the packet. No source-formula comparison occurred.
M5/M6 are previously_exposed_diagnostic data, never fresh evidence for this fit.
The spectral backend is preferred when dH/dk is supplied; projector_fd remains
available and the historical T001 executor now requests it explicitly.
Preserve all prior returns, selection records and cumulative accounting.
No next experiment, continuum extrapolation, training, push or merge is authorized.

## Smooth functional discovery implementation and negative result

Wen subsequently authorized MITS_DC_T003 through mits_dc_smooth_coeff_handoff.zip.
The generic spline/group-sparse functional-discovery layer is implemented;
read docs/SMOOTH_COEFFICIENT_DISCOVERY.md and the T003 return. Preserve the
LASSO baseline. Only raw xi_bar/gap and five prescribed structures enter the
learner; no prior learned constants or paper spectral weights are model inputs.
The fixed benchmark FAILED validation: the best support refit had 335.784%
RMS relative error and 723.748% worst-block error, despite converged KKT and
passing geometry/implementation checks. All seven smoothness fits, 17 group
points and three support refits are preserved. No selected model or selection
freeze exists. M7/M8 have no response/feature exposure; M5/M6 were not reevaluated.
No coefficient-surface diagnostic grid was computed because it requires a
valid freeze. Do not bypass the saved STOP or use the remaining allowance for
retuning. No symbolic, neural, Hall, new task, push or merge is authorized.

## T003 coefficient tomography revision

Wen authorized MITS_DC_T003R through mits_dc_t003r_handoff.zip. The separate
generic tomography and coefficient-table spline implementation is complete.
Read docs/COEFFICIENT_TOMOGRAPHY.md and the live state/return. Tomography passed
at all 178 train/validation spectra, but C_plus validation is 1.072816570%,
failing the unchanged strict 1% criterion. C_minus and C_g passed validation.
No accepted model, spectral-selection lock, or coefficient-function freeze
exists. All 19 reserved spectral-final targets and M7/M8 remain unexposed.
The saved 81x81 coefficient samples describe an unaccepted candidate only.
Preserve this STOP, every prior return and the cumulative ledger. No retuning,
rerun, next task, final-data exposure, training, symbolic work or push is authorized.

## Automatic spectral-dependency revision (T003R2)

Wen authorized MITS_DC_T003R2 via mits_dc_t003r2_handoff.zip. Read live state
and docs/SPECTRAL_DEPENDENCY_SELECTION.md. The generic selector reused all
178 train/validation tomography rows and the full-2D path. Selection and the
19-point spectral coefficient test passed, with dependencies xi_plus, xi_minus,
and both selected from data for C_plus, C_minus and C_g respectively. Both
freeze files are preserved. The task FAILED global transfer: nine of ten
M7/M8 blocks exceed 1%, with 57.70755% equal-block RMS (limit <0.5%).
M7/M8 and all 19 spectral-final targets are now exposed; they are never fresh
tests after retuning. Preserve all failures, prior returns, models, freezes and
cumulative accounting. No next task, retuning, rerun, symbolic distillation,
neural training, source-formula comparison, push or merge is authorized.

## Continuous-domain coefficient revision (T003R3)

Wen authorized MITS_DC_T003R3 via mits_dc_t003r3_handoff.zip. Read the live
state and docs/CONTINUOUS_COEFFICIENT_FUNCTIONS.md. The continuous sampling,
generic IDENTITY/LOG_POSITIVE transforms, pointwise-tail metrics and measured
support guards are implemented. All three coefficients selected LOG_POSITIVE.
All continuous coefficient gates and ten fresh M9/M10 blocks passed: 0.205864%
equal-block RMS and 0.384592% worst-block relative L2. Status READY_FOR_REVIEW
is local numerical completion, not scientific acceptance or an analytical proof.
M9/M10 and all 192 new spectral-final targets are now exposed. M7/M8 were not
used in this task. Preserve prior negative results, every rejected candidate,
both freezes, exposure history and cumulative budgets. No next task, symbolic
distillation, neural training, refit, replay, push or merge is authorized.

Framework reorganization completed locally: READY_FOR_REVIEW, 18 suite checks plus a focused constant-API check and
three small examples passed. Prior evidence is unchanged; scientific acceptance and
exposure status are preserved. The remaining cumulative budget is recorded in live
state. GitHub publication of this return is authorized; no next physics task is.
