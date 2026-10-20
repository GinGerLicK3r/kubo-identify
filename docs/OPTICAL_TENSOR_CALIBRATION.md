# Source-restricted optical tensor calibration

OPTICAL_T001 adds a generic complex interband current-current tensor and a
Hermitian absorptive projection. The two targets are Re(sigma_abs_xx) and
Im(sigma_abs_xy). Their labels use the supplied raw ordered-pair formula; the
independent structure path supplies all six prescribed metric, curvature and
velocity channels. The existing dataset and tomography APIs are reused.

This task is limited to four exposed spectral settings with sixteen fixed local
current jets, plus an N=12 periodic orientation pair at one exposed frequency.
It produces coefficient tables, not learned energy functions. The source paper
answer is outside the handoff and is not searched or compared. Prior knowledge
of related identities is disclosed in the return's SOURCE_MAPPING.md.

Read current_optical_task in workflow/state.json and the packaged report in
workflow/outbox/OPTICAL_T001/report.md for actual completion status and errors.
The return includes frozen designs, complex arrays, all coefficients, diagnostics,
source changes, tests, commands, versions and the unchanged cumulative accounting
history. No subsequent training or GitHub publication is authorized here.

The first run completed with status READY_FOR_REVIEW: 12 targeted tests and
336 numerical/provenance checks passed. All eight tomography cases had rank six;
the largest scaled full/half condition number was 11.4903. Maximum physical
reconstruction relative L2 was 1.183e-15 and half-bank coefficient disagreement
6.251e-15. Both N=12 controls had minimum gap 2.8. The accounted run used
3.9106504 seconds, bringing the cumulative total to 588.0948704/600 seconds.
These are measured local checks, not scientific acceptance or a fitted energy
function. All 48 coefficients, including small nonzero decoy coefficients,
are preserved in the return. No repair or retuning occurred.
