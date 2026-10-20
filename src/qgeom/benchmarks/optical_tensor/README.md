# Optical tensor benchmark

T001 supplies the source-restricted ordered-pair optical tensor, two absorptive
targets and six independent geometric/velocity hypotheses. Its calibration
and all prior raw scientific code are preserved.

T002 uses the same common tomography and smooth-function learner. It first
freezes spectral points, roles, jet banks and the source-side coordinate chart.
TRAIN measurements determine numerical channel activity; VALIDATION selects
among the fixed spline/target-transform path. Reserved spectra and new periodic
families remain inaccessible until their respective model freezes exist.

The input chart is a declared modeling prior: invertible affine combinations of
raw gap and frequency followed by asinh, with eta fixed at 0.12. It conditions
the supplied microscopic denominator; it is not an optical coefficient formula.
Both targets retain all six measured columns in diagnostics. The code does not
search a paper answer or symbolically distill a fitted function.

Read current_optical_function_task in workflow/state.json and the T002 return
report for actual gates, errors, exposure state and remaining budget. Failed
scientific gates stop the task. No later stage or GitHub publication is implied.

The executed T002 result is FAILED: one independent fresh-jet longitudinal
response has relative L2 0.010472441653418518 (required <0.01). The selection
freeze exists, but the continuous-function freeze and periodic results do not.
All 96 spectral-final points and eight fresh-jet probes are now exposed.
OPT_F1/OPT_F2 remain unopened. See docs/OPTICAL_FUNCTION_DISCOVERY.md.
