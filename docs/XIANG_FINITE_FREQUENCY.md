# Xiang finite-frequency calibration

XIANG_FF_T001 version 2.0 implements the supplied microscopic density-matrix
Eqs. (5)-(7) in the globally insulating two-band sector. It adds an explicit
band-harmonic response and an independent orbital Liouville solve, plus generic
complex-to-real harmonic helpers. The prescribed projector geometry and bare
velocity columns are combined with raw labels only in the existing dataset/tomography APIs.

The fixed calibration contains three 24 by 24 periodic models, three subgap
frequencies per model and two symmetric tensor projections. Local tomography
uses eight prescribed spectra and a structure-only frozen bank of 12 current
jets. Its output is a measured coefficient table, not a coefficient-function
model. No spline, dependency selection, LASSO, neural or final-test work is
authorized by this task. The prior Q1 and DC branches remain preserved.

Read the live `current_calibration_task` in `workflow/state.json` for execution
status, and `workflow/outbox/XIANG_FF_T001/report.md` once packaged. The packet
contains exact conventions, source mapping, frozen designs, metrics, commands,
logs, source snapshots and the cumulative ledger. Reading those results is the
default; the accounted reproduction command must not be rerun after completion
without separate authorization. This task does not authorize a GitHub push.
