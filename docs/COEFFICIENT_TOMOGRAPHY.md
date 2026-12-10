# Coefficient tomography and smooth energy dependence (T003R)

MITS_DC_T003R separates coefficient identifiability from functional learning.
At each spectrum, eight fixed local Hermitian current jets yield three coefficients.
These are obtained by unregularized overdetermined inversion of independently
computed matrix Kubo labels against velocity squares and projector metric. A generic cubic tensor
spline learns only the resulting coefficient table using raw individual energies
and the ticket's internal asinh coordinate warp.

The fixed run FAILED validation: C_plus 1.072816570%, C_minus 0.612539354%,
and C_g 0.917560404%, against a strict 1% requirement for each. All 178 measured
spectra passed tomography and every spline solve passed its KKT criterion. This
supports local coefficient identification but does not establish an accepted
energy-dependent function. No thresholds or settings were changed.

Read `workflow/outbox/MITS_DC_T003R/report.md` and its machine-readable evidence.
The 19 spectral-final points and M7/M8 remain unexposed. The saved candidate model
and numeric surface samples are unaccepted diagnostics; no coefficient freeze
exists. Generic inversion, spline fitting, basis/geometry/scaling, serialization,
and gate tests passed. The real spectral-final/global branches were not executed.

New generic APIs are `qgeom.tomography.coefficient_tomography` and
`qgeom.coefficient_table.SmoothCoefficientTableModel`. Benchmark orchestration
lives in `qgeom.mits_dc_tomography_run`. The baseline and failed T003 are preserved.
Do not rerun the stopped task or discover all scientific tests. No next task is
authorized; return for review.
