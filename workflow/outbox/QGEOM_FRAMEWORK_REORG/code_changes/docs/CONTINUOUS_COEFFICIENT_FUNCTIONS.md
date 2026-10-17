# Continuous-domain coefficient functions (T003R3)

T003R3 retains the raw-variable dependencies selected before M7/M8 exposure,
then measures coefficient tomography over continuous warped-coordinate lines
and a Sobol surface with boundary anchors. Generic IDENTITY and LOG_POSITIVE
targets compete under relative-L2 and stabilized pointwise-q95 validation.
All three coefficients selected LOG_POSITIVE. Support guards enforce measured
coordinate extrema, the fixed rectangle and the physical gap domain.

All fixed numerical criteria passed. Fresh M9/M10 response errors have
0.205864215% equal-block RMS and 0.384592218% worst-block relative L2. This is
READY_FOR_REVIEW, not analytical proof or scientific checkpoint acceptance.
Read workflow/outbox/MITS_DC_T003R3/report.md for full metrics, failures of
rejected candidates, frozen sampling, models, commands, provenance and limits.

Generic APIs live in continuous_sampling.py and continuous_coefficients.py:
fit_coefficient_function, continuous_metrics, CoverageGuard and the serialized
ContinuousCoefficientModel. The backend, old sparse/spline learners, prior
negative returns and cumulative ledger are preserved. M7/M8 were not used.

M9/M10 and the 192 continuous spectral-final points are now exposed and are
not fresh tests after retuning. The result applies to the fixed domain,
temperature/broadening and numerical grids tested; it is not a symbolic
identity or continuum error certificate. No next task, symbolic distillation,
neural training, extra validation or replay is authorized.
