# ULRICH_NLHE_T008: prospective spectral verification

The unchanged T007S candidate passed on all 32 originally reserved spectra,
IDs 128–159, on the existing 64-jet geometry bank. All 128 response blocks
(4,096 predicted target values) met the original gates. Worst relative L2:
2.476141423670207e-11 against the 1e-8 limit. Aggregate relative L2:
1.2694542633081777e-11. Tensor identities had maximum normalized residual
1.511322981318259e-16 against 1e-12.

The new `qgeom.benchmarks.ulrich_nlhe.reserved_spectra_run` adapter checks the
accepted candidate and immutable input/source hashes, freezes the plan, runs
seven mock access guards and an exposed-ID-0 wiring control, then freezes each
batch's predictions before independent raw Kubo evaluation. It reuses the
stable factored evaluator, homogeneous feature scaling, affine jet transform,
raw response and full-tensor Hall projector without changing them. Twenty-four
vectorized calls cover exactly 12,288 raw scalar component evaluations.

No fitting, search, tomography, constant recognition or new geometry occurred.
All old task guards, failures and artifacts are preserved. IDs 128–159 are now
exposed and cannot be treated as fresh holdouts in later work.

This is prospective spectral transfer of a construction-informed numerical
candidate at fixed T=0, mu=0 and Gamma=0.18, within the original spectral domain
and provisional S8 unit-integral convention. It does not settle an exact
identity, new geometry-family transfer, arbitrary temperature/broadening,
normalization, or converged periodic/integrated response.

The fine-versus-Richardson diagnostic has maximum block RMS
1.2331873182704186e-08. It is a derivative sensitivity diagnostic; it does not
change the response gates or certify a continuum limit.

The two actual accounted commands and their outputs are saved in
[the return](../workflow/outbox/ULRICH_NLHE_T008/report.md) and
[EXECUTED_COMMANDS.md](../workflow/outbox/ULRICH_NLHE_T008/EXECUTED_COMMANDS.md).
Task usage was 6.124671300058253 / 15 seconds; project cumulative usage is
890.0882997001592 / 900 seconds. No repairs were needed.

The task is closed for review. The candidate freeze remains unchanged; a
separate prospective result freeze records this test. No next task or push
is authorized.
