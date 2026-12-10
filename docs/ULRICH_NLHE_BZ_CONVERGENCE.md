# Ulrich nonlinear Hall BZ convergence — T003

**ULRICH_NLHE_T003 v1.0: INCONCLUSIVE_INTEGRATED_SIGNAL.** All four fixed U1/U2 cases passed the
prescribed N96/N128 refinement and shifted-N96 gates. None meets the separate
resolved-nonzero criterion: abs(I128)>5*max(0.01*abs(I128),0.001*R128,1e-10).
All four are CONVERGED_CANCELLATION_DOMINATED. This does not assert zero response.

| Case | I128 | R128 | epsilon | abs(I128-I96) | shifted N96 drift | abs(I128)/(5 epsilon) |
|---|---:|---:|---:|---:|---:|---:|
| U1, -2.9 | -0.004714247055 | 1.33952935 | 0.00133952935 | 2.67766e-09 | 8.06391e-10 | 0.703866 |
| U1, -3.35 | -0.003793631126 | 2.36922651 | 0.00236922651 | 1.21667e-07 | 2.42051e-07 | 0.320242 |
| U2, -3.05 | +3.050558959e-05 | 2.481515 | 0.002481515 | 2.04287e-08 | 1.56756e-09 | 0.00245863 |
| U2, -3.5 | +0.003010999324 | 1.8072074 | 0.0018072074 | 2.0551e-09 | 1.60736e-11 | 0.333221 |

The unchanged T=0, Gamma=.18 raw Green-function backend and full-tensor projector
were used. The exact N12/N20 evidence was reused. Only N32/48/64/96/128 and
half-cell shifted N96 were newly evaluated; no model or threshold tuning occurred.
The generic scalar diagnostic is implemented in `validation/bz_convergence.py`, with the
bounded adapter in `benchmarks/ulrich_nlhe/bz_convergence_run.py`.

Seven tests, 16 spot residuals and 178 pipeline checks passed. The
largest full-projector spot absolute error is 8.67362e-19.
All arrays are finite and minimum gap is 2.88. All N64/N96/N128
signs are stable, but coarse sign flips and large cancellation remain in the record.
No numerical refinement is interpreted as a universal convergence proof.

The provisional S8 normalization discrepancy and failed T001 finite-T quadrature
remain unresolved. No geometry, learning, symbolic search, new final holdouts or
GitHub push occurred. Stale active-task/latest-return pointers were reconciled
with history, preserving earlier task states, outputs and the ledger prefix.

Task use: 6.420454000006/125 seconds; cumulative 721.286230000244/900 seconds.
No repairs were needed. The full
[return packet](../workflow/outbox/ULRICH_NLHE_T003_return.zip) contains arrays,
diagnostics, source/diff, freezes, commands/logs, provenance and updated accounting.
Stop for scientific review; no next task is authorized.
