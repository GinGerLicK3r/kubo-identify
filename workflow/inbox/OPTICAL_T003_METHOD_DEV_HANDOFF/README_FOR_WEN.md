# OPTICAL_T003 — next local-Codex handoff

## Forward this single task

`TASK_OPTICAL_T003_RATIONAL_METHOD_DEV.md`

This is the next **bounded method-development** step after optical T002R failed the maximum-error validation gate. It is **not** a new physics observable and **does not** open any final tests.

The problem it addresses is very specific:

- optical Kubo labels and coefficient tomography passed;
- continuous Hall-coefficient spline interpolation failed locally (maximum 2.135% error);
- we now compare two generic pole-free alternatives using **only** already exposed data.

The alternatives are:

1. a positive-Bernstein-denominator, Chebyshev-numerator rational coefficient surface;
2. a globally smooth, positive-weight rational Shepard/barycentric interpolant.

Both are source-blind: the learner receives `Delta`, `omega`, and measured coefficients, **not** the optical paper's answer or hand-selected frequency poles.

The development target is an exposed-data maximum physical response error below 0.8%, but meeting it is **not yet scientific acceptance**. If a candidate looks promising, online will preregister a new validation task before touching any reserved data.

This work is within the existing 900-second project ceiling, provided the live ledger agrees; at most 75 extra scientific-command seconds are authorized for the local task.

Requested return: `OPTICAL_T003_METHOD_DEV_return.zip`.
