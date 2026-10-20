# Ulrich geometric identifiability — T004

**ULRICH_NLHE_T004 v1.0: UNDERDETERMINED_BASIS.** The prescribed 19-channel
Hall-projected library has rank 11 on all four periodic grids and every fixed
spectral anchor, half-bank and FD step. Eight tensor-algebra relations explain
the redundancy. An explicit canonical 11-channel map is retained in the return.

Five focused tests and 311 numerical checks passed. Gauge, orbital covariance,
independent interband metric, two-band identities and derivative refinement
checks passed. The six periodic IBP fields have zero discrete BZ means to
roundoff, despite locally nonzero divergences. Their product expansions show
the expected finite-difference refinement. Unknown spectral coefficients
cannot be freely quotiented by these integrated identities.

All eight T003 raw arrays were reused; zero Kubo evaluations or coefficient fits
were performed. The reduced span is structurally plausible on these probes,
but whether the Kubo response belongs to it remains untested. T003 stays
INCONCLUSIVE_INTEGRATED_SIGNAL; prior normalization and finite-T limits remain.

Task use 56.976270799991/70 seconds; cumulative 778.262500800234/900.
No numerical repair or scientific setting change; one prospective execution
batching adjustment reduced startup overhead. Full report, arrays, code/diff,
tests/logs, freezes and accounting are in the
[return packet](../workflow/outbox/ULRICH_NLHE_T004_return.zip).
Stop for review. No next task or GitHub push is authorized.
