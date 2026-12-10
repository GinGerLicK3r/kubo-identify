# T007S cache repair

The separate `ULRICH_NLHE_T007S_CACHE_REPAIR` task completes the exposed-response
check without reopening or rewriting the failed original task. The old
`structured_spectral_run.responses` source and its failure records remain intact.
The working replacement is `cache_repair_run` under its own accounted task.

`qgeom.results.tensor_cache.load_tensor_block` accepts a declared path, tensor
shapes, allowed point IDs, expected local row IDs and optional SHA-256. It
rejects forbidden IDs before I/O, checks schema and identity, and aligns arrays
to the requested local-index order. There is no physical-calculation fallback.
The adapter selects feature rows using these returned indices.

The repair reused all eleven selected T007S candidates. Stable evaluations
reproduce the original 128-row predictions exactly. It read the 256 existing
T006 calibration/validation tensor blocks and checked both y;xx and x;yy:
512 blocks and 16,384 predicted values. All original response gates pass.
The worst relative L2 is 8.47099924510209e-11, below 1e-8. Reprojecting saved raw
tensors reproduces saved Hall and Ohmic tensors exactly.

Fine-versus-Richardson sensitivity is recorded separately; its largest RMS is
1.15150206298879e-08. This is a discretization diagnostic, not a rigorous
continuum bound or grounds for changing the response threshold.

Seven tiny cache-schema/control bundles passed, including deliberate row
permutation, invalid schemas, reserved access before I/O, missing-file behavior,
freeze rejection after a mocked failure, and model-hash mutation rejection.
There were no refits, search runs, new physical evaluations or reserved
predictions. IDs 128..159 remain closed.

The task used 5.333257600024808 accounted seconds. Cumulative usage is
883.9636284001009 / 900 seconds. The new freeze and return are under
`workflow/outbox/ULRICH_NLHE_T007S_CACHE_REPAIR/`; the old task remains
`NUMERICAL_IMPLEMENTATION_INCONCLUSIVE`. The new status is
`CANDIDATE_FROZEN_ON_EXPOSED_DATA`, awaiting review. This is not prospective
validation, an analytical identity or exact constant recovery.
