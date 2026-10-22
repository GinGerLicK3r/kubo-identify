# Combined geometry and coefficient-learning pilot

User request: "can you combine his method with ours, and compare which one could be more general in future".

This is a locally designed bounded implementation/comparison under that request,
not a supplied advisor ticket or a new scientific acceptance. The new request
allows selected colleague utilities to be integrated; it supersedes the earlier
publication-only instruction against copying his implementation for this task.
No whole-branch merge, unrelated solver repair, or historical experiment rerun.

Implement attributed analytic projector/energy jets, projector-trace forms and
rule-generated libraries from colleague commit 82601666d111b70e87805df7a5553cbe5b177708.
Connect them to our independent labels, tomography and smooth-coefficient APIs.
Preserve original modules, archived results and every failure.

Only the fixed Q1 local comparison in configs/QGEOM_HYBRID_Q1_PILOT_20261022.json
is authorized for execution here. Both arms share labels and exact geometry.
Arm A uses the supplied 12-term energy/geometry dictionary and LASSO/OLS.
Arm B learns all four coefficient functions from raw Delta,Sx,Sy with tomography
and cubic tensor splines. No inverse-gap feature or coefficient teacher enters B.
Analytical coefficients are post-freeze diagnostics only.

Use eight exposed ID001 textures for TRAIN/validation and four exposed ID001
textures as geometry-transfer controls; never claim these are fresh Hamiltonians.
Freeze disjoint spectral grids before any label and all predictors before test
labels. Report errors, ranks, conditioning, domain rejection and serialization.
Keep zero-channel absolute errors separate from relative nonzero-channel errors.
Stop on correctness/identifiability failure; do not adjust the declared settings.
One diagnosed implementation repair may be made, with all failed output retained.

New task cap chosen conservatively: 60 scientific/test seconds total, 25 per
command, two CPU threads, one worker. Project ceiling stays 1200; entry use
1129.5576498001883, remaining 70.4423501998117. Every numerical import/test/fit is
executed through scripts/run_framework_checks.py --task QGEOM_HYBRID_Q1_PILOT_20261022.
Read-only review and source editing are administrative. No neural training,
parameter search, new external dependencies, high-order fitting campaign or
integrated-conductivity claim. Preserve the earlier active scientific task.
Prepare code, tests, report, metrics, saved arrays/models, provenance and ledger.
This request does not require a GitHub push.
