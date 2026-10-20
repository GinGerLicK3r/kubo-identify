# ULRICH_NLHE_T007R — Same-degree rational-solver diagnostic

Version 1.0. Status PROPOSED. Execute only when Wen forwards this package.
One active task: method development, not a new physics calculation or prospective formula test.

## 1. Question

At unchanged polynomial degrees, does better numerical conditioning and a bounded increase in iteration count improve rational recovery from the already measured coefficient table?

Do not assume that conditioning explains the failure. This experiment isolates solver behavior while holding the degree hypothesis, data, geometry, observable and normalization fixed. It may return no improvement.

## 2. Preservation and preflight

Read current AGENTS/instructions, live state, dirty git files, task ledger and any existing work first. Reuse valid completed results. Preserve the original T007 return, rejected models, protocol-deviation records and repair-timeout record. Do not reset or relabel the previous task as successful.

Verify the repaired constant-recognition eligibility guard is present. Do not repeat the full T007 search or the three passing repair assertions merely because the old process timed out. Include only genuinely affected tests for new code.

Expected input archive SHA256:
`6cf58fb7ddba182897ce058b28da72de0929937ef54f2fca93f0731fe3f619a3`.
Expected T007 exposed_table.npz SHA256 is in CONFIG. Resolve the repository path using existing outbox/work conventions; do not assume this online container path exists locally.

## 3. Information and exposure boundary

Allowed input: raw xi_minus/xi_plus coordinates, measured coefficients, T006 uncertainty/scales and T007 numerical degree records, generic numerical-method documentation.

Prohibited: published nonlinear-Hall answer, deriving target coefficients from response code, source-specific denominator factors or poles, supplied signs/constants, shared denominators across channels, new Kubo or geometry evaluations, new tomography, fits on combined 128 points, opening or predicting IDs 128..159.

IDs 0..95 remain TRAIN. IDs 96..127 are already-exposed DEVELOPMENT. They are not a fresh validation set. Select algorithm iterates and preprocessing from TRAIN only. DEVELOPMENT is used for the recorded method comparison afterward. Do not change the original zero classification or automatically set a further channel to zero.

## 4. Freeze a bounded, TRAIN-only degree shortlist

For every channel that failed the existing training-only zero test:
1. read its completed T007 numerical models (skip rank-rejected pairs);
2. sort by saved true TRAIN relative-L2 error, then parameter count, then p+q, p, q;
3. choose the first three distinct degree pairs, at most 24 pairs overall;
4. hash the shortlist before new fitting.

All degrees are from the original 71-pair schedule. Do not raise p, q, p+q or parameter caps. Do not choose a pair because of its DEVELOPMENT error. If two algorithms are compared, both must use the same shortlist.

The old three-step fit is a cached baseline, not rerun.

## 5. Two comparator backends

### A. Longer iteration control

Use the existing generic normalized rational model, but allow at most 20 linear steps, retaining the best finite TRAIN true-function residual iterate. At most 24 fits. Do not pick its iterate by development error.

If the existing function does not expose iteration history or stops on a rank failure, extend it opt-in or use a small generic wrapper; preserve all old defaults and do not duplicate a least-squares solver in the benchmark.

### B. Stabilized weighted polynomial-basis method

Implement an opt-in generic rational method inspired by stabilized Sanathanan-Koerner iteration with a weighted orthogonal/Arnoldi polynomial basis. Consult the permitted numerical source before implementation. Rebuild the polynomial basis with the current weight, record its recurrence, and evaluate at new points using that recurrence rather than unstable monomial back-conversion.

At most 20 linear steps per pair, at most 24 fits. Initialize using the prescribed neutral weight (ones), not a physics coefficient or a paper denominator. A homogeneous norm constraint may fix the P/Q scaling gauge; it must not prescribe a denominator factor. Keep the best finite TRAIN true-function residual iterate, with deterministic tie-breaking.

Read the source carefully rather than copy pseudocode blindly: recurrence dimensions, accumulation of both reorthogonalization passes, parent multi-indices, and off-sample evaluation must be independently tested. Changing the polynomial basis is not an increase of the polynomial space. No author-code installation or wholesale repository clone is needed or authorized.

This method need not converge to a global rational least-squares optimum; report cycling, stagnation and failed denominators. Do not claim that a least singular vector with a small cross-multiplied residual proves a good rational fit.

## 6. Numerical invariants

Use TRAIN-only affine conditioning and RMS scaling, restoring physical coefficient units in predictions. Preserve the original nonrectangular center/gap domain and screening coordinates.

For polynomial-basis construction, require the retained basis to span exactly the requested total-degree monomials on a synthetic full-rank fixture, and check orthogonality/recurrence reconstruction <=1e-10 relative error. Test predictions at distinct synthetic coordinates, not only the build points.

For a homogeneous coefficient solve, do not apply a 'full rank required' gate to the intentionally near-null fit vector. Instead report the full singular spectrum, denominator norm, null-direction isolation and sensitivity. Reject zero/near-zero denominator or nonfinite models. Exact representability can legitimately create a null direction; multiple unexplained null directions are an identifiability warning.

The recorded numerical safeguards must not be altered to make a physics candidate pass. No constant recognition, rational rounding, symbolic factoring or analytic-identity claim is allowed in this diagnostic task.

## 7. Generic synthetic controls before real-table comparisons

Use normalized coordinates u,v from the existing 96 TRAIN locations and the corresponding 32 DEVELOPMENT locations, so point geometry is comparable without using physical targets.

Frozen synthetic functions (implementation controls only, not source hypotheses):

S1 = (0.7 + 0.2*u - 0.11*v + 0.03*u*v) /
     (((u-0.17)**2 + 0.31**2)*((v+0.23)**2 + 0.41**2)).
Use degrees (2,4).

S2 = (0.35 - 0.21*u + 0.08*v) /
     (((u-0.17)**2 + 0.31**2)**2 * ((v+0.23)**2 + 0.41**2)**2).
Use degrees (1,8).

S3 = (u - 0.3*v) / (1 + 0.4*u*u + 0.2*v*v).
Use degrees (1,2); numerator changes sign.

Do not supply these factors to a fitter: only sample values and degrees. They are unrelated to the physical response.

At most three controls per new backend and 20 steps each. Verify stable backend relative-L2 <=1e-8 on distinct synthetic test points and finite pole-screen predictions before relying on its real-data results. Preserve failures; failure of the old baseline is not by itself a failure of the new implementation. If the new backend fails these controls, return the diagnostic without running the physical-table shortlist.

Also test serialization, arbitrary variable names, training-only scaling, invalid-domain rejection, the repaired recognition guard's unchanged behavior, and forbidden reserved-data access. No new optical/Kubo computations are needed; use existing saved fixtures where useful.

## 8. Comparable metrics and interpretation

For every backend/pair/iteration record:
- true TRAIN relative L2 and maximum stabilized pointwise error;
- cross-multiplied residual separately;
- selected iterate determined from TRAIN only;
- basis orthogonality, linear solve rank/singular spectrum, denominator sensitivity;
- post-selection DEVELOPMENT errors and valid-domain denominator screen;
- elapsed time and candidate/input/source hashes.

Use the same original coefficient gates for reporting numerical candidate accuracy: TRAIN and DEVELOPMENT relative L2 <=1e-8 and maximum stabilized pointwise error <=1e-6, with floor 1e-8*TRAIN_RMS. Poles are screened on the same admissible domain; this remains a numerical screen, not a proof.

Do not confuse these development gates with acceptance of a physical formula. No whole coefficient set is promoted and no assembled-response/final-spectrum stage opens in this task, even if individual fits pass.

Possible outcomes:
- SAME_DEGREE_RECOVERY_IMPROVED: at least one comparator reaches the original coefficient gates;
- SOLVER_DIFFERENCE_DEMONSTRATED: errors improve without reaching the gates;
- NO_MATERIAL_IMPROVEMENT: synthetic controls pass but real-table accuracy remains inadequate;
- NUMERICAL_IMPLEMENTATION_INCONCLUSIVE: synthetic/backend checks fail;
- BUDGET_STOP/BLOCKED.

A negative result does not prove the degree class inadequate, since neither algorithm is a certified global optimizer. It motivates a separately designed capacity/sampling audit, not automatic degree growth.

## 9. Generic implementation and permitted changes

A possible new module is `src/qgeom/discovery/stabilized_rational.py`; use existing package conventions.
It receives arbitrary coordinate arrays, scalar samples, numerator/denominator degrees, iteration cap and validation policy. It must not import benchmark, geometry or Kubo code.

Keep the Ulrich runner a data-loading and result-packaging adapter. Reuse existing numerical metric, domain, freeze, provenance and budget utilities. Do not silently change successful optical behavior or the default rational backend.

Implement interfaces before claiming a reproduction command works. Record exact commands actually run. Do not create a Git commit/push, install packages, invoke paid APIs, spawn agents, or run new physics.

## 10. Resource allowance

Last reviewed usage: 856.4008809001372 / 900 scientific/test/control seconds. Live ledger takes precedence.
Authorize at most 30 additional seconds total, at most 15 seconds per command, two numerical threads and one CPU worker. One diagnosed implementation repair maximum; all attempts and failed shutdown time count. Reduce each batch to remaining allowance and save partial results. Do not disguise arithmetic as untimed packaging.

Max new real-table fits: 48. Max new synthetic fits: 6. Max iterations/linear steps per fit: 20. These are ceilings, not a guarantee that all finish. No rerun of cached original fits. No use of the remaining allowance after a decisive blocker.

## 11. Return

Return `ULRICH_NLHE_T007R_SOLVER_AUDIT_return.zip` with report, config/shortlist/source freezes, generic method note and source mapping, synthetic-control results, full iteration histories, original-baseline comparison, TRAIN-chosen models, DEVELOPMENT and pole metrics, serialization/basis tests, source diff, actual command logs including terminal status, updated ledger and artifact hashes.

Return size target <=10 MiB, incremental retained working files <=25 MiB. Keep large old evidence locally and reference its hashes rather than copying the full historical repository. No reserved target values or predictions in the return.

Stop for online review. This task authorizes no full higher-degree search, new spectral samples, final tests or publication-answer comparison.
