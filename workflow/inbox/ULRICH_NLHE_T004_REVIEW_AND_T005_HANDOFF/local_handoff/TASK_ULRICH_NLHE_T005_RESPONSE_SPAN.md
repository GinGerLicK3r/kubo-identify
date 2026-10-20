# ULRICH_NLHE_T005 — Fixed-spectrum response-span and coefficient-tomography test

Version: 1.0. Status: PROPOSED until Wen explicitly forwards this task.
One active task only. This is the next step after T004, not a rerun or reinterpretation of T004.

## 1. Question and deliverable boundary

Does the accepted pointwise nonlinear Hall Kubo tensor lie in the 11-dimensional canonical candidate span at the three already specified local spectra? Can coefficients fitted using one subset of local Hamiltonian jets predict the unused response jets and another Hall tensor component?

This is coefficient tomography / representation-closure testing only. Do not perform spectral-function learning, LASSO, neural training, symbolic discovery, new Brillouin-zone integration, finite-temperature quadrature, or a published-answer comparison.

The result may be negative. Structural full rank is not response completeness.

## 2. Preflight and preservation

Read the applicable live AGENTS.md, project source/scope amendments, latest state, ledger, current source code, and T004 return. Reuse the existing repository, not a new project. Preserve unrelated and uncommitted work.

Confirm that T004's local status is `UNDERDETERMINED_BASIS`, with the scoped online acceptance of its audit recorded additively. Preserve T003's `INCONCLUSIVE_INTEGRATED_SIGNAL` outcome and the finite-T and normalization caveats. Do not overwrite state with an older template.

Check whether T005 has already been attempted. Reuse valid evidence and account for all attempts; never reset budgets. Read `INPUT_HASHES.json` and verify the required T004 files. If only the return ZIP contains them, use those exact bytes. Missing or changed essential input -> BLOCKED, not a regenerated T004 batch.

Read actual repository instructions and implementation before choosing module/file names. No Git commit or push is requested.

## 3. Fixed physical conventions

- T=0, chemical potential mu=0 for the local jets, Gamma=0.18.
- e=hbar=k_B=1; q=0; second order in the electric field.
- Center Hamiltonian `H0=diag(xi_minus,xi_plus)`.
- Spectral anchors in their existing order: (-2.0,1.5), (-0.4,2.5), (-3.0,0.2).
- The energy anchors are relative to mu. Do not reuse the global U1/U2 chemical potentials on these jets.
- Use the existing provisional S8 **unit-integral** spectral normalization. Do not attempt to reconcile or change the source normalization here.
- The target is the specified unreduced pointwise matrix trace and its accepted Hall projection, not an integrated-by-parts representative of a paper formula.

The raw backend remains `qgeom.observables.nonlinear_dc.NonlinearDCGreenFunction`. At T=0 it evaluates, at epsilon=0,

\[
\sigma^{a;bc}=\operatorname{ReTr}\{A H_a(-G^RG^R)[H_bG^RH_c+H_cG^RH_b+H_{bc}]\},
\quad G^R=[(\mu+i\Gamma)I-H_0]^{-1}.
\]

This equation is the accepted raw input, NOT a geometric target answer. Preserve matrix order, both source permutations, and the contact term.

Construct the six independent 2D raw tensor components and then apply the unchanged `project_quadratic_tensor`:

`x;xx, x;xy, x;yy, y;xx, y;xy, y;yy`.

The fitting target is `hall[...,1,0,0]`. As a post-freeze tensor-transfer diagnostic, also predict `hall[...,0,1,1]` using exactly the same coefficient vector. Do not fit an independent vector to the second component.

## 4. Reuse the 192 existing local probes

Inputs from T004:

- `local_jets.npz`: H0 (192,2,2), J (192,2,2,2), Hessian (192,2,2,2,2);
- `local_jet_candidates_h0.001.npz`;
- `local_jet_candidates_h0.0005.npz`;
- `canonical_basis_mapping.json`, `local_jet_manifest.json`, `T004_GRAMMAR_FREEZE.json`.

Array ordering is three anchors, 64 jets per anchor, in the frozen T004 draw order. At the center, J and Hessian directly supply H_i and H_ij. There is no need to reconstruct a periodic model or evaluate neighboring momenta to calculate these raw labels.

Freeze before any new raw label:
- per anchor, local indices 0..31 = coefficient calibration;
- indices 32..63 = response-withheld validation;
- within calibration, 0..15 and 16..31 are fixed disjoint stability subsets.

All 192 geometries have been inspected already. Describe the second half accurately as **geometry-exposed, response-withheld validation**, not a wholly untouched geometry-family test. No raw Kubo labels existed for these probes in T004.

No new jets, spectral anchors, global models, or step sizes may be added. No response-driven reordering or resampling.

## 5. Exact canonicalization, without physical term selection

Use the 11 names/order in the supplied T004 mapping:

`G1, G3, G4[-], G4[+], G6[-], G6[+], O1, O3[-], O3[+], D1[-], D1[+]`.

Their full definitions remain the T004 grammar. Use those definitions unchanged. Every candidate is Hall-projected before a tensor component is selected. No spectral factors such as inverse gaps, Gamma weights, or occupation functions are multiplied into the columns.

The removed original names are represented by exact multiples in `canonical_basis_mapping.json`. Verify that the 11 columns reconstruct all 19 stored columns with max absolute discrepancy <=1e-12 or normalized discrepancy <=1e-10. This is algebraic canonicalization, not pruning according to the Kubo response.

Do not expect all 11 fitted coefficients to be nonzero. Do not eliminate, round, sign-constrain, or sparsify any of them in this task.

## 6. Predetermined derivative-error control

Only derivatives of g and Omega had a local finite-step approximation in T004. Its two cached central-difference steps are h=0.001 and h/2=0.0005. Construct the full canonical tensor features

\[
\Phi_R=\frac{4\Phi_{h/2}-\Phi_h}{3}.
\]

Under a smooth noncrossing quadratic local Hamiltonian, central differences have an expansion in even powers of h, so this cancels the leading h^2 term. This numerical construction uses features only, not response values or desired coefficients.

Use Phi_R as the **predeclared primary** feature backend; call it `richardson_from_T004`, with estimated O(h^4) truncation. It is NOT analytical geometry. Fit the two unextrapolated backends only as resolution diagnostics, not alternative candidates selectable after validation.

No new geometry or derivative backend is implemented here. Keep both original arrays and the primary combination. Record cancellation/roundoff warnings rather than silently declaring an exact derivative.

## 7. Training-only scaling and reuse of generic tomography

For each anchor separately, compute each canonical column RMS `d_a` from the primary y;xx calibration matrix (32 rows). Reject nonfinite or zero columns; do not replace them. Do not center.

After computing calibration labels, let `b` be their RMS. If RMS<=1e-10, return `INCONCLUSIVE_LOCAL_SIGNAL` and save the actual values; do not replace the anchor.

Use:

`Z = Phi / d`, `t = y / b`.

Use the SAME primary-calibration d and b for both step-diagnostic fits and all later predictions. Coefficients in original units are `beta = b*theta/d`.

Pass `(3,32,11)` normalized matrices and `(3,32)` normalized labels to the existing `qgeom.discovery.tomography.tomograph_coefficients`, with the two 16-row calibration stability subsets. One unique group ID and one set of fixed spectral coordinates per anchor are required.

The primary fit and the two diagnostic-step fits require at most 9 full coefficient vectors plus 18 subset vectors (27 small least-squares solves). They are not a hyperparameter search. No full-64-jet fit is permitted, and validation labels must never enter these solves.

Rank threshold for separate structural checks: sigma_j/sigma_1 >1e-10. Require rank 11 and RMS-scaled condition <=100 for calibration and both calibration subsets. Validation-feature rank may be reported but cannot change the split.

Generic tomography already works with arbitrary channel count. Do not write a second Ulrich-specific least-squares algorithm. A thin data/scaling/prediction wrapper is sufficient.

## 8. Stage order and freezes

### A. Design freeze

Persist `T005_DESIGN_FREEZE.json` before new responses, containing all input/source hashes, anchors, exact index lists, canonical map, feature-error policy, scaling policy, tolerances, resource limits, and the response normalization. All raw evaluation attempts must be logged.

### B. Calibration raw data and checks

Calculate the six raw tensor components ONLY for the 96 calibration probes. Assemble the full tensor and apply the accepted Hall projector. The y;xx component alone enters coefficient fitting. Save the other components for post-freeze checks; they must not select coefficients.

At local indices 0,15,31 of each calibration bank, compare all six components with the existing independent `eigenbasis_diagnostic` from the T001 benchmark. Maximum 54 diagnostic component checks. Require relative L2<=1e-10 OR maximum absolute difference<=1e-12, reporting both.

Check the already-defined tensor symmetries, Hall projection, idempotence and zero cubic-power identities to normalized error<=1e-10. No final geometric formula is used in any check.

### C. Coefficient calibration freeze

Run the fixed three feature-backend fits using calibration only. For the primary backend require:
- per-anchor calibration relative L2 residual <=1e-8;
- coefficient subset discrepancy <=1e-6 in normalized theta coordinates;
- finite restored coefficients and successful scaling round trip <=1e-12 relative;
- structural rank/conditioning gates above.

Record all primary and diagnostic failures. If the primary fails, stop before generating validation raw labels. Do not substitute whichever backend fits best.

When the gates pass, persist `T005_COEFFICIENT_FREEZE.json`, including full-precision coefficients/scales, source hashes, and calibration data hashes. There is one shared coefficient vector per spectral anchor.

### D. Tensor-component transfer on calibration probes

Use the frozen y;xx coefficients to predict x;yy on the calibration probes, without refitting. Require per-anchor relative L2 <=1e-8, or absolute RMS<=1e-12 only for the near-zero branch (raw RMS<=1e-10). Keep the branch explicit. Failure -> stop; no validation-label exposure.

### E. Response-withheld validation

Only now compute the six raw components for the 96 validation probes. Predict both y;xx and x;yy from the already frozen coefficients and the cached primary features.

For each of the six anchor/component blocks, require relative L2 <=1e-8, or the same predeclared absolute near-zero criterion. No coefficient updates and no final whole-bank refit.

This is a fixed-spectrum local representation test, NOT spectral extrapolation or full periodic-Hamiltonian generalization.

## 9. Error interpretation and diagnostic outputs

Report for each backend/anchor/component/subset: absolute RMS, relative L2, maximum absolute residual, raw signal RMS, and coefficient/scaling data.

Also compute, without refitting, the change in predictions when frozen primary coefficients are applied to fine-step rather than Richardson features. This estimates a feature-resolution sensitivity; it is not a rigorous continuum error bound. Report the coarse/fine/Richardson coefficient sequence in physical units, without rounding coefficients toward simple constants.

If the primary residual is well above the derivative-sensitivity scale and stable under the recorded feature changes, the library or chosen local-representation assumption is suspect. If residuals track numerical differentiation errors, return `INCONCLUSIVE_DERIVATIVE_ACCURACY`. Neither outcome authorizes a larger grammar or a new derivative calculation in T005.

In particular, do not eliminate a term because its integral vanishes, and do not add a total derivative to force pointwise agreement. Integrated-equivalence discovery remains separate.

## 10. Statuses and stops

Use one explicit scientific status:

- `RESPONSE_SPAN_SUPPORTED`: all fixed primary calibration, tensor-transfer and response-withheld validation gates pass;
- `SPAN_NOT_ESTABLISHED`: reliable nonzero residual or tensor-transfer mismatch; distinguish incomplete grammar from representation ambiguity without asserting either as proved;
- `INCONCLUSIVE_DERIVATIVE_ACCURACY`;
- `INCONCLUSIVE_LOCAL_SIGNAL`;
- `BLOCKED_MISSING_INPUT`, `FAILED`, or `BUDGET_STOP`.

Do not call the result an exact formula, successful energy-function discovery, or a replication of the complete published nonlinear Hall conductivity. T003's earlier status stays unchanged.

## 11. Source boundary and code scope

Do not read or insert Ulrich's final geometric coefficients, named dipole decompositions, or online answer-key algebra. The only allowed response input is the accepted raw Green-function evaluator and its fixed projection. The T004 grammar and its index identities are permitted design inputs.

Preserve all existing response, geometry, and generic discovery implementations. Add a small Ulrich adapter such as `benchmarks/ulrich_nlhe/response_span_run.py`, a task config, focused tests, and the accounted runner entry. If a generic coordinate-map/prediction helper is genuinely needed, keep it independent of paper/observable names and document/test that change. Do not duplicate tomography, symbolics, or data-freeze machinery.

A concrete repository command must be labeled IMPLEMENT FIRST until the command interface exists. Return only commands actually executed as reproduction evidence.

## 12. Fixed execution limits

Latest reviewed usage: 778.2625008002343/900 s. The live append-only ledger is authoritative.

- Task allowance <=60 numerical/test/control subprocess seconds, across all attempts.
- Per command <=30 s, always bounded by the smaller remaining task/project amount.
- CPU only, <=2 numerical threads, <=1 worker, <=1 diagnosed repair cycle.
- At most 192 production local probes, six independent raw components each (1152 scalar component evaluations); at most 54 existing eigenbasis diagnostic component checks; no added physical cases.
- At most 27 small least-squares solves as specified. Focused synthetic tests may use at most 12 additional small scalar response checks and no global grids.
- Zero new geometry grids, global BZ integrations, energy/frequency sweeps, new spectral anchors, neural runs, or symbolic searches.
- Working-memory target 2 GiB, advisory unless enforced; record peak or unavailable. Return target <=10 MiB. Reuse input arrays locally and include only the small local-probe evidence, not repeated historical archives.
- No installations, paid APIs, agent spawning, or automatic GitHub push.
- Count failures/interruptions. Batch small deterministic stages to avoid repeated startup, but retain freeze order and stopping gates.

## 13. Required return

Return `ULRICH_NLHE_T005_return.zip` with:

- report and explicit scientific decision;
- both freeze files when reached; exposure/event logs;
- local raw tensors, restored coefficient arrays, per-step fits, scales, primary feature matrix, and prediction/residual arrays for each opened stage;
- calibration/subset/rank/conditioning diagnostics, tensor-transfer and response-withheld validation errors;
- derivative-sensitivity comparisons;
- original-to-canonical map and exact data/source hashes;
- changed scientific code/tests or diff, import-boundary test, git status before/after;
- actual test output, commands, versions, memory measurement, updated append-only state/ledger, manifest;
- one proposed next step, never an automatically executed continuation.

Stop after packaging. A successful local run requires online review before spectral-function sampling or symbolic recovery.
