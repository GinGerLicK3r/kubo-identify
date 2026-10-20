# ULRICH_NLHE_T006 — Spectrum-varying coefficient tomography

Version 1.0. PROPOSED until Wen forwards this task. One active task only.

## 1. Scientific question and limit

Can the accepted 11-coordinate pointwise Hall representation support independently measured coefficients at a new range of two-band energies, with the same raw observable and generic tomography solver?

Produce a coefficient table for later independent symbolic searches. Do NOT fit an energy function, run LASSO, train a neural network/spline, perform symbolic regression, or compare to a published geometric answer in this task. A fixed-spectrum coefficient measurement is not itself functional discovery.

T005 is accepted only for response-span closure at its three spectra and prescribed probes. Preserve the source-normalization caveat, unvalidated finite-T integration, T003 integrated-signal status, and all original failures. Do not retroactively relabel old exposed data as final tests.

## 2. Preflight, repository and input integrity

Start in the existing checkout. Read applicable AGENTS.md and scope amendments, actual latest state, ledger, code and T005 results. Check for an existing T006 attempt before doing work. Reuse valid evidence; count failures/interruptions; never reset cumulative usage.

Use T005's exact input data and canonical grammar. `INPUT_HASHES.json` specifies expected identities. Required:

- T004 `local_jets.npz` and both local candidate tensor caches;
- T004 `canonical_basis_mapping.json`;
- T005 `features.npz`, coefficient/design freezes, and summary;
- unchanged raw nonlinear DC evaluator, generic Hall projector and generic tomography.

Do not regenerate T004/T005 to repair missing inputs. Missing essential data or unexplained changed scientific definitions -> BLOCKED. Do not overwrite newer local state with the review snapshots. No commit or GitHub push is requested.

## 3. Observable and spectral coordinates

Keep T=0, mu=0, Gamma=0.18, q=0, e=hbar=kB=1 and the provisional unit-integral S8 spectral normalization.

Use the unchanged `qgeom.observables.nonlinear_dc.NonlinearDCGreenFunction`. At epsilon=0 its ordered microscopic trace is

\[
\sigma^{a;bc}=\operatorname{ReTr}\{A H_a(-G^RG^R)[H_bG^RH_c+H_cG^RH_b+H_{bc}]\},
\qquad G^R=[i\Gamma I-H_0]^{-1}.
\]

Include both input orders and the contact vertex. Calculate the six independent 2D components, assemble the input-symmetric tensor, and use the existing `project_quadratic_tensor`. Fit `hall[...,1,0,0]` (y;xx); use `hall[...,0,1,1]` (x;yy) only for frozen-vector transfer.

Returned function-input coordinates are the raw energies relative to mu: `(xi_minus, xi_plus)`. The sampling coordinates `(center, gap)` are only an invertible way to design the domain. Do not create response energy weights or target coefficients from the paper. Gamma is fixed; this task cannot establish its functional dependence.

## 4. Reuse geometry by a verified affine Hamiltonian rescaling

Use ONLY the first T004 64-probe bank, whose center energies are (-2,1.5). Let c0=-0.25 and Delta0=3.5. For a desired center c and positive gap Delta set lambda=Delta/3.5 and define

\[
H_{c,\Delta}(k)=cI+\lambda[H_{\rm base}(k)-c_0I].
\]

Thus the center matrices and jets are

\[
H_0=\operatorname{diag}(c-\Delta/2,c+\Delta/2),\quad
J_i=\lambda J_i^{\rm base},\quad
H_{ij}=\lambda H_{ij}^{\rm base}.
\]

`lambda` and `c` are momentum independent for each probe. Eigenprojectors, metric, curvature and their k derivatives are unchanged. Band velocities and band-energy Hessians scale by lambda. The derivation is in `AFFINE_REUSE_AND_IDENTIFIABILITY.md`.

The canonical tensor scaling degrees are fixed by their definitions:

- degree 0: G1, G3, O1;
- degree 1: G4[-], G4[+], G6[-], G6[+], O3[-], O3[+];
- degree 2: D1[-], D1[+].

Therefore scale the full base candidate tensor by `lambda**degree` columnwise, before taking components. This is transformation of supplied structural features, not a hypothesis for unknown C_a. Do not infer response coefficients by rescaling old beta values.

Primary features are the unchanged T005 Richardson combination of the two cached steps. Preserve both unextrapolated base arrays. No new large geometry calculation is authorized.

### Required independent affine-feature control, before new response labels

At base local indices [0,15,31,32,47,63], independently recompute the prescribed geometry for exactly two transformations:

- (c, Delta)=(-2.5,1.5);
- (c, Delta)=(+2.5,4.5).

Use the existing local quadratic-model representation, `band_jet_geometry`, spectral projector derivatives, T004 grammar and centered geometry derivatives at h=0.001 and h=0.0005. These are 12 transformed local probes, each evaluated at the center and the eight required neighbor offsets. No response is needed for this control.

Compare direct full canonical tensors with the rescaled cached tensors for each step and the primary combination. Require relative Frobenius discrepancy <=1e-9 OR maximum absolute <=1e-10, retaining both values. Also check transformed energies, band velocities, energy Hessians and nonzero gaps. No formula for C_a participates in this test.

A failure stops the task; it does not authorize a new derivative scheme, tolerance, bank, or pointwise representation.

## 5. Freeze a new spectral design before responses

Use SciPy's existing `qmc.Sobol(d=2, scramble=True, seed=2026101906)`. Draw exactly 256 two-dimensional points by `random_base2(m=8)`. Use the first 160 points in their generated order. Transform

\[
c=-2.5+5u_1,\qquad \Delta=1.5+3u_2,
\qquad \xi_\pm=c\pm\Delta/2.
\]

No response-dependent rejection, sorting, resampling or rank optimization. Before coefficients or raw labels are computed, freeze roles in this exact order:

- first 96: `future_function_training`;
- next 32: `future_function_development`;
- final 32: `reserved_spectral_final_UNEVALUATED`.

All 160 parameter rows, seed, generator version, values, role labels and source/input hashes go in `T006_SPECTRAL_DESIGN_FREEZE.json`. The 32 reserved rows are PARAMETER RECORDS ONLY. Do not construct their response arrays, coefficient values, or response-dependent diagnostics in T006. Do not read an external cached result for them.

This sampling does not certify continuous-domain accuracy. The point table is preparation for a later bounded symbolic task. A future public formula must declare the tested domain and the fixed Gamma.

## 6. Per-spectrum probe split and reusable tomography

For each of the 128 permitted spectral rows, use the same frozen 64-probe base-bank order:

- calibration indices 0..31;
- calibration stability halves 0..15 and 16..31;
- response-withheld checks 32..63.

The base geometries have already been exposed. Describe this correctly as new-spectrum measurements using a known geometry bank, with response-withheld within-spectrum controls. These are not new geometry-family final tests.

Process in bounded batches of at most four spectral rows. Reuse the existing tomography function; do not copy its least-squares implementation. For each spectral group calculate column RMS d from its primary yxx calibration matrix and label RMS b from its calibration labels only. No centering. Fit Z=Phi/d, t=y/b; restore beta=b*theta/d.

Keep ALL 11 channels. No coefficient is constrained, rounded, snapped to zero, grouped by a proposed physical mechanism, or pruned based on T005 values. Return numerical zeros with full precision and stability diagnostics.

Per spectral group:

1. log and compute six raw tensor components on its 32 calibration probes;
2. check raw tensor/projection identities;
3. establish rank 11 and common-calibration-scale condition <=100 for full and both halves;
4. call generic unregularized tomography (three solves per group);
5. require calibration relative L2 <=1e-8, subset discrepancy in normalized theta <=1e-6, and scaling roundtrip <=1e-12;
6. freeze coefficients and input hashes before examining calibration xyy agreement;
7. require xyy transfer <=1e-8 without refit;
8. only then calculate responses on indices 32..63 and require yxx and xyy prediction errors <=1e-8.

All nonzero relative tests use full-block norms. Calibration b must exceed 1e-10; otherwise record `INCONCLUSIVE_LOCAL_SIGNAL` and stop. A later transfer block with RMS<=1e-10 uses absolute RMS<=1e-12 and explicitly reports that branch.

Stop at the first decisive primary failure, preserve partial data and unopened stages. Do not complete an irrelevant sweep after failed closure. Small diagnostic backend failures are not primary stops when predeclared below.

## 7. Numerical-error and raw-backend sentinel checks

At future-function TRAIN indices [0,24,48,72] only, repeat coefficient extraction using each of the two cached unextrapolated backends, with the SAME primary calibration scaling and raw labels. These are at most 24 extra full/subset solves. Retain original, fine and Richardson coefficient values and label residuals; do not choose a backend by its fit quality.

At those four spectra and calibration local indices [0,15,31], compare all six raw components with the existing independent eigenbasis scalar-sum diagnostic (72 checks). Require relative <=1e-10 OR max absolute <=1e-12.

For every group calculate prediction sensitivity using frozen primary beta on fine versus Richardson features (no new fits). For each coefficient save half-bank differences and original-unit scales. These are numerical sensitivity measurements, not statistical confidence intervals or a certified error bar.

The scaled geometry bank preserves its original error structure. Reuse makes the calculation inexpensive but does not turn finite-step derivatives into exact geometry. Do not advertise coefficient precision beyond the recorded checks.

## 8. Data product and next-stage boundary

Save the full 11-column coefficient table in original units, one row per measured spectrum. Include:

`point_id, role, xi_minus, xi_plus, Gamma, temperature, center, gap, lambda, beta_<channel>...`.

Also preserve normalized theta, calibration scales, subset coefficients, rank/conditioning, closure/transfer errors, derivative sensitivities, raw and projected tensor data for every opened probe, plus event order.

Raw arrays can be shaped `(measured_spectra,64,2,2,2)`. The corresponding features need not be duplicated for each spectrum: archive the small base feature tensors, the scaling degrees and lambda values, which reconstruct them exactly under the validated rule. Include sufficient information for an online reviewer to reproduce every prediction without invoking a raw response backend.

Do not produce a symbolic equation in this task. The next intended experiment, not authorized here, will use the existing generic symbolic engine to search each spectral coefficient independently on these coefficient tables. The 32 reserved spectra will be evaluated only after a later candidate-function freeze and separate authorization.

## 9. Code-reuse and source boundary

- Reuse unchanged: `NonlinearDCGreenFunction`, `project_quadratic_tensor`, `tomograph_coefficients`, T004 grammar/canonicalization, and freeze/provenance utilities.
- Add a thin adapter such as `benchmarks/ulrich_nlhe/spectral_table_run.py` and a task configuration. This name is proposed; label CLI commands IMPLEMENT FIRST until implemented.
- A generic affine model/jet transform or homogeneous structure-rescaling helper is permitted only when missing. It must not import benchmark names or response coefficients. Document and test any generic change.
- Do not copy a discovery pipeline, call the old T005 wrapper with invalid hardcoded dimensions, or rewrite the accepted microscopic formula.
- Do not open the paper's final geometric decomposition, named dipole coefficients, or online answer-key algebra. The supplied raw kernel and structural grammar are permitted. This is continued source-withheld recovery, not a historically assumption-free experiment.
- No finite-T correction, IBP rewrite, periodic BZ evaluation, or normalization repair here.

## 10. Tests and resource bounds

Add small focused tests for affine model/jet transformation, structural scaling metadata, validation-before-freeze blocking, reserved spectral access blocking, per-spectrum calibration-only normalization and generic tomography reuse/import boundaries. Prefer non-physics synthetic fixtures where possible.

Latest reviewed cumulative use is 781.776960200148 seconds of 900; the live append-only ledger takes precedence. Authorize at most:

- 60 additional numerical/test/control subprocess seconds total, across all attempts;
- 30 seconds per command, always reduced to remaining task/project time;
- two numerical threads, one worker, CPU only, one diagnosed repair;
- 128 measured spectra x 64 probes x 6 raw components = 49,152 production scalar component evaluations;
- 72 independent eigenbasis sentinel checks;
- 384 primary tomography solves plus 24 unextrapolated sentinel solves = 408 total;
- exactly 12 transformed-probe geometry controls, nine local geometry evaluations per probe;
- at most 12 extra synthetic scalar raw checks for focused tests;
- zero response evaluations on the 32 reserved spectra, zero symbolic/neural/spline fits, zero new BZ grids;
- 2 GiB advisory memory target, <=10 MiB compact return target, <=25 MiB new task-local retained data excluding immutable reused prior caches.

Reuse successful existing data; do not duplicate unmodified historical returns. No dependency installation, paid APIs, subagents, source downloads, or GitHub push. Count failures/interruptions and preserve the entire ledger prefix. Administrative I/O is distinct from scientific/test time; never use that distinction to hide numerical work.

## 11. Return and status

Return `ULRICH_NLHE_T006_return.zip` containing at least:

- report, scientific status and scope;
- spectral design/freeze and the 160-row parameter manifest (reserved targets absent);
- per-spectrum coefficient freezes and full measured coefficient table;
- original-unit/full/subset coefficient arrays, raw/projected tensors, feature-reconstruction metadata;
- rank, closure, transfer, raw-eigenbasis and affine-feature checks;
- numerical sensitivity reports and preserved diagnostic failures;
- executed code/diff/tests, actual commands/logs, versions, hashes and source identities;
- state/exposure register and append-only budget ledger;
- one proposed next step, not an executed continuation.

Statuses: `COEFFICIENT_TABLE_READY`, `SPAN_NOT_ESTABLISHED`, `INCONCLUSIVE_DERIVATIVE_ACCURACY`, `INCONCLUSIVE_LOCAL_SIGNAL`, `BLOCKED`, `FAILED`, or `BUDGET_STOP`.

A positive result means the table is ready for an independent symbolic-discovery task. It does not mean that the coefficient functions have already been recovered or proven exact.
