# ULRICH_NLHE_T007 — Independent symbolic recovery from measured coefficient tables

Version 1.0. PROPOSED: execution is authorized only when Wen forwards this handoff.

## 1. Goal and boundary

Use the existing generic symbolic engine to find a compact expression for EACH of the 11 measured nonlinear Hall coefficient functions, independently:

\[
(\xi_-,\xi_+)\mapsto C_\alpha(\xi_-,\xi_+;\Gamma=0.18,T=0).
\]

This is a data-only symbolic discovery task. Do not calculate new Kubo labels, diagonalize Hamiltonians, recompute geometry, repeat coefficient tomography, train a spline/network, evaluate a reserved spectrum, or inspect the paper's final decomposition.

The geometric structures are supplied. Unknown constants, numerator/denominator degree and polynomial terms are to be determined from measured values. Generic rational-function search is an allowed hypothesis class; it is not a guarantee that the available data and degree limits suffice.

A successful output is a frozen numerical symbolic CANDIDATE. It is not an exact identity, global shortest expression, or held-out discovery success. Prospective microscopic verification follows in a separate task.

## 2. Preflight, preservation, and source access

Read applicable AGENTS/project instructions, latest live state, uncommitted changes, resource ledger, and any existing T007 outputs. Reuse valid existing work; do not reset budgets or overwrite prior evidence. Incorporate the supplied T006 acceptance additively without rewriting its original status fields or historical records.

Required current input: `workflow/outbox/ULRICH_NLHE_T006/` or its explicitly mapped existing location. Verify the return/design hashes in CONFIG. Use the actual repository package, not a replacement directory or competing source tree.

The task may read T006 coefficient tables and the existing microscopic/geometry implementation for interface checks. It must not derive the desired spectral answer from the response code, inspect named published dipole coefficients, or construct labels from an online answer. The symbolic fitter receives only raw spectral coordinates, coefficient measurements, training-only scales/uncertainty indicators, and a generic search configuration. No desired sign, channel identity, factor or rational constant is prescribed.

This is continued source-withheld numerical search, not historically assumption-free discovery: earlier structural choices and benchmark studies exist.

## 3. Data and splits

- IDs 0..95: fit every candidate and all preprocessing parameters.
- IDs 96..127: EXPOSED DEVELOPMENT data for degree/candidate selection; never use to fit polynomial coefficients or normalization.
- IDs 128..159: parameter-only reserved records. NEVER compute/read their raw responses, structures, coefficient values, model errors, or other response-dependent diagnostics in T007. Do not predict candidate values there yet; keep the next test fully separated.

Fit from `coefficient_table.csv`, with full-precision original-unit `beta_<channel>` values. Verify these against `groups/NNN/COEFFICIENT_FREEZE.json` and `richardson_from_T004_coefficients.npz`. Keep the exact channel order in CONFIG.

`base_features.npz`, `feature_reconstruction.json`, and the per-spectrum raw files reconstruct all existing response checks without invoking the Kubo backend. Shapes and contraction instructions are in `REPOSITORY_AND_DATA_MAP.md`.

Do not refit on the combined 128 rows after model selection. The development set remains development data, not an additional training set.

## 4. Inputs and valid domain

The learner's only variables are raw `xi_minus` and `xi_plus` in the existing units. Gamma=.18 is held fixed, NOT inferred as a third variable. No gap powers, inverse energies, resolvent factors, Lorentzians, Fermi functions, shared denominator, or source-specific transformed coordinate is supplied.

Training-only affine centering/scaling for numerical conditioning is allowed, but serialize the expression back in raw variables. It is not a new physical hypothesis.

The physical domain is a PARALLELOGRAM:

\[
-2.5\le(\xi_-+\xi_+)/2\le2.5,\qquad
1.5\le\xi_+-\xi_-\le4.5.
\]

Do not screen a rectangular bounding box that includes degenerate/reversed bands and incorrectly reject an otherwise admissible formula. Construct a fixed 41x41 numerical screen in center/gap, map to xi_minus/xi_plus, and include TRAIN and DEVELOPMENT coordinates. This screen has no response labels. No values at reserved design IDs are used.

Store a serializable domain predicate with every result. Numerical screening cannot prove that no pole exists between points. Do not claim a pole-free theorem or extrapolation guarantee.

## 5. Every channel is searched independently; zero is a candidate

Keep all 11 channel names. Do not hardcode the three small-looking columns as zero.

For training spectrum i and channel a, use T006 calibration scale d_ia, label scale b_i, beta_ia and its two half-bank estimates. Define

\[
\rho_a=\max_{i\in TRAIN}|\beta_{ia}|d_{ia}/b_i,
\quad u_a=\max_{i\in TRAIN}|\beta^{(1)}_{ia}-\beta^{(2)}_{ia}|d_{ia}/b_i.
\]

A zero expression is an eligible TRAIN proposal only when rho_a <=1e-9 AND rho_a <= max(20*u_a,1e-12). Record both conditions and unrounded values. Test that frozen zero proposal on DEVELOPMENT with the same normalized-contribution cap 1e-9, and later in the full reconstructed response. Do not divide by a near-zero coefficient norm and label it a failed 100% relative error.

If the zero proposal fails development, do not alter its threshold; search nonzero expressions. A retained zero is `numerically_zero_candidate`, not proof of an identically vanishing coefficient.

For every nonzero channel, fit independent numerator/denominator constants from TRAIN only. Never fit several channels with a shared numerator, denominator, sign, or coefficient relation. Similarities may be noted after freezing, without changing predictions.

## 6. Bounded generic rational reconstruction

Reuse `discovery.rational_reconstruction` and `discovery.symbolic`; no second handwritten rational solver in a benchmark adapter. The core idea is

\[
C(x)=P_p(x)/Q_q(x),\qquad P_p(x_i)-c_iQ_q(x_i)\simeq0.
\]

Use all monomials of TOTAL degree <=p or <=q, generated generically, with the existing identifiable denominator normalization. The published factors or pole locations are not supplied.

Freeze the 71 (p,q) pairs in CONFIG: p,q<=8; p+q<=12; no more than 64 fitted scalar parameters. Sort by total degree, then parameter count, then (p,q). There are at most 59 parameters for the listed pairs, below the 96 training rows. Do not grow this list after examining development errors.

For each pair use the accepted training-only affine conditioning and up to two inverse-previous-denominator residual reweightings (three linear solves). Require full numerical column rank at relative SVD threshold 1e-12 and scaled condition <=1e10. Retain rejected rank/condition results. Inspect TRUE function prediction residuals, not only cross-multiplied residuals.

For numerical stability, evaluate fitted polynomial arrays directly before expensive AST conversion. Preserve numerator/denominator arrays, coordinate scales, RMS target scale, ranks and singular values.

Stop a channel only after completing all pairs in the first TOTAL-DEGREE TIER containing at least one fully eligible candidate. Select within that tier by parameter count, then development relative error, condition, and deterministic ID. This is a bounded tier-selection rule, not proof of global algebraic minimality. No requirement to run all 71 pairs when a lower tier suffices.

Do not use an unbounded expression-tree run: optical showed that the generic rational route can be the efficient first tier. The existing arithmetic AST remains the output representation. More general grammars are a later task if this one fails.

## 7. Candidate metrics and constant handling

For an appreciably nonzero channel, require both TRAIN and DEVELOPMENT:

- true coefficient relative L2 <=1e-8;
- maximum stabilized pointwise relative error <=1e-6, with denominator max(|coefficient|,1e-8*TRAIN_RMS);
- finite predictions on all data and the valid-domain screen;
- no sampled zero/sign crossing of the denominator in the connected physical domain, and relative cancellation margin >=1e-10 under the existing coefficient-sum scale.

The same row-wise checks apply to the final chosen raw and simplified representations. A coefficient's values can change sign; do NOT apply a positive or logarithmic target transform in this algebraic search.

Numerical sensitivity from T006 is part of the report. It must not be relabeled as a rigorous error bar or used to relax gates post hoc. Failure may mean insufficient representation degree, sample density, conditioning, or feature accuracy; it does not refute the physical theory.

Constant recognition is OPTIONAL and nonbinding. Preserve the original numeric model. For at most two eligible finalists per channel, try the existing bounded rational-constant recognition with max_denominator=100000 and training-derived numerical-noise estimate. Do not enter pi, 1/pi, a desired integer, Gamma-dependent factors, or a source formula as an expected coefficient. Re-evaluate every changed expression.

A recognized expression may replace a numerical one only if it passes all gates and its train/development relative errors are <=max(2*original_error,1e-10). Otherwise retain the more accurate numerical constants. Exact factoring/cancellation of the fitted expression is allowed; it proves equivalence of representations of the fit, not equivalence with physics.

Limit exact symbolic simplification to two finalists per channel. Avoid full SymPy canonicalization of every inaccurate degree candidate.

## 8. Independent training-subset stability

For each selected nonzero full-training candidate, perform at most two additional fits using even versus odd TRAIN point IDs (48 rows each), with the SAME selected degrees and preprocessing policy, never development targets. Only do this when its parameter count <=40, leaving the subset fits overdetermined.

Require the two predicted coefficient functions to agree on the valid-domain numerical screen at relative L2 <=1e-6, with the same pole controls. This is a fit-stability check, not an independent physical test. A rank/condition failure is preserved.

For a selected model with >40 parameters, record `INSUFFICIENT_SUBSET_REDUNDANCY`; do not force an underdetermined split fit or claim robustness. Such an expression remains an unpromoted candidate pending a later data/precision task.

Do not retune the formula or change degree based on this stability result in the same run. If it fails, retain the candidate and stop promotion for that channel.

## 9. Reconstruct the EXISTING raw response after all coefficient searches

Assemble the 11 independent functions, including any tested zero candidates. At each existing measured spectrum, scale the base candidate tensors by the known structural homogeneity degrees, contract with predicted coefficients, and compare against saved raw Hall tensors.

Check BOTH components y;xx and x;yy, BOTH calibration indices 0..31 and response-withheld indices 32..63, ALL 128 measured spectra. Those raw tensors are already exposed; this is a development check, not a new final test.

Require relative L2 <=1e-8 for every nonzero block. For raw block RMS<=1e-10 use absolute RMS<=1e-12 and label the branch. Report maximum absolute residuals too. Do not pool away poorly predicted spectra or cancellation-sensitive components.

No joint coefficient adjustment to improve the assembled response is allowed. If individually good coefficient formulas combine poorly, report the failure.

If all channel, stability, pole and assembled-response gates pass, freeze `T007_SYMBOLIC_CANDIDATE_FREEZE.json` with selected original and displayed expressions, serialized domain, all input/source hashes, search schedule, scalings, errors, exposure state and source normalization.

Even after a successful freeze, DO NOT OPEN IDs 128..159. They are reserved for T008 or another separately authorized prospective verification task. There are ZERO new raw evaluations in T007.

## 10. Reuse and minimal generic changes

Use existing `fit_rational`, `degree_schedule`, polynomial evaluation, AST/serialization and validation utilities. Add a thin Ulrich adapter, not a duplicated discovery engine.

Two generic extensions may be necessary and are allowed if absent:
1. explicit domain-probe coordinates / serializable domain predicate, instead of an unconditional rectangular mesh;
2. low-cost numeric screening and a per-degree-tier early stop, with finalist-only symbolic conversion.

A reusable train-only numerical-zero candidate gate is also allowed. These changes must have generic tests and no paper/channel-specific branching. Preserve all old successful code paths and defaults. Document each change in `GENERIC_API_CHANGE_JUSTIFICATION.md`.

Do not alter the Kubo backend, tensor Hall projection, canonical basis, derivative method, or source normalization. Do not silently patch a rational-solver issue by putting answer-specific formulas into the adapter.

## 11. Tests and prospective execution plan

Before scientific fits, freeze the task config, train/development file hashes, search schedule and implementation hashes. Use small synthetic tests for a known generic two-variable rational function, a noisy zero channel, a sign-changing numerator, train-only normalization, domain-limited pole screening, held-out access rejection, prediction/serialization round trip, and preserved optical symbolic behavior when a saved fixture permits it.

Synthetic targets must be unrelated to this paper. They do not authorize new benchmark physics.

Use separate bounded batches/checkpoints per channel or degree tier; preserve completed candidates across restarts. One diagnosed implementation repair is allowed; a failed scientific candidate does not authorize changing its scientific settings.

## 12. Resources and outputs

Latest reviewed cumulative scientific/test/control time: 839.858263600 seconds of 900. Live ledger is authoritative. T007 allowance: at most 45 additional seconds total, at most 20 per command, always reduced to remaining task/project time. Two numerical threads, one worker, CPU only. No installations, subagents, paid APIs, source downloads, new physical solves, commits or pushes.

At most 11*71 degree-pair candidates, three least-squares steps each; most should stop earlier. At most 22 half-table stability fits and 22 finalist simplifications. These are ceilings, not a promise all can finish within 45 seconds. Save a clean partial result and `BUDGET_STOP` if necessary. Never shift scientific arithmetic into unaccounted packaging.

Return `ULRICH_NLHE_T007_return.zip` (target <=10 MiB; <=25 MiB new task-local retained data), containing:

- report/status; exact code/diff/tests, executed commands/logs, versions, append-only ledger;
- frozen task/search config and input hashes;
- every channel's numerical-zero test and complete examined degree path;
- numerical polynomial models and raw-variable expressions for selected/partial candidates;
- TRAIN/DEVELOPMENT coefficient errors, subset stability, pole screens;
- reconstructed response errors for all opened development stages;
- constant-recognition proposals with before/after errors;
- source/interface reuse justification, artifact manifest and exposure register;
- candidate freeze only if all gates pass.

Statuses: `SYMBOLIC_CANDIDATE_READY`, `PARTIAL_CANDIDATES`, `NO_VALIDATED_EXPRESSION`, `INSUFFICIENT_SUBSET_REDUNDANCY`, `INCONCLUSIVE_NUMERICAL_ACCURACY`, `BLOCKED`, `FAILED`, `BUDGET_STOP`.

Do not claim recovered arbitrary-Gamma functions, complete finite-temperature NLHE, an exact identity, or independent periodic-Hamiltonian validation. The provisional S8 normalization and IBP convention remain unchanged.
