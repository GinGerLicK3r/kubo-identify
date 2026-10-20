# ULRICH_NLHE_T004 — Pointwise geometric identifiability and BZ equivalence audit

**Version:** 1.0 | **Status:** PROPOSED, authorized only when forwarded to local Codex.  
**Task type:** one bounded *necessary-condition* audit before coefficient tomography or symbolic discovery.  
**Required return:** `ULRICH_NLHE_T004_return.zip`.

## 1. Scientific question and scope

For the accepted, pointwise nonlinear Hall Kubo target

\[
Y_H(\mathbf k)=\frac23\left[\sigma^{y;xx}(\mathbf k)-\sigma^{x;xy}(\mathbf k)\right],
\]

can a **source-blind, predetermined** library of gauge-invariant geometric tensors be distinguished at a momentum point? Which apparent distinctions are lost **only after Brillouin-zone integration** because of periodic total derivatives?

This is **not** formula recovery. No unknown spectral coefficients are fitted and no claimed match to Ulrich's final quantum-geometric answer is allowed. The purpose is to decide whether a future coefficient tomography problem is mathematically identifiable and whether it should seek a pointwise representative or an integrated equivalence class.

The prior T003 review is retained as `INCONCLUSIVE_INTEGRATED_SIGNAL` under its predeclared resolved-amplitude gate. Its four numerical quadrature gates passed. Do not change that historical decision or try to improve the signal using different physical parameters.

## 2. Frozen source and data

Use the **unchanged** T001/T002 raw Kubo implementation and nonlinear Hall tensor projector. **No new microscopic Kubo evaluations are authorized in T004.**

Load and verify the saved T003 `arrays.npz` and case metadata for **both** `N=64` and unshifted `N=96`, for all four exposed cases:

- U1 at `mu=-2.90`, `mu=-3.35`;
- U2 at `mu=-3.05`, `mu=-3.50`.

Each archive `arrays.npz` has three arrays `yxx`, `xxy`, `hall` of shape `(N,N)`; verify `hall==(2/3)*(yxx-xxy)` at numerical precision. If a trusted repository cache does not exist, use the `ULRICH_NLHE_T003_return.zip` attached in the local workflow and verify its manifest; if neither is present, return `BLOCKED_MISSING_INPUT` rather than recompute data.

Physics constants unchanged: `T=0`, `Gamma=0.18`, `e=hbar=kB=1`, 2D endpoint-excluded periodic BZ, provisional supplemental unit-integral spectral convention. No new Hamiltonians, no new `mu`, and no new source normalization.

## 3. Freeze the grammar before looking at geometric rank

Use **exactly** the candidate-building rules in `GEOMETRIC_GRAMMAR.md`. The candidates are rank-three tensors \(T^{a;bc}\), symmetric in \(b,c\), constructed without published final-response expressions. Hall-project *each* candidate using the accepted generic tensor projector. Extract `y;xx` only **after** tensor projection.

Keep independent band-resolved velocities \(v_i^n=\partial_i E_n\) and Hessians \(h_{ij}^n=\partial_i\partial_j E_n\) as optional kinematic dressings and non-geometric controls; these are **structural factors**, not learned spectral coefficients.

Geometric primitives: \(g_{ij}\), \(\Omega_{ij}\), \(\partial_lg_{ij}\), \(\partial_l\Omega_{ij}\). Use only the conventional lower-band metric/curvature as a canonical two-band geometry representative, plus both band velocity jets. Explicitly test \(g^+=g^-\) and \(\Omega^+=-\Omega^-\); two identical geometric-band channels **cannot be treated as independently identifiable**.

No source-derived denominators, occupations, spectral integrals, already learned coefficients, or published Hall/QMD/BCD formula may enter this library. No post-hoc feature creation from correlation with `hall`.

Write `T004_GRAMMAR_FREEZE.json` with full tensor formulas, names, order, derivative backend, source hashes, grids, probe seed, rank thresholds and IBP vector fields. Persist/hash it **before** evaluating the candidate arrays or looking at rank. Any later grammar change requires stopping and returning an explicit revision proposal—not rerunning within T004.

## 4. Independent geometry calculations

Use:
- `qgeom.core.bands.diagonalize_state` and model analytic derivatives;
- `qgeom.geometry.projectors.spectral_projector_derivative`, `quantum_metric_from_projector_derivatives`, `berry_curvature_from_projector_derivatives`;
- model-provided `second_derivative` for band Hessians, together with the nondegenerate Hellmann–Feynman Hessian identity given in `GEOMETRIC_GRAMMAR.md`;
- centered **periodic finite differences of gauge-invariant scalar** \(g\) and \(\Omega\) for their first momentum derivatives. Never finite-difference raw eigenvectors.

Reuse geometry across chemical potentials: at fixed U1/U2 and grid, the projectors, metric, curvature and energy derivatives are independent of `mu`. Thus this task needs at most **four unshifted band-geometry grid evaluations** (two models × two grids); repeated `mu` cases are label reuse, not independent geometry realizations.

Geometry numerical gates:
1. Hermiticity, projector identities and band gaps (`min_gap>1`); no nonfinite values.
2. Gauge phase invariance and fixed orbital-unitary covariance of geometry, residual `<=1e-10`.
3. Spectral projector metric vs direct interband metric residual `<=1e-10`.
4. Two-band \(\det g-\Omega_{xy}^2/4\) residual `<=1e-10` relative to a sensible nonzero metric scale; report absolute errors near zeros.
5. At **fixed predetermined shared k anchors**, compare derivatives of \(g,\Omega\) at steps `h=2*pi/64`, `2*pi/96`, and `h/2` against a model-specific analytic-d-vector or higher-precision finite-step diagnostic. Record actual values, truncation/convergence ratios, and failures. No claim of exact local derivative from one mesh.

If essential numerical gates fail, stop with `INCONCLUSIVE_GEOMETRY`, preserving all evidence, without making structural rank claims.

## 5. Two different rank studies — do not conflate them

### A. Exposed periodic-grid rank

Build and save Hall-projected candidate arrays at N64 and N96 for **U1 and U2**, not duplicated by `mu`. For each model separately and each grid, compute:

- column RMS and explicit zero-column list;
- exact duplicate / signed-duplicate checks;
- raw and training-RMS-scaled singular values;
- numerical rank at `sigma_j/sigma_1 > 1e-10`;
- condition of the retained independent column subspace;
- dependency/null vectors and an explicitly named rank-revealing QR basis (canonicalization only, **not physical term selection**).

Compare ranks/basis spans across N64 and N96 and across U1/U2. If combining models, preserve equal-model weighting and report rank per model first. Changing `mu` at unchanged Hamiltonian does **not** provide extra structural rank and must not count as additional independent geometry.

This study shows what structures are independent **over sampled momentum grids**; it does **not** establish independence of coefficient functions at *fixed energy*.

### B. Fixed-spectrum local-jet rank (geometry only)

Build a deterministic, source-blind bank of **64 local 2×2 Hermitian Hamiltonian jets per spectral anchor**, with `H0=diag(xi_minus,xi_plus)` and independently varied Hermitian `J_x,J_y,H_xx,H_xy,H_yy` (`H_xy=H_yx`). Use the fixed Pauli-coefficient distributions and scales specified in `CONFIG_ULRICH_NLHE_T004.json`; do not alter the generator after inspecting rank. Use three fixed spectral anchors from config and seed `20261019`. Freeze all jets before rank evaluation. Require local spectral gap >1 at the derivative sample points.

For rank only, construct a local quadratic Taylor Hamiltonian

\[
H_{\rm loc}(q)=H_0+q_iJ_i+\tfrac12q_iq_jH_{ij},
\]

and compute its gauge-invariant geometry and geometric derivatives near q=0. **Do not** use it to infer a globally periodic BZ identity and **do not compute any Kubo labels** for these jets.

At each anchor, use the same projected candidate tensor components to form a 64×p structural design. Report full/half-bank numerical rank, singular spectrum, rank-stable subsets, condition and nullspace. Full rank is *not required* if the grammar contains identities; instead identify a canonical reduced independent span, preserve an explicit mapping from originals, and report whether that rank is stable across anchors/halves. Do not claim tomography readiness when the retained design is ill-conditioned or rank-unstable.

This is a necessary-condition test for coefficient tomography: it does not show that the **raw Hall labels lie in the candidate span**. Source-answer equality is not tested.

## 6. Integration-by-parts / total-derivative audit

Follow `IBP_EQUIVALENCE_PROTOCOL.md`. Construct fixed smooth **periodic tensor-valued vector fields** \(V_l^{a;bc}\) using \(\Delta\), \(d_0=(E_++E_-)/2\), \(g\), and \(\Omega\) as described there. Compute their divergences and apply the same Hall tensor projector. Check:

- derivative-grid BZ means of every full-periodic discrete divergence are zero within roundoff on N64 and N96;
- expanded product-rule forms agree with direct divergences only up to measured finite-difference truncation and improve under refinement;
- selected divergence components can be nonzero pointwise while their BZ means vanish;
- compare null directions for **constant prefactors only**; do not quotient arbitrary unknown spectral-function multiples without accounting for derivatives of those coefficients.

Do **not** use discontinuous zero-temperature Fermi occupations as smooth total-derivative prefactors; Fermi-surface/distribution terms would have to be included separately.

Explicitly distinguish:

(A) **pointwise linear/algebraic identities** (valid before integration),
(B) **integrated IBP equivalences** for fixed smooth periodic tensor fields,
(C) **numerically near-collinear but not proven identical** features.

An integrated IBP equivalence must not be used to discard a pointwise column without reporting the chosen representative and boundary assumptions.

## 7. Response-label checks — diagnostic only

On the saved four N64 and four N96 raw cases, recompute Hall projection and summarize \(\|Y_H\|_2\), BZ mean, sign-changing/cancellation index and finite status. Confirm that `N=64` and `N=96` label magnitudes are not zero everywhere. **No fitting of the Kubo labels to geometric columns is authorized**. The already-known small signed BZ means are not grounds to reject a locally nonzero response.

Do not claim the library spans the response solely because its rank is high. The only permitted answer is whether tomography is structurally plausible and which integrations-by-parts ambiguities remain.

## 8. Outcomes and hard stops

Possible local status:

- `READY_FOR_REVIEW`: numerical geometry and fixed-grammar diagnostics complete, with labeled rank/IBP classes and no unsupported uniqueness claim;
- `UNDERDETERMINED_BASIS`: reliable algebraic/numerical rank shows the proposed pointwise grammar cannot uniquely separate coefficient channels; propose a reduced canonical basis, but do not fit it;
- `INCONCLUSIVE_GEOMETRY`: numerical derivatives/gap/gauge checks fail;
- `BLOCKED_MISSING_INPUT`, `BUDGET_STOP`, or `FAILED`.

A task may be `READY_FOR_REVIEW` even when the grammar is not sufficient for the ultimate Kubo formula: that sufficiency has not been tested.

Do not start function learning, LASSO, neural fitting, symbolic regression, new held-out Hamiltonians or source-formula comparison in this task. Do not use the paper's final geometric decomposition as the target.

## 9. Resource and repository policy

Read the authoritative **append-only** repository budget ledger first. The last online-reviewed cumulative amount is **721.286230 / 900 seconds**; do not reset it. Authorize **at most 70 additional scientific/test-subprocess seconds**, with **at most 25 seconds per command**, at most two threads, one worker, two diagnosed repair cycles, and the unchanged 900-second project ceiling. Never start a command that would overrun the remaining cumulative allowance.

No dependency installation, paid API, source rewrites of the accepted Kubo/Hall projector, GitHub push, or unbounded symbolic scans. Cache geometry and use the saved microscopic labels. If an essential gate requires a scientific change beyond this ticket, stop and ask for online review.

Generic algorithms belong in `qgeom.geometry` or `qgeom.validation`, and the Ulrich inputs/grammar live only in `qgeom.benchmarks.ulrich_nlhe`. No paper-specific final coefficient code in the generic modules. Include an import-boundary test.

## 10. Required return

Provide exactly `ULRICH_NLHE_T004_return.zip`, including:

- `report.md` and clearly named task outcome;
- `T004_GRAMMAR_FREEZE.json`, grammar manifest and source/config hashes;
- `geometry_backend_checks.csv`, `derivative_step_convergence.csv`;
- `grid_structural_rank.csv`, `local_jet_rank.csv`, `structural_nullspace.json`;
- `IBP_divergence_checks.csv`, `IBP_equivalence_classes.json`, boundary-assumption notes;
- `raw_Hall_reuse_checks.csv` (no new Kubo computations);
- fixed-probe seed/config and local-jet manifest;
- changed source or reviewable diff, focused automated tests, executed commands/logs, git status, append-only budget ledger, source hashes, exposure registry;
- SHA-256 manifest, scientific uncertainty, and **one proposed next task** only.

Do not proceed to coefficient tomography in the same local run.
