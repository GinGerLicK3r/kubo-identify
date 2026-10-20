# ULRICH_NLHE_KUBO_T001 — independent raw nonlinear DC conductivity

Version 1.0 | One active task | status **PROPOSED**. Wen authorizes this ticket only by forwarding it to the local Codex.

## A. Scientific objective

Add a **reusable second-order DC Green-function response observable** to the EXISTING GitHub repository and calibrate it on two small, smooth, gapped two-band Hamiltonians. Use the microscopic matrix expression only. The observable is the transverse second-order response to a spatially uniform electric field, `sigma^{y;xx}` at external q=0.

The purpose of T001 is **trustworthy raw-label production**, not fitting or recovering the geometric formula. Once accepted, later tasks can attach user-supplied geometric structures, perform coefficient tomography, and autonomously discover compact spectral coefficient functions with the already existing discovery/symbolic engine.

**Mandatory constraint:** do not load, implement, transcribe, or compare against the published quantum-geometric decomposition (the main-text Eq. (4), Table I, or supplemental decomposition sections). This ticket gives the Kubo/Keldysh starting expression, which is allowed. Nothing in the label module may import geometry, tomography, or symbolic discovery.

## B. Required microscopic label

The starting noninteracting, constant-broadening second-order DC response is the paper's Eq. (2) / supplement Eq. (S1):

\[
\sigma^{a;bc}=-\frac{e^3}{\hbar}\int_{\mathrm{BZ}}\frac{d^d k}{(2\pi)^d}\int d\varepsilon\,f'(\varepsilon)
\operatorname{Re}\operatorname{tr}\!\left[
\mathcal A(\varepsilon,\mathbf k)H_a
\frac{\partial G^R}{\partial\varepsilon}
\Big(H_bG^RH_c+\tfrac12H_{bc}+(b\leftrightarrow c)\Big)
\right].
\]

\[
H_a=\partial_{k_a}H,\quad H_{bc}=\partial_{k_b}\partial_{k_c}H,
\quad G^R=(\varepsilon+\mu-H+i\Gamma I)^{-1},\quad\Gamma>0.
\]

**Normalization audit required first:** the source's printed definition of the spectral matrix differs between main/S1 and supplement S8. Read `RAW_SOURCE_AND_NORMALIZATION.md` before coding. The provisional normalized choice for this task is

\[
\mathcal A=-(G^R-G^A)/(2\pi i),\quad
G^A=(\varepsilon+\mu-H-i\Gamma I)^{-1}.
\]

This choice must be labeled explicitly, cross-checked against the normalized Lorentzian, and the textual discrepancy documented. If not supportable, stop with `BLOCKED_SOURCE_NORMALIZATION`. Do not quietly rescale the answer.

In units `e=hbar=kB=1`, for `a=y,b=c=x` the raw **pointwise** label BEFORE the BZ mean is

\[
Y_{y;xx}(\mathbf k)=-\int d\varepsilon\,f'(\varepsilon)
\operatorname{Re}\operatorname{tr}\!\left[
\mathcal A H_y(-G^RG^R)
\big(2H_xG^RH_x+H_{xx}\big)
\right].
\]

The operator order is mandatory. The `H_xx` term comes from the contact/second-derivative vertex and may not be dropped. For `T=0`, use `f'(eps)=-delta(eps)` so `Y` is simply the displayed integrand evaluated at `eps=0`, with the overall sign already defined by the general expression. For positive T, use the Fermi derivative inside the energy integral; do not interchange unrelated DC or clean limits.

Never substitute a learned or paper-derived geometric formula to generate `Y`.

## C. Exact scope

- Band count: 2 for this checkpoint; generic response evaluator should accept arbitrary square Hermitian matrices when feasible, without hard-coded Pauli algebra.
- Dimensions: periodic 2D momentum BZ, `[-pi,pi)^2`, no duplicated endpoints.
- External q: exactly 0. Response order: second in uniform electric field.
- Tensor: `sigma^{y;xx}` for the active task. Generic `a;b,c` and `(b,c)` symmetry should be supported/tested in the observable code, without requiring a separate paper-specific Kubo implementation.
- Constant finite `Gamma`, equilibrium Fermi function, intrinsic Green-function approximation specified by source. **Do not call this the complete disorder-corrected nonlinear Hall response:** vertex corrections and momentum-dependent self energy are not included in the source approximation.
- T=0 is the primary label (no energy quadrature). One small finite-T check is allowed only after the zero-T matrix tests pass.
- No tau asymptotic expansion, no geometric term identification, no coefficient tomography, no symbolic search, no H7/M7/etc. replay, and no new paper benchmark.

## D. Repository reuse

Inspect the repo, `AGENTS.md`, current branch/status, source tree, test runner, cached evidence, and authoritative cumulative wall-time ledger. Follow existing naming conventions. Source archive `QGEOM_FRAMEWORK_REORG_return.zip` documents `RawObservable` and `HamiltonianModel` but the **live repo takes precedence**.

Implement a generic module conceptually equivalent to

`src/qgeom/observables/nonlinear_dc.py`

and benchmark-specific adapter code only under

`src/qgeom/benchmarks/ulrich_nlhe/`.

Do not edit the Mitscherling/optical/Xiang Kubo backends beyond compatibility imports or a narrowly justified shared primitive. Reuse core quadrature, model/domain, provenance and regression-test plumbing. If second derivatives are absent from `HamiltonianModel`, provide an optional capability/protocol (`second_derivative`/`hessian`) rather than breaking every first-derivative model. Analytic `H_xx` is required for the scientific pilot; finite-difference `H_xx` is only an independent diagnostic.

Proposed generic public constructor (exact class name may differ):

```python
obs = NonlinearDCGreenFunction(
    output_axis='y', input_axes=('x','x'),
    temperature=0.0, gamma=0.18, chemical_potential=-2.90,
    spectral_normalization='unit_integral',
    contact_vertex=True,
    backend='raw_orbital_matrix',
)
labels = obs.evaluate_pointwise(model, state, config)
```

Metadata must record the chosen tensor, source equation, spectral normalization, operator order, symmetrization, units, temperature/chemical potential/broadening, integration mode, and source approximation.

## E. Frozen pilot models and conditions

Use only `CONFIG_ULRICH_NLHE_T001.json` for parameters. Three calibration Hamiltonians are specified: U1 and U2 generic symmetry-broken models, UI an inversion-even null control. All use analytically differentiated trigonometric Bloch matrices. Use `N=12,20`, `Gamma=0.18`, `T=0`, and two predeclared values of `mu` per active model. Use one `Gamma=0.28` repeat at `N=12` for U1 only. For a tiny finite-T quadrature check, use **U1 only** at `N=12,mu=-2.90,Gamma=0.18,T=0.10`, with independent integration orders `64,96,128`; stop if the finite-T 128-node convergence check cannot be achieved in budget and report the limitation.

Do not replace parameters because a response is small. A near-zero response is a valid output; it may make discovery impossible, in which case document an inconclusive pilot rather than generating favorable replacement models.

## F. Independent correctness controls (not geometric answer checks)

1. Direct orbital-basis resolvent inversion and direct matrix trace. Keep this the production label route.
2. Independent numerical matrix evaluation in the eigenbasis using projectors for `G^R,G^A,\partial_eps G^R` **only as a label-backend diagnostic**. Do not use quantum metric or Berry curvature. Require relative/absolute agreement on both pilot models and selected k points.
3. Verify analytic `dG^R/deps=-G^R G^R` against centered numerical eps differences on exposed pilot points, with second-order step convergence.
4. Check `H`, `H_x`, `H_y`, `H_xx` Hermiticity and `H_xx` against centered differences of `H_x` at two specified steps.
5. Check `b<->c` symmetry by a generic `sigma^{a;bc}` pilot (include one distinct `(b,c)` configuration), and specifically verify factor-of-two handling for `(x,x)`.
6. Check invariance under **momentum-independent** orbital unitary basis rotation applied to `H`, `H_a`, `H_bc` (avoid claims for arbitrary k-dependent uncorrected basis changes).
7. Check common energy shift `H->H+cI`, `mu->mu+c` invariance. `H_a,H_bc` remain unchanged.
8. For inversion-even UI, the integrated second-order response must vanish on the inversion-symmetric grid within floating-point tolerance. Do not demand individual pointwise vanishing.
9. Record full BZ average and maximum pointwise magnitude, including cancellations and sign. Compare `N=12` and `N=20`; no convergence order may be claimed from two grids.
10. Negative controls: removing `H_xx`, reversing the operator ordering, or omitting exchange `(b<->c)` should be detected by dedicated tests (not accepted as physics variants).

Set concrete numerical gates using the values frozen in the config (e.g. algebraic comparisons <=1e-10 relative where nonzero, appropriate absolute floors near zero); preserve raw residuals. If controls fail, STOP and return the failing evidence rather than relaxing tolerance.

## G. Source / interpretation boundaries

Allowed local source text: main Eq. (1)-(2), definitions of `H_a,H_bc,G^R,G^A,\Gamma,f`, and supplemental S1 and the normalized spectral-density convention in S8 *only*. No main Eq. (4), Table I, or supplement sections that derive/show geometric channels and coefficients. No importing a prior known formula, precomputed projector decomposition, or fitted parameters from older projects.

A numerical agreement between two resolvent implementations supports code correctness but does **not** independently prove the Keldysh-to-DC starting formula. Label claims must be scoped to the chosen source Eq. (2).

## H. Resource and stop rules

Authoritative ledger must be checked before the first numerical command. The most recent online-reviewed cumulative consumption is `708.863 s / 900 s`, but the live ledger takes precedence.

Maximum additional scientific-command time: **60 s**; per command **20 s**; at most 2 computational threads and one worker; CPU only; maximum 2 diagnosed repair/retest cycles. No dependency installation, GPU/cloud, automated paid APIs, or GitHub push. Do not reset cumulative usage. Stop before any limit is exhausted. Only small tests and grids above are authorized.

A source-convention blocker is a correct return; it does not authorize trying another formula.

## I. Required return

Return exactly `ULRICH_NLHE_KUBO_T001_return.zip` with:

- `report.md` with `READY_FOR_REVIEW / BLOCKED / FAILED / BUDGET_STOP`;
- `SOURCE_NORMALIZATION_AUDIT.md` recording competing printed definitions and chosen convention;
- `raw_label_checks.csv` (all models/conditions, N, max/mean labels, gap, residuals);
- `contact_exchange_tests.csv`, `matrix_backend_comparison.csv`, `derivative_checks.csv`, `inversion_symmetry.csv`;
- source diff/actual new modules and tests;
- raw `RawObservable` API example & metadata;
- test output, exact reproduction commands, dependency versions, source hashes, manifest;
- git status before and after, changed-file list, cumulative budget ledger and exposure register;
- remaining scientific uncertainties and one proposed next step, **not automatically executed**.

No geometric formula or coefficient fit belongs in this packet.

## J. Decision boundary

T001 may be accepted only as a **calibrated independent matrix-label backend**. Do not call a match to the paper's nonlinear geometric result or autonomous discovery successful at this stage.
