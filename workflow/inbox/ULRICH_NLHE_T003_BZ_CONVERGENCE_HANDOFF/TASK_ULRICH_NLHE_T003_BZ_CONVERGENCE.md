# ULRICH_NLHE_T003 — Convergence of the accepted nonlinear Hall Kubo integral

**Version:** 1.0 — one active checkpoint. **State:** PROPOSED, becomes locally authorized if Wen forwards this file.  
**Required return:** `ULRICH_NLHE_T003_return.zip`  
**Focus:** continuum momentum-integration credibility of the accepted **T=0**, **spatial-q=0**, Hall-projected *raw microscopic Green-function* tensor.  
**Not in scope:** geometric tomography, analytic-formula discovery, new paper models, finite-temperature repair, source-answer comparison, disorder-vertex corrections.

## 1. Existing evidence and precise question

`ULRICH_NLHE_T001` validated the source-defined pointwise Green-function trace; `ULRICH_NLHE_T002` validated the algebraic Hall projector. Its source-defined label is

\[
\sigma_{\mathrm H}^{y;xx}(\mathbf k)=\frac23\bigl[\sigma^{y;xx}(\mathbf k)-\sigma^{x;xy}(\mathbf k)\bigr],
\]

where both raw tensor components include input-field exchange and the correct Hessian/contact vertex. This is a projection of the full raw tensor, **not** a geometric identity.

Previous periodic BZ means at \(\Gamma=0.18\) changed sign between `N=12` and `N=20` for all four exposed U1/U2 cases. In particular:

| Model | mu | N12 | N20 |
|---|---:|---:|---:|
| U1 | -2.90 | +0.000797256598 | -0.025742860275 |
| U1 | -3.35 | +0.026070942766 | -0.003625108601 |
| U2 | -3.05 | +0.045220253080 | -0.030266794914 |
| U2 | -3.50 | -0.045845099826 | +0.001261364061 |

These are recorded failures of numerical stability, **not** contradictory physical theories. This task tests whether the same *unchanged* microscopic integrand yields a stable BZ integral under controlled refinement.

## 2. Immutable physics and conventions

Use unchanged, exact T001/T002 Hamiltonians `U1`, `U2` and the four chemical potentials above. Do not choose easier mu's, change masses, use a different model, or tune gamma based on an outcome.

- `T=0`, `Gamma=0.18`, `e=hbar=k_B=1`, `mu` as above.
- Two-band periodic \(\mathbf k\in[-\pi,\pi)^2\), endpoint excluded.
- Use existing `qgeom.observables.nonlinear_dc.NonlinearDCGreenFunction` *without changing its physics*.
- Use existing `qgeom.observables.tensor_projection.project_quadratic_tensor` for spot-checking the 2-component formula.
- Retain **provisional unit-integral S8 spectral normalization**, with no inferred agreement to the main-text spectral prefactor.
- Retain source-defined contact \(H_{xx}\) for `y;xx` and \(H_{xy}\) for `x;xy` and both source orderings. Never approximate `x;xy` using `x;xx`.
- BZ convention: `mean_k = (1/N**2) sum_{k on grid} value(k)`, equivalent to \(\int_{BZ}d^2k/(2\pi)^2\) for this square BZ. No extra factors of \((2\pi)^2\).
- The raw **pointwise** Hall projection is computed *before* taking a BZ mean. Averages of pointwise `yxx`, `xxy` should satisfy the linear relation to the mean of `hall_yxx`.

## 3. Reuse the actual reorganized repository

Inspect the current checkout and ledger before coding. The returned T002 source contains:

```
src/qgeom/benchmarks/ulrich_nlhe/models.py
    controls(config), momentum_grid(n), PeriodicControl
src/qgeom/observables/nonlinear_dc.py
    NonlinearDCGreenFunction, quadratic_dc_at_energy
src/qgeom/observables/tensor_projection.py
    project_quadratic_tensor
src/qgeom/benchmarks/ulrich_nlhe/run.py
    existing small T001 pilot runner
src/qgeom/validation/
    existing metrics, freeze, provenance and sampling utilities
```

Preferred *generic new* utility: `src/qgeom/validation/bz_convergence.py` (or extend an equivalent existing tested utility). Its inputs should be precomputed scalar pointwise arrays/mesh metadata; it must have **no dependency on Ulrich, nonlinear Hall, Berry curvature, metric, paper formula, or regression**.

Preferred thin *benchmark adapter*: `src/qgeom/benchmarks/ulrich_nlhe/bz_convergence_run.py`, which constructs U1/U2 and calls the accepted observable twice per mesh point (`y;xx` and `x;xy`). Use `PointState` as the current API requires. Do not create another raw Green-function or tensor-projector implementation.

## 4. Frozen design, before any new physical response evaluation

Write `T003_DESIGN_FREEZE.json` (and hash it) with the exact config, code identities, model/mu list, resource counters, convergence rules, mesh offsets, and exposed status **before** the first new integrated response.

Only the four already-exposed U1/U2 conditions are allowed. The `UI` inversion-null control is optional at `N=64` solely as a numerical check, not a new data split. New final-test Hamiltonians are **forbidden**.

Primary grid sequence for each of the four cases:

```
N = [32, 48, 64, 96, 128]
```

The earlier `N=12` and `N=20` means must be included unchanged as historical context; do not recompute when backed by valid cached evidence.

For a phase-shift/aliasing diagnostic, also compute a **half-cell shifted** periodic mesh at `N=96` for each of the same four conditions:

\[
k_{j}(N,s)=-\pi+\frac{2\pi(j+s)}{N}, \quad j=0,\ldots,N-1,\quad s=\tfrac12
\]

with `s=1/2` on both axes. This is a quadrature shift, not a change to H or its parameters. Report shifted and unshifted results separately; do not silently combine them into a more favorable average.

The execution can be staged from small to large N. However, **do not change the predetermined grid schedule or the acceptance thresholds after observing intermediate data**. If budget/time fails, return the completed partial sequence without claiming convergence.

## 5. Implement the numerical computation

For each (model,mu,N,mesh_shift), evaluate:

\[
y_{yxx}(\mathbf k)=\sigma^{y;xx}(\mathbf k),\qquad
 y_{xxy}(\mathbf k)=\sigma^{x;xy}(\mathbf k),
\]

and define

\[
y_{\rm H}(\mathbf k)=\frac23[y_{yxx}(\mathbf k)-y_{xxy}(\mathbf k)].
\]

Record for all three scalar arrays:

- normalized BZ mean;
- RMS over momentum points;
- minimum, maximum, maximum absolute value;
- finite fraction and flags for nonfinite values;
- exact 2-component algebraic consistency of BZ means.

For `y_H` also record positive/negative signed contributions and cancellation index
\(\mathcal C_N=\operatorname{mean}_k|y_H|/\max(|\operatorname{mean}_k y_H|,10^{-15})\).

Do not interpret large cancellation as a new physics mechanism. It indicates that normalized relative errors of the integrated value can be fragile.

Chunk evaluation over k when needed, e.g. <= 4096 momentum points per batch, retaining stable float64 reductions and finite checks. Reuse exact N and mu caches only if numerical configuration/source hash matches; record cache hits.

## 6. Independent controls

- At predetermined local momentum points, cross-check the frozen `sigma_H[y;xx]` against the **full six-component raw tensor + accepted projector**; error <= `1e-10` relative OR `1e-11` absolute. This is a low-cost spot check on the `N=64` U1 mu=-2.9 case; do not require the complete full tensor at every mesh point.
- At least one `N=64` grid case must check the exact pointwise identity `hall_yxx=2/3*(yxx-xxy)` from the saved arrays, and that `mean(hall)` equals the same combination of saved raw means within roundoff (`<=1e-11` absolute).
- For optional UI inversion null, if used, require `abs(mean(hall)) <= max(1e-11, 1e-10*pointwise_rms)`. Do not compute UI at all high grids.
- The minimum direct gap from the same model at every grid remains > 1; report actual minima.
- Record \(\Gamma/\Delta k\) resolution context: per grid, estimate \(\max_{n,k}|\nabla_kE_n|\,\Delta k/\Gamma\) from accepted band velocities. This is a **resolution diagnostic only**, not a source-derived convergence proof or extra acceptance gate.

## 7. Quantitative BZ-convergence gate

Let `I_N=mean(y_H)` on the unshifted N grid; let `R_N = rms(y_H)`; let `I_96_shift=mean(y_H)` on the half-cell-shifted N96 grid. Define the scale/floor based on `N=128`:

\[
\epsilon_{\rm int} = \max\{0.01|I_{128}|,\;0.001R_{128},\;10^{-10}\}.
\]

For **each of the four** active model/mu cases, require both:

\[
|I_{128}-I_{96}|\le\epsilon_{\rm int},
\qquad |I_{96}^{\rm shift}-I_{96}|\le\epsilon_{\rm int}.
\]

Also record `|I_96-I_64|`, `|I_64-I_48|`, the entire signed convergence sequence, and change ratios. No Richardson extrapolation or monotonic convergence claim is permitted from insufficient evidence.

**Signal interpretability:** if \(|I_{128}|\le 5\epsilon_{\rm int}\), classify the integrated Hall value as `CANCELLATION_DOMINATED`, not a resolved nonzero signal, even when the absolute quadrature differences pass. If a case has a resolved nonzero signal, require `I_64`, `I_96`, and `I_128` to share its sign; if an earlier coarse-grid sign differs, report it plainly and do not treat it as failure by itself.

Report outcomes **per case**, separately as:

- `CONVERGED_RESOLVED_SIGNAL` (both numerical gates pass and nonzero value resolved);
- `CONVERGED_CANCELLATION_DOMINATED` (both numerical gates pass but sign/nonzero magnitude is unresolved);
- `INCONCLUSIVE_GRID` (either numerical gate fails, or planned grids not completed);
- `FAILED_PHYSICS_CHECK` (independent tensor/vertex/covariance checks fail).

**Checkpoint acceptance:** all four active cases must pass the two numerical gates; at least one active case must be `CONVERGED_RESOLVED_SIGNAL`. If none resolves a nonzero value, present `INCONCLUSIVE_INTEGRATED_SIGNAL` even if all quadrature differences are small. If a case is inconclusive, **do not tune U1/U2/mu, lower Gamma, adjust criteria, or claim integration is converged**.

The 0.1%-RMS absolute fallback is designed to avoid false claims of relative accuracy when Hall contributions nearly cancel. Note it is a numerical credibility criterion for these four cases, not a proof of integration convergence for all two-band models.

## 8. Computation budget and stopping

First reconcile the repository's authoritative cumulative numerical/test-subprocess ledger. The latest **accepted online** value is

```
714.8657760 / 900 seconds, remaining 185.1342240 seconds
```

Authorize at most **125 additional accounted scientific/test subprocess seconds** in this task, at most **35 seconds per command**, subject always to the existing **900-second project ceiling**. CPU only, at most two numerical threads, one worker, at most two diagnosed repair-and-rerun cycles. Stop before any limit would be exceeded; record interrupted commands conservatively.

A smaller actual consumption is expected but not promised. Batch by model/case/grid, checkpoint progress on disk after successful chunks, and do not rerun successful chunks if another fails. Do not install dependencies, spawn agents, call paid APIs, or push to GitHub.

**Fix stale workflow metadata prospectively:** the T002 review found `workflow/state.json` top-level `active_task_id` and `latest_return_path` pointing to Mitscherling despite correct Ulrich per-task state. Preserve the history and old ledger; reconcile these pointers without deleting prior results or rewriting previous state snapshots. Record exactly what changed.

## 9. Information boundary

This task uses only the accepted raw Kubo tensor and algebraic Hall projection. The paper's final Berry-curvature/quantum-metric-dipole decomposition is **not allowed** as a computational target, convergence reference, control, or label.

Do not calculate geometric candidate features, create a tomography bank, run LASSO/spline/neural learning, or perform symbolic regression. Do not use future holdout Hamiltonians. No finite-temperature quadrature repair.

The BZ integral may identify the integrated physical response, but it does **not** by itself fix the unique local geometric integrand: integration-by-parts classes remain a separate problem for later discovery.

## 10. Required deliverables and return

Return `ULRICH_NLHE_T003_return.zip`, with:

1. `report.md`: scope, actual work, table of all 4 cases and their N sequence, historical sign flips, numerical outcomes, failure/limitations, no claim to a geometric expression.
2. `T003_DESIGN_FREEZE.json`, frozen design hash and source/config hashes.
3. `bz_mean_convergence.csv`: every model/mu/N/shift, `mean_yxx`, `mean_xxy`, `mean_hall`, Hall RMS and extrema, gap, finite status, cancellation index.
4. `bz_grid_gate.csv`: per-case `I64`, `I96`, `I96_shift`, `I128`, `R128`, epsilon, step/shift deviations, sign stability and classification.
5. `resolution_diagnostics.csv`: N, `Delta k`, max band velocity, velocity displacement / gamma; label as diagnostic only.
6. `raw_tensor_spot_checks.csv`: two-component versus full-projected tensor and input exchange/Hessian evidence, actual residuals.
7. `cache_and_source_provenance.json`, changed-code list/diff, tests and exact execution commands/logs, package versions, git status before/after.
8. Updated **append-only** `workflow/budget_ledger.csv`, reconciled state pointers, exposure registry (all U1/U2 already exposed; no new holdouts opened).
9. Manifest SHA-256 for returned files, and one proposed next task only—not executed.

Return status: `READY_FOR_REVIEW`, `INCONCLUSIVE_GRID`, `INCONCLUSIVE_INTEGRATED_SIGNAL`, `FAILED`, `BLOCKED`, or `BUDGET_STOP`.

**Do not advance to geometric coefficient tomography within T003.**
