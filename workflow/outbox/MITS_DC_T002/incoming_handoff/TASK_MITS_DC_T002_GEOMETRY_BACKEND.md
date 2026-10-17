# MITS_DC_T002 — Distinguish physical support from finite-difference compensation

Version: 1.0  
Parent: `MITS_DC_T001`  
Status: **PROPOSED; execute only when Wen forwards this task to the local verifier/Codex.**

## 1. Scientific question

The accepted MITS_DC_T001 fit used projector finite-difference quantum geometry and selected

```text
Ipp_vpx2
Imm_vmx2
Ipm_D1_gxx
Ipm_D2_gxx
```

with physical-unit coefficients

```text
3.1414391008
3.14147519363
0.229426107109
6.27176185791
```

The same frozen coefficients became less stable when the projector metric was refined from N=64 to N=96 on already-exposed M1/M4 diagnostics. This raises a specific numerical-identifiability question:

> Is the extra `Ipm_D1_gxx` support a physical term, or is it compensating for the O(h^2) error of finite-difference projector geometry?

This task must answer that question **without using the published final Mitscherling decomposition to modify or select the model**.

The decisive intervention is to replace finite-difference geometry by a general nondegenerate **spectral-projector derivative backend** based on `dH/dk`, while keeping the raw Kubo labels, candidate library, train/validation split, thermodynamic conditions, quadrature rule, and regression rules unchanged.

This is a numerical-method discrimination task. It is not a new final-test experiment and must not be presented as one.

---

## 2. Frozen evidence and chronology

Use the repository state produced by MITS_DC_T001. Do not reset or re-run successful work unnecessarily.

Reference hashes from the accepted return:

- `MITS_DC_T001_return.zip` SHA256: `b9a3f3621b2e9c149745124aa77fde151b5ed9509cc30fae081f2e07f8ea19f8`
- `configuration.json` SHA256: `5ebb027b55d83daf0551001396592758641fb322c079c47081be1f3c29e88820`
- `SELECTION_FREEZE.json` SHA256: `4e7e8070300e16775e6da7f931ad634212b2788f06004e09a1f4d5006d8f2246`
- `QUADRATURE_FREEZE.json` SHA256: `589cc0388ebe83244be25d4395ad415b40f3347e6cef1dec6087f638d4258fa1`

Prior cumulative numerical/test wall time is `393.2535814001004 s` out of the project ceiling `600 s`. Preserve that ledger; do not reset it.

M5 and M6 were exposed in T001. They are no longer untouched tests for any refit. They may be used only as clearly labelled **previously-exposed diagnostics**, and only after the T002 formula is frozen from M1-M4.

---

## 3. What must stay frozen

Do not change any of the following:

- Hamiltonians M1-M6 and their parameters.
- M1-M3 = training; M4 = validation.
- Thermodynamic conditions: `T=0.15`, `Gamma in {0.18,0.40}`, `mu in {-1.50,0,1.70}`.
- Momentum domain `[-pi,pi)^2` and primary grid `N=64`.
- Energy quadrature interval `[-4,4]` and selected Gauss-Legendre order `160`.
- 18-column candidate library and E0=1.
- Training-only RMS scaling, no centering, no intercept.
- OLS/Ridge/LASSO solvers and 31-point LASSO path.
- Validation acceptance threshold: every M4 condition block relative L2 < 1%.
- Selection rule: minimum acceptable support cardinality, then minimum RMS validation error, then larger first lambda.
- Raw matrix-Kubo label definition and implementation.

**Do not regenerate T001 labels if the cached N=64 labels are valid and provenance-matched.** Reuse them. If cache provenance is unavailable or invalid, stop and report before recomputing a large label set.

---

## 4. New geometry backend — required general implementation

Implement a reusable nondegenerate spectral-projector derivative backend. Do not hard-code the two-band d-hat formula into the production backend.

For a Hermitian Hamiltonian

\[
H(\mathbf k)|n\rangle = \epsilon_n|n\rangle,
\qquad
P_n=|n\rangle\langle n|,
\]

and an explicitly supplied derivative

\[
K_i \equiv \partial_{k_i}H,
\]

the derivative of a nondegenerate band projector is

\[
\boxed{
\partial_i P_n
=
\sum_{m\neq n}
\frac{
P_m K_i P_n + P_n K_i P_m
}{\epsilon_n-\epsilon_m}.
}
\]

The metric is then

\[
\boxed{
g^{(n)}_{ij}
=
\frac12\operatorname{Re}\operatorname{Tr}
[(\partial_iP_n)(\partial_jP_n)].
}
\]

Implement a second, algebraically equivalent internal check using interband matrix elements:

\[
\boxed{
g^{(n)}_{ij}
=
\operatorname{Re}
\sum_{m\neq n}
\frac{
\langle n|K_i|m\rangle
\langle m|K_j|n\rangle
}{(\epsilon_n-\epsilon_m)^2}.
}
\]

These two spectral constructions must agree numerically before they are used as production features.

For the MITS model, `vx = partial_x H` and `vy = partial_y H` already exist analytically in `src/qgeom/mits_dc_model.py`; use them as `K_x,K_y`.

### Required API direction

Refactor the reusable feature path so it can select a geometry backend explicitly, for example:

```python
bands = band_geometry(
    H,
    vx,
    vy,
    h,
    metric_backend="spectral_projector",
)
```

with at least:

```text
"spectral_projector"   # preferred when dH/dk is available
"projector_fd"         # existing fallback/diagnostic
```

The backend choice and implementation version/hash must be written into result provenance.

Long-term package policy: when analytic/autodiff `dH/dk` is available and bands are nondegenerate, formula discovery should prefer `spectral_projector`; finite-difference projectors remain a fallback and convergence diagnostic.

---

## 5. Independence requirements

Preserve the existing separation:

```text
RAW LABEL PATH:
H, vx -> resolvent/spectral matrix -> matrix Kubo trace -> y

FEATURE PATH:
H, vx, vy -> eigensystem/projectors -> metric backend -> candidate X
```

`src/qgeom/kubo.py` must not import geometry or candidate-basis code.

The new spectral metric may use the same Hamiltonian and current derivatives, but may not use Kubo labels or regression coefficients.

Do not use the published final Mitscherling formula, known support, or known constants to prune terms, change penalties, change the validation rule, or repair coefficients.

The prior suspicious term `Ipm_D1_gxx` may be tracked because it was selected empirically in T001; that is a numerical-bias hypothesis, not a source-answer constraint.

---

## 6. Required numerical checks before refitting

Use N=64 on at least M1, M2, and M4; all six models are preferred if cheap.

### 6.1 Spectral metric self-consistency

For occupied/lower-band geometry, compare:

1. projector-derivative spectral formula;
2. interband-matrix-element spectral formula.

Required normalized L2 discrepancy for each of `gxx`, `gyy`, `gxy`:

```text
<= 1e-10
```

and maximum absolute discrepancy must also be recorded.

### 6.2 Gauge invariance

Apply independent random U(1) phases to numerical eigenvectors at each k. Recompute the spectral metric through the projector/matrix-element implementation. Require normalized differences <= 1e-10.

### 6.3 Model-specific analytic diagnostic

The existing `analytic_metric_diagnostic` in `mits_dc_model.py` may be used **only as an independent diagnostic**, not as the production feature backend.

Compare spectral `gxx,gyy,gxy` against that diagnostic. Target relative L2 <= 1e-10 (allow a slightly looser `1e-9` only if justified by recorded floating-point conditioning).

### 6.4 No hidden change to nonmetric columns

Rebuild the N=64 design matrix using the same primitive spectral integrals and new geometry backend.

For candidate columns that do not contain `gxx`, `gyy`, or `gxy`, require agreement with the prior T001 N=64 design values to floating-point tolerance (`<=1e-12` relative where nonzero, plus absolute reporting near zero), modulo deterministic recomputation order.

This confirms that the only scientific intervention is the geometry backend.

---

## 7. Primary refit experiment

Use only M1-M3 for training and M4 for validation, exactly as in T001.

Re-run the **same** OLS, Ridge, LASSO path, distinct-support OLS refits, and predeclared validation selection using the spectral-projector geometry features.

Do not tune hyperparameters based on the old four-term result.

Save:

- all 18 physical-unit coefficients for every refit;
- all supports along the LASSO path;
- M4 block errors;
- scaled rank/condition number;
- selected support and formula;
- training/validation aggregate errors;
- column correlations.

Freeze the T002 selected formula before any M5/M6 diagnostic evaluation.

---

## 8. Forced old-support diagnostic — required

Independently of the newly selected support, OLS-refit the **old T001 four-term support only** on the new spectral geometry:

```text
Ipp_vpx2
Imm_vmx2
Ipm_D1_gxx
Ipm_D2_gxx
```

This is not allowed to influence T002 model selection. It is a direct numerical-bias diagnostic.

Report the coefficient ratio

\[
r_{D1}
=
\frac{|\beta^{\rm spectral}_{D1}|}
{|0.229426107109|}.
\]

Also report the change in `Ipm_D2_gxx`, both intraband coefficients, and validation error.

Interpretation rule:

- `r_D1 <= 0.1` together with an equally good or better sparse validation model is **strong evidence** that the old D1 term was finite-difference compensation.
- `0.1 < r_D1 < 0.5` is suggestive but not decisive.
- `r_D1 >= 0.5` means backend replacement alone does not explain the term; preserve the result and recommend a multi-resolution continuum-coefficient task rather than deleting it manually.

These are diagnostic categories, not acceptance thresholds that may be engineered by changing the fit.

---

## 9. Backend comparison table — required

Produce a table with one row per candidate and at least these columns:

```text
candidate
beta_T001_FD_selected_or_zero
beta_T002_spectral_selected_or_zero
beta_old4_refit_FD
beta_old4_refit_spectral
selected_T001
selected_T002
```

Also record:

- T001 vs T002 validation aggregate error;
- full-library and selected-support condition numbers;
- metric relative error of FD vs spectral vs analytic diagnostic;
- whether each coefficient is stable under backend change.

The report should clearly distinguish:

```text
physical-support evidence      = survives accurate backend change
numerical-compensation evidence = shrinks/disappears when the numerical error source is removed
```

Do not call either a proof.

---

## 10. Exposed M5/M6 diagnostic — optional but allowed after freeze

M5/M6 are already exposed from T001. If budget permits, after T002 freeze evaluate the selected spectral-backend formula on M5/M6 and label the results explicitly:

```text
previously_exposed_diagnostic
```

Do not call them held-out, untouched, test, or generalization data for T002.

No new Hamiltonians may be invented in this task.

---

## 11. Stop conditions and resource limits

This task is deliberately small because raw Kubo labels should be reused.

- CPU only.
- Max 2 numerical threads, 1 worker.
- No network access, package installation, external paper lookup, cloud compute, or subagents.
- Per numerical/test command <= 30 s.
- New task numerical/test wall-time cap: **90 s**.
- Project cumulative cap remains **600 s**; prior consumed value is `393.2535814001004 s`.
- Maximum 2 repair cycles after the first numerical attempt.
- Reuse valid T001 labels and quadrature whenever provenance matches.
- Do not regenerate M5/M6 Kubo labels.
- Do not run a new parameter sweep or increase N beyond 64 in this task.

Stop and return `BLOCKED` rather than silently changing the scientific setup if cached labels cannot be trusted or the new backend encounters degeneracy not covered by the nondegenerate formula.

---

## 12. Required code changes

Prefer minimal changes to the canonical repository. Expected locations are illustrative; adapt to the repository if its structure has evolved.

### `src/qgeom/geometry.py`
Add reusable functions resembling:

```python
spectral_projector_derivative(energies, vectors, dH, band_index, gap_tol=...)
quantum_metric_from_projector_derivatives(dP_i, dP_j)
quantum_metric_from_interband_matrix_elements(energies, vectors, dH_i, dH_j, band_index, gap_tol=...)
```

They must support at least a general finite-dimensional nondegenerate eigensystem, not only 2x2 Hamiltonians.

### `src/qgeom/dc_features.py`
Allow `band_geometry(..., metric_backend=...)` and keep the existing FD implementation available.

### tests
Add focused tests for:

- spectral projector derivative vs interband metric;
- gauge invariance;
- analytic two-band diagnostic agreement;
- backend switching;
- Kubo/geometry dependency separation;
- nonmetric-column invariance;
- deterministic reproduction of the T002 fit from cached labels.

Do not weaken existing tests.

---

## 13. Required return

Return `MITS_DC_T002_return.zip` containing at minimum:

```text
report.md
configuration.json
source_state_hashes.json
spectral_metric_checks.csv
backend_comparison.csv
selection_table.csv/json
lasso_path.csv
learned_coefficients.csv
forced_old_support_refit.json
response_errors.csv
SELECTION_FREEZE_T002.json
resource_accounting.json
budget_ledger.csv
changed_file_manifest.json
MANIFEST.sha256.json
executed_source/...
```

The report must state one of:

```text
A. strong evidence for finite-difference compensation
B. suggestive but inconclusive
C. backend change does not explain the extra term
D. blocked / numerical failure
```

and explain why, using the predefined `r_D1` diagnostic plus support/error stability.

Do not compare the learned coefficients to the published source constants in this local task. The online scientific review will do that after the return is frozen.

Return status: `READY_FOR_REVIEW`, `BLOCKED`, `BUDGET_STOP`, or `FAILED`.
