# MITS_DC_T002 return — version 1.0

Status: **READY_FOR_REVIEW**. **A. strong evidence for finite-difference compensation.**
This is evidence about the empirically selected D1 term, not a proof of an
exact continuum identity or automatic recovery of minimal support. Stop for review.

## Main result and fixed intervention

The forced old-four-support refit returns a D1 coefficient of **0.0 in floating
point**, giving **r_D1=0.0** with the ticket's denominator 0.229426107109.
The newly selected sparse model improves RMS blockwise validation relative L2
from 0.00064550114645 to 9.15298374442e-15.
These satisfy the ticket's category A rule. The three substantial coefficients
survive the more accurate geometry backend; the D1 coefficient disappears.
These observations support the compensation explanation; neither is a proof.

The user requested implementation of the attached handoff. Its instructions
define MITS_DC_T002's scope. Its wording that T001 was accepted did not itself
promote any scientific checkpoint in live state. All previous task records,
returns, failed evidence and cumulative ledger entries were preserved.

All four reference hashes and all 36 N64 cached X/y blocks matched the prior
return before numerical work. **Zero raw labels were regenerated.** The only
scientific intervention is the feature metric. The Hamiltonians, grid, GL160
quadrature on [-4,4], six thermodynamic conditions, 18-term library, E0=1,
training-only RMS scaling, solvers, penalties, 31-point path and 1% per-M4-block
criterion are unchanged. M1-M3 train; M4 validates. M5/M6 are only
previously_exposed_diagnostic, accessed after freeze. No N96, new response
Hamiltonian, sweep, source-answer comparison, neural training or continuum
extrapolation was run. The algebraic four-band unit-test fixture is not a
new physical experiment.

## Numerical geometry verification

The new general finite-dimensional projector derivative uses the supplied
Hermitian dH/dk and an isolated band eigensystem. It is independent of response
labels and fitting. A separate interband-matrix-element expression checks the
same metric without constructing dP. Production contains no two-band d-hat
formula. The existing analytical metric remains diagnostic only.

All required checks were run before refitting for M1-M4 and after freeze for
the M5/M6 diagnostics. The largest relative discrepancy across spectral
self-consistency, independent random U(1) phases and analytical comparisons
is 9.59632012137e-16, below the
unchanged 1e-10 bound. Maximum absolute discrepancies are included for every
component in spectral_metric_checks.csv. FD gxx analytical relative errors
range from 0.7651% to 1.1465% on these grids; spectral errors are near roundoff.

All six nonmetric columns match T001 exactly (maximum relative discrepancy
0.0). The explicit
projector_fd fallback also reproduces the complete old design matrix within
1e-12. Independent four-band fixtures check all band indices, batch/unbatched
inputs, finite-perturbation dP, Hermiticity, zero trace, random phases and
degeneracy rejection. A too-small selected-band gap raises an error rather
than silently changing the denominator or falling back.

## Selected coefficients and support limitation

| Selected candidate | Physical-unit coefficient |
|---|---:|
| Ipp_vpx2 | 3.141592653589825 |
| Imm_vmx2 | 3.141592653589803 |
| Ipm_D2_gxx | 6.283185307179266 |
| Ipm_D3_gxx | 9.388141352587222e-14 |
| Ipm_D2_gyy | 8.529997135962961e-14 |

The last two coefficients are approximately 1e-13. They remain selected and
are not pruned or rounded to zero. No expected source support or constants
were used. Every coefficient is available at full precision in JSON/CSV.

The fixed LASSO path offered only these distinct nonempty supports:

| Support | RMS validation relative L2 | Acceptable |
|---|---:|---|
| Imm_vmx2 | 0.817188955 | False |
| Ipp_vpx2,Imm_vmx2 | 0.207155026 | False |
| Ipp_vpx2,Imm_vmx2,Ipm_D2_gyy | 0.0988225648 | False |
| Ipp_vpx2,Imm_vmx2,Ipm_D2_gxx,Ipm_D3_gxx,Ipm_D2_gyy | 9.15298374e-15 | True |

The three-term support formed by the large coefficients was **not** proposed
by the path and was not separately tried. Thus the five-term model is the
minimum acceptable support available under the frozen procedure, not a
demonstration of minimal physical support. Failed smaller-support validation
rows are retained. The full-library scaled rank remains 18; condition number
changes from 32765.0355 to
32876.6946. Selected-support condition changes
from 11.7146851 to 12.4125028.
Full-library collinearity and exact-nonzero support selection limit inference.

The old-four-support diagnostic was computed only after the independent T002
selection freeze, so it could not steer the fit. The old FD fit was reused,
not recomputed. Its spectral counterpart has validation aggregate relative L2
7.64548237471e-15.

| Old-support candidate | T001 FD | T002 forced spectral | Relative coefficient change |
|---|---:|---:|---:|
| Ipp_vpx2 | 3.141439100801 | 3.14159265359 | 0.004887976% |
| Imm_vmx2 | 3.141475193633 | 3.14159265359 | 0.003739006% |
| Ipm_D1_gxx | 0.2294261071092 | 0 | 100% |
| Ipm_D2_gxx | 6.271761857906 | 6.28318530718 | 0.182141% |

The intraband and D2 terms retain their signs and change by the small amounts
shown. D1 collapses. These are descriptive coefficient-stability findings,
not new selection tolerances. backend_comparison.csv covers every candidate,
including zeros and newly selected terms. column_correlations.json contains
centered Pearson and uncentered cosine/Gram diagnostics for both backends;
the regression itself remains uncentered.

## Prediction errors and chronology

Selected training aggregate relative L2 is
5.68557882105e-15 (all training rows concatenated).
Validation aggregate is the RMS of the six blockwise relative errors, and its
worst block is 1.15808371091e-14.
The 12 previously_exposed_diagnostic blocks have aggregate relative L2
1.17858253247e-14, worst
2.27184982529e-14. They provide no
fresh generalization evidence and never influence selection.

| Role | Block | Relative L2 | Absolute RMS |
|---|---|---:|---:|
| train | M1_G0.18_U-1.5 | 3.15516149e-15 | 2.2882934e-15 |
| train | M1_G0.18_U0.0 | 5.79053345e-15 | 1.70178973e-17 |
| train | M1_G0.18_U1.7 | 1.00831555e-14 | 3.91436107e-15 |
| train | M1_G0.4_U-1.5 | 3.0099801e-15 | 8.59864959e-16 |
| train | M1_G0.4_U0.0 | 6.97615381e-15 | 6.55775212e-17 |
| train | M1_G0.4_U1.7 | 1.00941275e-14 | 1.50070022e-15 |
| train | M2_G0.18_U-1.5 | 3.57728527e-15 | 1.05918924e-15 |
| train | M2_G0.18_U0.0 | 1.67005954e-14 | 1.47320557e-17 |
| train | M2_G0.18_U1.7 | 9.99927647e-15 | 4.62398594e-15 |
| train | M2_G0.4_U-1.5 | 4.04777847e-15 | 4.91287368e-16 |
| train | M2_G0.4_U0.0 | 1.80991044e-14 | 6.33683816e-17 |
| train | M2_G0.4_U1.7 | 1.03513579e-14 | 2.02816248e-15 |
| train | M3_G0.18_U-1.5 | 3.24133521e-15 | 2.4143692e-15 |
| train | M3_G0.18_U0.0 | 4.86441026e-15 | 1.0024105e-17 |
| train | M3_G0.18_U1.7 | 1.00497363e-14 | 6.30359286e-16 |
| train | M3_G0.4_U-1.5 | 3.06234198e-15 | 8.96904587e-16 |
| train | M3_G0.4_U0.0 | 6.25691672e-15 | 3.94884889e-17 |
| train | M3_G0.4_U1.7 | 9.8763825e-15 | 3.89917224e-16 |
| validation | M4_G0.18_U-1.5 | 4.47627109e-15 | 2.00291536e-16 |
| validation | M4_G0.18_U0.0 | 1.05351522e-14 | 6.17265358e-17 |
| validation | M4_G0.18_U1.7 | 1.01510447e-14 | 1.04817172e-14 |
| validation | M4_G0.4_U-1.5 | 5.68685363e-15 | 1.82535813e-16 |
| validation | M4_G0.4_U0.0 | 1.15808371e-14 | 1.25606861e-16 |
| validation | M4_G0.4_U1.7 | 1.01062571e-14 | 4.02403081e-15 |
| previously_exposed_diagnostic | M5_G0.18_U-1.5 | 3.1724753e-15 | 1.72653772e-15 |
| previously_exposed_diagnostic | M5_G0.18_U0.0 | 9.37740142e-15 | 1.06083318e-17 |
| previously_exposed_diagnostic | M5_G0.18_U1.7 | 1.00349353e-14 | 3.09548235e-16 |
| previously_exposed_diagnostic | M5_G0.4_U-1.5 | 3.28903262e-15 | 7.27719214e-16 |
| previously_exposed_diagnostic | M5_G0.4_U0.0 | 1.08678396e-14 | 4.65729928e-17 |
| previously_exposed_diagnostic | M5_G0.4_U1.7 | 1.06234583e-14 | 3.11518642e-16 |
| previously_exposed_diagnostic | M6_G0.18_U-1.5 | 4.46168206e-15 | 3.35969107e-16 |
| previously_exposed_diagnostic | M6_G0.18_U0.0 | 2.09284384e-14 | 1.6882997e-17 |
| previously_exposed_diagnostic | M6_G0.18_U1.7 | 1.00689817e-14 | 6.40716769e-15 |
| previously_exposed_diagnostic | M6_G0.4_U-1.5 | 6.90339149e-15 | 2.6397045e-16 |
| previously_exposed_diagnostic | M6_G0.4_U0.0 | 2.27184983e-14 | 7.00956455e-17 |
| previously_exposed_diagnostic | M6_G0.4_U1.7 | 1.01639023e-14 | 2.56921403e-15 |

The immutable selection SHA-256 is `5ba916b937823a44abc4589f28a4c58e2fe61a2ef9ee3ef2cbc5018432e6e58a`.
events.jsonl records selection freeze before both the forced-support diagnostic
and any M5/M6 feature/response access. All labels predate this task; hashing
their files during preflight did not evaluate diagnostic predictions.

## Errors preserved and reporting correction

There were no required numerical failures and no numerical repair cycles.
The rejected one-, two- and three-term LASSO supports are retained in the
selection table. The two roundoff-scale selected coefficients are retained.

Initial standard-library preparation used PATH Python 3.10, which lacked
NumPy package metadata. It failed before numerical imports or calculation;
the partial setup, original baseline and error log were preserved. Preparation
was resumed using the already installed Python 3.13 environment. No dependency
was installed, no scientific budget reset, and no numerical attempt erased.

The executed reporting logic provisionally returned category B because it
additionally required the new support size to be <= the old size. That was
stricter than the supplied rule. This reporting-only condition was corrected
to compare sparse-model validation quality without adding a cardinality gate.
The selected five-of-eighteen model has better validation and r_D1=0, so the
report category is A. The original B classification, original executed source,
corrected current source and exact one-condition diff are all included.
No coefficient, selected support, validation threshold or freeze hash changed.
The corrected reporting line was checked by exact-text/AST inspection, not a
new numerical execution. The tests/logs refer to the executed-source snapshot.

## Tests and actually executed reproduction

Four accounted stages passed, with 24 passing
test-method executions, 8 stage-specific skips,
and 324 required numerical checks. The skips prevent redoing
algebraic fixtures or full-fit reproduction in unrelated stages. The prescribed
fit-stage reproduction independently reloaded cached blocks and repeated
OLS, all 11 Ridge penalties, all 31 LASSO points, support refits and selection:
the entire result object matched exactly. It is included in the task budget.
The label generator was patched to raise throughout the experiment and replay.

Actually executed from the canonical repository in PowerShell:

```powershell
& 'C:\Users\goose\AppData\Local\Programs\Python\Python313\python.exe' -B scripts/prepare_mits_dc_bias.py
& 'C:\Users\goose\AppData\Local\Programs\Python\Python313\python.exe' -B scripts/run_task.py --task MITS_DC_T002 --phase controls
& 'C:\Users\goose\AppData\Local\Programs\Python\Python313\python.exe' -B scripts/run_task.py --task MITS_DC_T002 --phase preflight
& 'C:\Users\goose\AppData\Local\Programs\Python\Python313\python.exe' -B scripts/run_task.py --task MITS_DC_T002 --phase data
& 'C:\Users\goose\AppData\Local\Programs\Python\Python313\python.exe' -B scripts/run_task.py --task MITS_DC_T002 --phase fit
& 'C:\Users\goose\AppData\Local\Programs\Python\Python313\python.exe' -B scripts/run_task.py --task MITS_DC_T002 --phase final
```

The fit command above is the actually executed reproduction command, not an
authorization to replay this completed task. The runner rejects successful
duplicate stages. Per-command argv, environment, time limits, logs and the
deterministic reproduction record are included. No old scientific task ran.

## Implementation, provenance and resources

geometry.py supplies the reusable spectral functions. dc_features.py exposes
both backends and defaults to spectral_projector when dH/dk is supplied.
mits_dc_run.py explicitly requests projector_fd for historical compatibility.
kubo.py, discovery.py, q1_discovery_fit.py and spectral.py remain byte-identical.
No old test was weakened. New code, tests, current source and exact diffs are
returned alongside the executed source. This distinction includes the small
reporting correction described above.

Base Git commit: `f2ce675afe1b07170bcbbd4a4144618d31c70abf`; checkout was already dirty.
Incoming archive SHA-256: `009b7b5b63dc347eae5fd2b8f9638ed433ab5f93fd41d8b500ab32566a2bf5f2`.
Configuration SHA-256: `90a2e2fdb24a75b2106c23bd1e8c72623a992b75042814b5380cf46ac54f6970`.
Executed source manifest SHA-256: `a74c699483094bf2c4c28215c0655584f6583ceab3de3fd1c030fae2cc62dbf5`.
Versions: `{"python": "3.13.1 (tags/v3.13.1:0671451, Dec  3 2024, 19:06:28) [MSC v.1942 64 bit (AMD64)]", "numpy": "2.2.2", "platform": "Windows-11-10.0.26200-SP0"}`.

Task numerical/test use **8.977694300/90 seconds**, cumulative use
**402.231275700/600 seconds**, leaving **197.768724300 seconds**. Prior
consumption 393.253581400 seconds was retained. Command cap was
30 seconds; CPU only, two numerical threads, one worker. Peak recorded working
set was 101773312 bytes. No network, paper lookup, packages, agents, or cloud work.
AI usage is unavailable. All previous protected hashes and the entire prior
ledger byte prefix are unchanged. No scientific acceptance is inferred.

datasets/ contains the 36 spectral X blocks with unchanged copied labels.
cache_manifest.json links each to its original T001 file and SHA-256. All
18 coefficients for every refit, path supports, block errors, rank/condition,
correlations, absolute/relative metric errors, state, cumulative ledger and
hash manifest are included. No convergence plot is required by this ticket;
no new convergence calculation was performed. This packet ends the task.
