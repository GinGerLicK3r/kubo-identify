# MITS_DC_T001 return — version 1.0

Status: **READY_FOR_REVIEW**. This is an empirical library recovery, not an exact formula
or proof. No local source-answer comparison was performed. Stop for review.

## Scientific summary

The supplied finite-Gamma, q=0 longitudinal DC benchmark was implemented in the
existing canonical repository. Raw labels use the unreorganized full 2x2 matrix
trace, while numerical eigensystems/projectors and scalar Lorentzian integrals
build the independent candidate library. No neural network, Hall response,
external-q expansion, q1 formula reuse, or automatic basis generation was run.

Frozen learned result:

```text
(3.1414391008) * Ipp_vpx2 + (3.14147519363) * Imm_vmx2 + (0.229426107109) * Ipm_D1_gxx + (6.27176185791) * Ipm_D2_gxx
```

| Retained candidate | Coefficient in physical internal units |
|---|---:|
| Ipp_vpx2 | 3.1414391008 |
| Imm_vmx2 | 3.14147519363 |
| Ipm_D1_gxx | 0.229426107109 |
| Ipm_D2_gxx | 6.27176185791 |

The complete 18-column vector and scales are in SELECTION_FREEZE.json. In
particular, the Ipm_D1_gxx term is retained exactly as selected; it has not been
removed or repaired using knowledge of a source formula. All unselected
coefficients remain zero. This result is **empirically recovered from the
supplied candidate library**, with E0=1 and e=hbar=k_B=a=1.

Final summary: `{"equal_block_relative_l2": 0.0010882498644344905, "maximum_block_relative_l2": 0.0023409138995141763, "all_goals_met": true}`. All twelve N64 M5/M6
condition blocks pass the fixed 1% relative-L2 goal. M5 and M6 are now exposed
tests. Every six-block M4 validation error also passed before test exposure.

## Frozen design and source boundary

The attached handoff, preserved byte-for-byte, specified this task. Its claim
that an earlier return was accepted was not used to promote a prior checkpoint.
The user's instruction to implement the handoff authorizes only MITS_DC_T001.
No outside paper text was fetched. SOURCE_BOUNDARY.md contains all used source
equations. Final formulas around Eqs. 63-71 remain outside this local task.
See raw_kubo_source_mapping.md for equation-to-code provenance.

The six exact model parameters, roles and six conditions per model are returned
in configuration.json and the executed example manifests. T=.15, Gamma=.18/.4,
mu=-1.5/0/1.7. The target remains momentum resolved on [-pi,pi)^2; there is no
Brillouin-zone integration before fitting. Internal pseudospin components have
zero intracell displacement, making the prescribed partial-H current consistent.

Minimum direct gaps are M1=2.2, M2=2.7, M3=2.9, M4=2.5, M5=3.3 and M6=2.8.
To satisfy the pre-fit gap requirement without exposing reserved response
data, preflight checked only each H(0,0) spectrum. The rigorous lower bound
2(m-bx-by) is attained there because dx=dy=0 and dz is minimal. Thus all six
global minimum gaps were certified before fitting. This spectrum-only safety
inspection is explicitly separate from final response/feature evaluation.
M5/M6 full grids, features and Kubo labels were evaluated only after freeze.

## Quadrature and geometry diagnostics

Gauss-Legendre energy integration used [-4,4]. Before labels were generated
for fitting, the fixed 8-by-8 momentum subsets of M1 and M4 were evaluated at
orders 64,96,160,256 across all six conditions. Both code paths use the same
nodes but independently compute matrix labels and scalar Ipp/Imm/Ipm primitives.
For every non-negligible sampled value, the chosen order must change by less
than .1% to the next prescribed order. Orders 64 and 96 failed this rule;
their failed convergence rows are retained. **Order 160
was selected**, with maximum pointwise relative change to 256 of
2.6463051e-05 (0.002646%). All 144 quadrature comparison rows are saved.
The omitted Fermi-derivative mass outside the interval is
5.246187539324828e-12; this is a tail-mass diagnostic, not
a claimed rigorous relative conductivity error bound.

N32/N64 geometry diagnostics cover M1 and M2. The predeclared interpretability
limit was 2% relative metric error at N64, scaled quadratically for other grids;
the refinement-ratio limit was .35. For M1, gxx relative error falls from
4.4368% (N32) to 1.1465% (N64); for M2 from 3.4052% to .8704%. All component
checks pass. Gauge tests apply independently random band phases. N96 covers
only M1/M4 and two conditions each after the formula is frozen. Complete
metric and response diagnostic tables are returned.

The N96 diagnostic improves the projector metric but does not uniformly
improve prediction with the N64-fitted coefficients. For M4 at Gamma=.18,
mu=-1.5, the frozen error changes from 0.022534% to 0.051551%; at Gamma=.4,
mu=0 it changes from 0.123826% to 0.256737%. M1's two N96 errors are 0.005143%
and 0.504450%. This is evidence of mesh sensitivity/possible absorbed numerical
bias, not evidence that any selected term is an exact continuum coefficient.
No coefficient was changed and no N96 M5/M6 calculation was performed.

## Regression and every validation/test error

All 73,728 training rows are concatenated from M1-M3 only. Columns are RMS
scaled without centering; no intercept is fitted. The existing source-agnostic
least-squares and coordinate-descent LASSO routines were reused. Full-library
OLS, 11 fixed Ridge penalties and a 31-point descending LASSO path were run.
Every distinct nonempty LASSO support was OLS-refitted: 7
supports. Selection required all six M4 errors below 1%, then minimum support
size, minimum RMS validation error, then larger first lambda. The four retained
terms were frozen and hashed before any final test conductivity/feature access.
Full OLS scaled rank is 18, condition number
32765.035523639588; the selected support condition
number is 11.714685139599842. Collinearity
in the full library and mesh sensitivity limit coefficient interpretation.

| Role | Condition block | N | Relative L2 error | Absolute RMS error |
|---|---|---:|---:|---:|
| validation | M4_G0.18_U-1.5 | 64 | 0.022534% | 1.0082666e-05 |
| validation | M4_G0.18_U0.0 | 64 | 0.058798% | 3.4450213e-06 |
| validation | M4_G0.18_U1.7 | 64 | 0.004508% | 4.6551063e-05 |
| validation | M4_G0.4_U-1.5 | 64 | 0.075243% | 2.4151514e-05 |
| validation | M4_G0.4_U0.0 | 64 | 0.123826% | 1.3430305e-05 |
| validation | M4_G0.4_U1.7 | 64 | 0.004534% | 1.805179e-05 |
| final_test | M5_G0.18_U-1.5 | 64 | 0.003548% | 1.9306419e-05 |
| final_test | M5_G0.18_U0.0 | 64 | 0.201873% | 2.2837224e-06 |
| final_test | M5_G0.18_U1.7 | 64 | 0.030785% | 9.4963134e-06 |
| final_test | M5_G0.4_U-1.5 | 64 | 0.013744% | 3.0408485e-05 |
| final_test | M5_G0.4_U0.0 | 64 | 0.234091% | 1.0031742e-05 |
| final_test | M5_G0.4_U1.7 | 64 | 0.081201% | 2.3811171e-05 |
| final_test | M6_G0.18_U-1.5 | 64 | 0.008066% | 6.0741262e-06 |
| final_test | M6_G0.18_U0.0 | 64 | 0.126260% | 1.0185371e-06 |
| final_test | M6_G0.18_U1.7 | 64 | 0.003815% | 2.4278919e-05 |
| final_test | M6_G0.4_U-1.5 | 64 | 0.034924% | 1.3354343e-05 |
| final_test | M6_G0.4_U0.0 | 64 | 0.146851% | 4.5309354e-06 |
| final_test | M6_G0.4_U1.7 | 64 | 0.003760% | 9.5044869e-06 |
| refinement | M1_G0.18_U-1.5 | 96 | 0.005143% | 3.7298867e-05 |
| refinement | M1_G0.4_U0.0 | 96 | 0.504450% | 4.7419494e-05 |
| refinement | M4_G0.18_U-1.5 | 96 | 0.051551% | 2.3066556e-05 |
| refinement | M4_G0.4_U0.0 | 96 | 0.256737% | 2.784592e-05 |

All OLS/Ridge/support-refit diagnostics and physical coefficient vectors are in
selection_table.json and selection_table.csv. LASSO supports, iteration counts
and KKT residuals are preserved. No final source coefficients enter any fit,
test, normalization, selection, subtraction, or repair.

## Verification and actual execution

Four stages each passed six unittest methods: 24 successful test executions
and 558 recorded numerical/dependency checks, with
0 required numerical failures. A pre-execution ast
syntax inspection caught a malformed multi-line with statement and it was
fixed before any numerical command. Its log is retained. The inherited Ridge
description was also corrected from the old 12-column text to 18 columns
before outcomes; the original config and updated hash are both preserved.
No numerical repair or scientific rerun occurred. Lower quadrature-order
convergence failures are evidence of quadrature selection, not erased failures.

Maximum label imaginary residual: 1.57496618359e-16.
Minimum label: 1.72547794083e-05. Green inverses, A Hermiticity and
positivity, H/current Hermiticity, the current derivative, minimum gaps, phase
invariance, quadrature, finite-difference geometry, dependency direction,
training-only scaling, freeze chronology, saved prediction reproduction and
historical artifact/ledger preservation all passed. The raw backend also ran
with NumPy H-diagonalization routines patched to fail, confirming no such
routine is needed in production labels.

Actually executed from the repository in PowerShell:

```powershell
& 'C:\Users\goose\AppData\Local\Programs\Python\Python313\python.exe' -B scripts/prepare_mits_dc.py
& 'C:\Users\goose\AppData\Local\Programs\Python\Python313\python.exe' -B scripts/run_task.py --task MITS_DC_T001 --phase controls
& 'C:\Users\goose\AppData\Local\Programs\Python\Python313\python.exe' -B scripts/run_task.py --task MITS_DC_T001 --phase preflight
& 'C:\Users\goose\AppData\Local\Programs\Python\Python313\python.exe' -B scripts/run_task.py --task MITS_DC_T001 --phase data
& 'C:\Users\goose\AppData\Local\Programs\Python\Python313\python.exe' -B scripts/run_task.py --task MITS_DC_T001 --phase fit
& 'C:\Users\goose\AppData\Local\Programs\Python\Python313\python.exe' -B scripts/run_task.py --task MITS_DC_T001 --phase final
```

These are recorded successful reproduction commands, not permission to replay
exposed experiments. The runner rejects duplicate successful stages and the
example wrapper reuses them. The exact execution sources and per-command
environments/logs are returned. No push, merge, dependency installation, or
other project task was performed.

## Provenance, resources and return contents

Inspected base Git commit: `f2ce675afe1b07170bcbbd4a4144618d31c70abf`; the checkout was already
dirty. Before-state hashes and status are preserved, with a task-specific
diff for existing files and complete new sources. Archive SHA-256 supplied by
the user: `0dc81da3ab9fec7d1cd6f4b279bcc0083e0e7daeb76197694d4fbbf435ed0707`. Candidate manifest SHA-256:
`b94708a2aa44312defd00890fe8478c0e4e783af9ce7a868d35650ad2466e0fa`. Configuration SHA-256: `5ebb027b55d83daf0551001396592758641fb322c079c47081be1f3c29e88820`.
Selection freeze SHA-256: `4e7e8070300e16775e6da7f931ad634212b2788f06004e09a1f4d5006d8f2246`.
Versions: `{"python": "3.13.1", "numpy": "2.2.2", "platform": "Windows-11-10.0.26100-SP0"}`.

Task subprocess time **53.641168200/150 seconds**; cumulative project time
**393.253581400/600 seconds**, leaving **206.746418600 seconds**. Every individual
research command remained below 45 seconds. Two numerical threads, one worker,
CPU only; measured peak working set 154955776 bytes (2 GiB target, not an enforced
memory ceiling). AI interaction usage is unavailable. The original ledger byte
prefix and every protected prior source/config/outbox hash are unchanged.

All N64 training/validation/final X/y blocks and saved final predictions are
included in datasets/. Full N32/N64 band caches and N96 arrays remain locally,
with exact paths/hashes/array shapes/dtypes in cache_manifest.json. This makes
the return compact without discarding the refinement evidence. No new plot
was required or generated. The source boundary and supplied review note are
included verbatim. Review status is not scientific acceptance.

## One proposed next task

The online advisor should compare the frozen support and coefficients with the
source's final formula, tracking its metric normalization and the observed
N64-to-N96 sensitivity, before proposing another bounded calculation. This
comparison has not been done locally. No Hall benchmark or neural extension
has been started.
