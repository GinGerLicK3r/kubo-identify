# Return - Q1_2B_T005, version 1.0

Status: **READY_FOR_REVIEW**. numerical_quality=true; validation_success=true;
source_support_matches=true. H7/H8 remain UNTOUCHED (zero numerical evaluations).
T001-T004 retain their scoped acceptance. T005 is not scientifically accepted.
State versions: 19 before -> 20 authorized -> 21 returned.
Ticket SHA-256: `d9e2886769521c11ce7e762244c39788842500e7643a0a56a00ef8f40ca90477`.
Plan SHA-256: `61ab46f7d86c5dc618c06edd92c3114eb13851e9240cfd9014181acb9b7d4320`.
Selection-freeze SHA-256: `8c04c93c1523cf8f651d6ea887e4efd66116d21ff2bf04a6a8b368fd8ceab4b4`.
Reserved H7/H8 manifest SHA-256: `18d23f74f91297a2014a330f8389d2929864f0c8c5025a15bf589716d1f2f93a`.
Executed-source digest: `11e1eb4fc30d2ffc1f076e3793a6e2156335c41673b2b454a28f727cd25d2740`; components in provenance.json.

## 1. What actually ran — MEASURED

One control probe and one shared science/test batch evaluated exactly H1-H6 on
N256: six batched eigensolves, 393,216 two-by-two samples, no shifted-q solves.
H1-H4 supplied 262,144 training rows; H5-H6 supplied 131,072 validation rows.
The fixed library had 12 columns. There was one full OLS, 11 fixed Ridge fits,
31 fixed LASSO problems and seven deduplicated nonempty-support OLS refits.
Eight tests and all 306 evaluator checks passed; zero repairs,
old-suite reruns, dependency installations or additional cases occurred.

Science attempt science-01 / b6f88e2fb6104f548d734107e39abe35 ran
2026-10-15T21:26:29.949447+00:00 through 2026-10-15T21:26:34.106923+00:00 UTC. Call guards recorded all model,
analytic-geometry and feature-constructor case IDs. H7/H8 parameters were frozen
administratively before H1; neither case entered a solver, cache, feature,
diagnostic or fit. Previous exposed calibration/transfer cases were not reused.

## 2. Scientific result — SOURCE / DERIVED / MEASURED

**MEASURED:** among supports reached by the prescribed LASSO path, the minimum
validation-acceptable cardinality is three: Mx_m1, My_m1, Dx_0 (indices 0,3,7).
Its unpenalized training refit, in original feature units, is

    Y_hat = 1.0006995085712065 Mx_m1
            -1.000450142878902 My_m1
            -1.0014363221717797 Dx_0.

H5 relative L2 is 0.108976%, H6 is 0.079907%, each below the fixed 1% criterion.
Equal-Hamiltonian aggregate R is 0.000955531600523.
The three-term support first appeared at path index 9,
lambda=0.000297364694338. A four-term refit has slightly smaller
aggregate validation error, but the predeclared minimum-cardinality rule selects
the three-term result. No source comparison or coefficient snapping was used to
make that choice. Smaller reached supports failed validation and are retained.

**SOURCE:** the supplied manuscript's reduced static interband paramagnetic
kernel has first-q symmetric expression (Sx/gap)gxy-(Sy/gap)gxx-Dx(gxy), in units
e=hbar=a=1. This is the post-selection reference, not a label generator. It does
not include the omitted symmetric diamagnetic contribution or restore the full
derivative removed before Eq. (12); it is not a nonzero first-q Hall law.

**DERIVED:** the four component blocks with three fixed energy weights span the
prescribed 12-column candidate library for this experiment. The symmetry filter,
Hamiltonians and library are supplied experimental design, not learned discoveries.

**MEASURED interpretation:** the frozen support matches the source support and
its three original-unit coefficients differ by approximately 0.000700, 0.000450
and 0.001436. This supports feature identification within this fixed library,
six Hamiltonians and reached regularization path. It does not prove uniqueness
over all supports/bases, arbitrary tensor discovery or publication novelty.
H5/H6 were used for selection, so these are validation results, not final tests.

## 3. Evidence tables

All reached nonempty supports, deduplicated before validation comparison (R is
a fraction, not percent; both H5 and H6 must be <0.01):

| support indices | column names | first path r | H5 R | H6 R | aggregate R | acceptable |
| --- | --- | --- | --- | --- | --- | --- |
| [7] | Dx_0 | 1 | 0.191920695 | 0.0529551806 | 0.140779623 | False |
| [3, 7] | My_m1, Dx_0 | 7 | 0.0272081797 | 0.0311958909 | 0.0292700244 | False |
| [0, 3, 7] | Mx_m1, My_m1, Dx_0 | 9 | 0.00108975545 | 0.000799070924 | 0.000955531601 | True |
| [0, 3, 6, 7] | Mx_m1, My_m1, Dx_m1, Dx_0 | 14 | 0.00123167042 | 0.00055165529 | 0.000954289154 | True |
| [0, 3, 6, 7, 8] | Mx_m1, My_m1, Dx_m1, Dx_0, Dx_p1 | 23 | 0.00130238087 | 0.00041641104 | 0.000966849028 | True |
| [0, 3, 6, 7, 8, 9] | Mx_m1, My_m1, Dx_m1, Dx_0, Dx_p1, Dy_m1 | 24 | 0.0017978306 | 0.000591536099 | 0.00133830299 | True |
| [0, 3, 6, 7, 8, 9, 11] | Mx_m1, My_m1, Dx_m1, Dx_0, Dx_p1, Dy_m1, Dy_p1 | 26 | 0.00228063681 | 0.000705104827 | 0.00168796876 | True |

Selected, baseline and post-freeze source comparisons:

| case / split | selected R | full OLS R | chosen Ridge R | source FD R | source analytic R |
| --- | --- | --- | --- | --- | --- |
| H1 / train | 0.084912% | 0.199288% | 0.199351% | 0.101752% | 7.978e-16 |
| H2 / train | 0.141482% | 0.069420% | 0.069409% | 0.217020% | 6.411e-16 |
| H3 / train | 0.085801% | 0.072134% | 0.072141% | 0.087114% | 5.946e-16 |
| H4 / train | 0.086155% | 0.061497% | 0.061510% | 0.115306% | 6.460e-16 |
| H5 / validation | 0.108976% | 0.317391% | 0.317541% | 0.174974% | 6.418e-16 |
| H6 / validation | 0.079907% | 0.059694% | 0.059739% | 0.079860% | 5.914e-16 |

Full original-unit selected vector, with source comparison only after freeze:

| index | feature | selected coefficient | source coefficient (post-freeze) |
| --- | --- | --- | --- |
| 0 | Mx_m1 | 1.0006995085712065 | 1.0 |
| 1 | Mx_0 | 0 | 0.0 |
| 2 | Mx_p1 | 0 | 0.0 |
| 3 | My_m1 | -1.0004501428789021 | -1.0 |
| 4 | My_0 | 0 | 0.0 |
| 5 | My_p1 | 0 | 0.0 |
| 6 | Dx_m1 | 0 | 0.0 |
| 7 | Dx_0 | -1.0014363221717797 | -1.0 |
| 8 | Dx_p1 | 0 | 0.0 |
| 9 | Dy_m1 | 0 | 0.0 |
| 10 | Dy_0 | 0 | 0.0 |
| 11 | Dy_p1 | 0 | 0.0 |

model_errors.csv and source_diagnostics.csv retain full-grid relative L2, MSE,
absolute RMS/max errors, label norms/RMS, signed complex mean and absolute
integrated residuals for every fitted model/case. The BZ measure is
dkx*dky/(2*pi)^2, so the integral is the arithmetic mean. No relative integrated
error is formed near zeros and no sign is clipped. These are not per-point
percentage bounds or independent-Hamiltonian claims for each momentum row.

Numerical geometric errors (relative L2) and measured spectral safety:

| case | gxx R | gxy R | Dx(gxy) R | Dy(gxx) R | min gap | mu margin |
| --- | --- | --- | --- | --- | --- | --- |
| H1 | 0.000376419028 | 0.000271997614 | 0.00104165159 | 0.000873744727 | 3.23 | 1.59427358769 |
| H2 | 0.000697284273 | 0.00043423614 | 0.00217510486 | 0.00161778317 | 3.19 | 1.58376308715 |
| H3 | 0.000339538158 | 0.000305272434 | 0.000875187678 | 0.000868992275 | 4.56 | 2.20674415181 |
| H4 | 0.000428996085 | 0.000348760197 | 0.00115523997 | 0.000792415288 | 4.32 | 2.15963407666 |
| H5 | 0.000537112483 | 0.000501599509 | 0.00177774391 | 0.00143559384 | 2.88 | 1.42315703394 |
| H6 | 0.000297775439 | 0.000280719292 | 0.000799606672 | 0.000614616671 | 5.52 | 2.73314003898 |

Each geometry ratio is below 0.0075. Analytical RMS<=1e-12 was predeclared as
near-zero; in that branch both absolute RMS and max error must be <=1e-10.
No near-zero branch was needed. All observed gaps exceed 0.5, mu=0 stays inside
the gap, and derived model-specific lower bounds were verified. Full band extrema,
absolute geometry errors, complex residuals and check denominators are saved.

## 4. Independent verification and selection protocol

The new Hamiltonian/current constructor explicitly implements dH/dkx,dH/dky,
d2H/dkx2,d2H/dkx dky. Numerical eigenvectors feed the unchanged accepted direct
Kubo derivative and spectral sums. The accepted projector-centered-difference
routine constructs gxx,gxy,Dx(gxy); Dy(gxx) uses its same periodic difference
operator. The normalized-d analytic diagnostic extends the accepted derivative
formula to mixed harmonics, independently of labels. All prior scientific code
remains byte-identical. Source coefficients are absent from the fitting module;
the source-mapping module was imported only after SELECTION_FREEZE.json was
written and hashed. The frozen record includes split/features/scales, all path
coefficients/supports, validation comparisons, baselines and the selected model.

The source expression was available in the supplied context. Thus “blind” here
means source information is excluded from algorithmic training/selection, not
that the implementer was unaware of the manuscript. Analytical geometry was
used for QA before selection, never as a fitted feature or label replacement.

The pooled scaled design has rank 12 and condition number
199.407226706, below 1e6. All 12 singular
values, column norms, RMS scales and matrices are in identifiability.json.
Maximum absolute Pearson column correlation is
0.975509375077; the uncentered
RMS-Gram off-diagonal maximum is separately reported. Correlation is substantial,
so full rank is not a proof of robust identification under arbitrary changes.

Training-only RMS scaling has no centering, intercept, target scaling or sign
constraint. OLS/refits use lstsq(rcond=1e-12), with stationarity <=1e-10.
Ridge minimizes ||y-Zb||^2/(2M)+lambda*||b||^2/2, with training-only
lambda_ref=trace(Z^T Z/M)/12=0.99999999999999722. Its fixed relative
penalties are 1e-8 through 1e2. The lowest validation aggregate selected relative
lambda=1e-08; this remains a secondary baseline.

LASSO minimizes ||y-Zb||^2/(2M)+lambda*||b||_1. lambda_max=
0.0094034972982900734, from training only. Exactly lambda_max*10^(-5r/30),
r=0,...,30 was evaluated. Deterministic cyclic coordinate descent on the Gram
matrix used warm starts and fixed-sign active-set acceleration, with objective
decrease required. This is one solver per prescribed penalty, not an adaptive
penalty extension. Exact nonzero supports were retained without coefficient
threshold pruning. Each solution passes global KKT normalized by
max(lambda_max,lambda,1e-30) at tolerance 1e-9. Maximum observed normalized KKT
residual is 3.222641564e-12. All path records,
iterations, acceleration counts, objectives, coefficients and support/refit IDs
are supplied. There were 31
small linear solves internal to LASSO acceleration; these are not extra OLS refits.

Selection uses only H5/H6 errors: minimum acceptable cardinality, then minimum
equal-Hamiltonian aggregate, then first occurrence at larger lambda for ties
within 1e-12. The unchanged source comparison occurred afterward. Largest
analytic-source relative L2 residual across H1-H6 is
7.977608454e-16.

For each H1-H6, sufficient_statistics.json includes original-unit G=X^T X,
v=X^T Re(y), t=Re(y)^T Re(y), imaginary-label energy, row count, feature norms
and means. Training pooling/scales and scaled Gram/vector are also included.
For any supplied beta, RSS=t-2 beta^T v+beta^T G beta+||Im(y)||^2. These records
reconstruct every fitted Hamiltonian-level L2 objective without physics. Tests
verified this identity against direct full-grid errors and recomputed all LASSO
KKT/objectives plus baseline/refit stationarity. Near-perfect residuals from
Gram subtraction can suffer cancellation; scalar full-grid values are retained.
Statistics alone cannot reconstruct full-grid maximum errors, which are measured
records. Four fixed point witnesses per H1-H6 contain k, complex Y_K and all
12 numerical/analytical feature columns. Full-array hashes/shapes/dtypes document
transient arrays, but full arrays were not retained or copied into the packet.

## 5. Resource accounting

Task numerical/test/control time: 5.170346200 s of 120 s, including
1.015915100 s control and 4.154431100 s science/tests.
Retained project time: 95.073743200 s of 600 s. One initial batch, zero repairs.
One CPU worker, at most two numerical threads configured before imports.
The runner enforces 45 s science-command and remaining aggregate ceilings,
project locking, STARTED/terminal records, Windows Job Object containment and
duplicate-success refusal. The 1 s control timeout's measured overhead is charged.

Measured peak worker memory: 230,424,576 bytes. The 2 GiB target is advisory, not
an enforced memory cap. AI usage/cost is unavailable. Numerical subprocess time
does not include editing, artifact packaging or AI interaction duration.

Baseline project size: 97,345,032 bytes. T005 explicitly sets a
120 MiB whole-project target, 10 MiB incremental target and 6 MiB ZIP target.
All final sizes are verified after sealing; exact sizes and ZIP SHA are in the
adjacent Q1_2B_T005_return.validation.json sidecar. No old evidence was deleted.

## 6. Reproduction and changes

Actual completed commands, from the project root:

```powershell
& 'C:\Users\goose\AppData\Local\Programs\Python\Python313\python.exe' -B scripts/run_task.py --task Q1_2B_T005 --phase controls
& 'C:\Users\goose\AppData\Local\Programs\Python\Python313\python.exe' -B scripts/run_task.py --task Q1_2B_T005 --phase science
```

Python 3.13.1, NumPy 2.2.2, Windows-11-10.0.26100-SP0.
No other numerical dependency was required or installed. Reuse valid evidence;
do not rerun this completed batch. New task-specific model/geometry/fitter/post-
comparison/evaluator modules and tests, configuration, runner registration and
administrative preparation/packaging are supplied with snapshots and changes.diff.
The pre-existing project is untracked with no Git commits; exact hashes document
the executed code. All 1352 immutable prior files were verified
unchanged. Original scientific modules and prior exposure records are preserved.

## 7. Failure analysis and integrity notes

No numerical or implementation failures, repairs, rejected Hamiltonians or
resource overruns occurred. One- and two-column reached supports failed the
validation rule; they were not omitted. The 31-penalty path reached seven distinct
nonempty supports. This is not an exhaustive search over all 4095 nonempty
12-column supports. The selected support should not be called globally unique.

The matching T004 archive hash was checked before scoped acceptance was added.
Plan and H7/H8 reserved-manifest hashes precede all science; selection hash
precedes source comparison. H1-H4 training and H5-H6 validation outcomes are now
exposed for subsequent development. H7/H8 remain untouched. Event logs and hashes
document local chronology, not activity outside this project.

## 8. State and one proposed next task — PROPOSED

State version 21 is READY_FOR_REVIEW; T005 awaits online scientific acceptance.
Retain the frozen selection, complete path/refit/baseline records, sufficient
statistics, witnesses, reserved manifest, code and ledger. Remaining authorized
task time is 114.829653800 s and project time is 504.926256800 s; balances
do not authorize more work. Before/after state and append-only ledger are included,
with all starts reconciled.

Proposed next task only: after online review and a separately forwarded ticket,
evaluate this frozen selected model on reserved H7/H8 without refitting, to obtain
the untouched final-test evidence that T005 does not provide. This proposal was
not implemented or executed. No new model, neural work, q^2 study or literature
research has been started. Stop after this return.
