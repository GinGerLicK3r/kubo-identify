# Return - Q1_2B_T004, version 1.0

Status: **READY_FOR_REVIEW**. Numerical quality, refinement quality, coefficient
recovery and exposed-transfer descriptive criteria all passed. Stages 1-3 retain
their scoped online acceptance; T004 is not scientifically accepted.
State: 17 before -> 18 authorized -> 19 returned.
Ticket SHA-256: `4a8b538dbcf04c911c07a03bde2213b69b9652ba530ca6a76040860e1fc1c685`.
Source PDF SHA-256: `a73c7222c0b8c1c33162d97ba730330aefc56e3f1730c34b470434f653831dbb`.
Plan SHA-256: `bd0380ab7400e4916407cb24c16392f8bb627b393602e3a96a1fcc92c3537082`.
N256 fit-freeze SHA-256: `484d96f2fafc5102abd423dbcd927e1bd84bb4035b4744d1dc2865d39a21205f`.
Richardson-freeze SHA-256: `154df10e1c6e6245a1c04c34762e31659490adc430cda71f4978a498d9ceb69c`.
Executed-source digest: `ee15cc20659123d658b25d1cadf5aa7e83605358822b6b87f142a262754a0752` (component hashes in provenance.json).

## 1. What actually ran

One control probe and one shared science/test batch completed C0,CX,CY at N256,
one three-column calibration OLS fit, then Tmix,Tani,Tcoupled at N256. Exactly six
batched eigensolves covered 393,216 two-by-two matrices. No shifted-q solve, old
grid recomputation, extra fit or old test-suite run occurred. One raw-design SVD
was used solely for the required conditioning diagnostic. Eight tests and all
238 numerical checks passed, with no repairs or missing dependencies.

Science attempt science-01 / 57c36dd707634598b87c8d7590c1166d ran
2026-10-15T19:01:26.914820+00:00 through 2026-10-15T19:01:31.188575+00:00 UTC. The exact
commands, caps and logs are included. Four fixed witnesses per case (24 total)
are copied from those grids. Full N256 arrays existed only in RAM.

## 2. Scientific result

The new primary calibration fit, in original feature units, is

    beta_256 = (1.0005107947982423, -1.0009160310387715, -1.00193260082495).

**Measured:** each coefficient is closer to (1,-1,-1) than its N128 estimate.
The largest absolute deviation is 0.00193260082495,
below 0.003. All calibration relative L2 errors are below 0.005 (0.5%). The
source-vector-on-FD error decreases from historical N128 for all six cases.
All three exposed transfer errors are also below 0.005.

**Source-defined:** the target remains the coefficient of i*qx in the symmetric
xy/yx reduced static interband paramagnetic kernel, with occupied k anchored and
midpoint currents. Phi1=(Sx/gap)gxy_FD, Phi2=(Sy/gap)gxx_FD and Phi3=Dx(gxy_FD).
Units e=hbar=a_lattice=1, mu=0 and T=0; no change to the supplied manuscript's
Eq. (12) representation or its omitted full-derivative/diamagnetic contributions.
This is not a complete symmetric conductivity, nonzero linear-q Hall response,
or discovery of an unrestricted feature basis.

**Interpretation:** observed coefficient orders are close to two and the
source-vector FD errors approach second-order refinement. This supports the
finite-difference interpretation for these grids/models. Three resolutions and
Richardson diagnostics do not prove a continuum limit. Transfer cases were
already exposed in T003; these are refinement diagnostics, not untouched tests.

## 3. Evidence tables

Historical N64/N128 coefficients were read from the original T002 freeze, without
refitting. p=log2(abs(beta64-beta128)/abs(beta128-beta256)); it was not set to 2.

| coefficient | N64 | N128 | N256 | abs deviation N256 | observed p | Richardson (diagnostic) |
| --- | --- | --- | --- | --- | --- | --- |
| A | 1.0082359281177304 | 1.0020463772245827 | 1.0005107947982423 | 0.0005107947982 | 2.011048778 | 1.0000041275518046 |
| B | -1.0146416023739038 | -1.0036633666786445 | -1.0009160310387715 | 0.0009160310388 | 1.998541139 | -0.99999901673081892 |
| C | -1.0306178734252809 | -1.0077150395439753 | -1.0019326008249501 | 0.001932600825 | 1.985776144 | -0.99997957361837309 |

All Richardson denominators were finite and safe under the predeclared relative
threshold 1e-12. beta_inf=beta256+(beta256-beta128)/(2**p-1). FIT_FREEZE_N256.json
and RICHARDSON_FREEZE.json were written before comparison to (1,-1,-1).
Richardson values never enter a prediction. No irregular/undefined order was
encountered; the CSV includes differences, ratios, denominators and status fields.

All five prescribed or QA predictors at N256 (only beta256 FD is primary):

| case / role | beta256 FD R | beta128 on N256 FD R | source FD R | beta256 analytic R | source analytic R |
| --- | --- | --- | --- | --- | --- |
| C0 / calibration | 0.168200% | 0.601139% | 0.255923% | 0.193260% | 6.583e-16 |
| CX / calibration | 0.167936% | 0.600214% | 0.255527% | 0.192963% | 7.135e-16 |
| CY / calibration | 0.160160% | 0.577214% | 0.244946% | 0.185684% | 7.201e-16 |
| Tmix / EXPOSED transfer diagnostic | 0.162823% | 0.585067% | 0.248563% | 0.188169% | 6.670e-16 |
| Tani / EXPOSED transfer diagnostic | 0.120848% | 0.658185% | 0.145430% | 0.191751% | 6.582e-16 |
| Tcoupled / EXPOSED transfer diagnostic | 0.135013% | 0.621958% | 0.204580% | 0.192078% | 6.688e-16 |

All primary calibration and exposed-transfer cases meet R<0.005. The old beta128
on new N256 features is retained as a diagnostic; it is not selected as a new
primary. The source vector is also diagnostic only.

Primary predictions use the original complex Y_K for errors:

| case | MSE | absolute RMS | max abs | label L2 | label RMS | mean residual (real, imag) |
| --- | --- | --- | --- | --- | --- | --- |
| C0 | 9.863146470e-10 | 3.140564674e-05 | 2.817385899e-04 | 4.779942253e+00 | 1.867164943e-02 | [-3.4571600111347515e-20, -2.4070955825293256e-22] |
| CX | 9.864876577e-10 | 3.140840107e-05 | 2.817385899e-04 | 4.787853845e+00 | 1.870255408e-02 | [1.2946410562220574e-20, -1.6969170826824944e-20] |
| CY | 9.926979347e-10 | 3.150710927e-05 | 3.009949123e-04 | 5.036091701e+00 | 1.967223321e-02 | [4.4490986248365937e-07, 1.6978579750598063e-21] |
| Tmix | 9.904622350e-10 | 3.147160998e-05 | 2.971436479e-04 | 4.948160927e+00 | 1.932875362e-02 | [-3.559278899870546e-07, -3.39389620391093e-21] |
| Tani | 9.383953316e-11 | 9.687080735e-06 | 5.141043497e-05 | 2.052076297e+00 | 8.015923034e-03 | [1.4691636902138415e-07, -1.1061141949899698e-20] |
| Tcoupled | 2.519728742e-10 | 1.587365346e-05 | 1.003694497e-04 | 3.009827879e+00 | 1.175714015e-02 | [2.3837922500537e-07, 1.1734849458771812e-20] |

Mean residual equals the signed complex BZ integral under dkx*dky/(2*pi)^2;
integrated comparison is absolute only. These are full-grid pointwise errors,
not per-momentum percentage bounds. evaluations.csv contains the same complete
metrics for all 30 case/predictor combinations, without clipping signs.

Source-vector FD refinement (R values, not percentages):

| case | source FD E64 | E128 | E256 | p64->128 | p128->256 | improves |
| --- | --- | --- | --- | --- | --- | --- |
| C0 | 0.0397841902 | 0.0101773422 | 0.00255922892 | 1.96683438 | 1.99157975 | PASS |
| CX | 0.0397228183 | 0.010161592 | 0.00255526519 | 1.96684153 | 1.99158152 | PASS |
| CY | 0.0380875036 | 0.00974132579 | 0.00244946131 | 1.96712769 | 1.99165363 | PASS |
| Tmix | 0.0386464212 | 0.00988497376 | 0.00248562591 | 1.96702578 | 1.99162795 | PASS |
| Tani | 0.0229178064 | 0.00579945168 | 0.0014543016 | 1.98248055 | 1.99559001 | PASS |
| Tcoupled | 0.0319934034 | 0.00814552854 | 0.00204580338 | 1.97369425 | 1.99334082 | PASS |

Pairwise error order is log2(Ecoarse/Efine). The additional three-grid difference
order is recorded explicitly in source_fd_convergence.csv; it is distinct from
the pairwise estimate and is not forced to two. All six E256<E128 targets pass.

Separate geometric finite-difference errors:

| case N256 | gxx relative L2 | gxy relative L2 | Dx(gxy) relative L2 |
| --- | --- | --- | --- |
| C0 | 8.408465415e-04 | 4.991920982e-04 | 2.559228920e-03 |
| CX | 8.408465415e-04 | 4.991920982e-04 | 2.559228920e-03 |
| CY | 8.408465415e-04 | 4.991920982e-04 | 2.559228920e-03 |
| Tmix | 8.408465415e-04 | 4.991920982e-04 | 2.559228920e-03 |
| Tani | 4.894977850e-04 | 3.619210124e-04 | 1.466595388e-03 |
| Tcoupled | 6.705527914e-04 | 4.097142955e-04 | 2.059932704e-03 |

No additional per-component geometry threshold was introduced. Absolute errors
and diagnostic means are retained in geometry_errors.csv and metrics.json.

## 4. Independent verification and sufficient statistics

Calibration H/current matrices use the unchanged accepted q1_kernel constructor;
transfer cases use the unchanged accepted q1_transfer_model. Both pass numerical
eigenpairs to the accepted direct matrix derivative. Projector differences use
unchanged q1_geometry; normalized-d diagnostics use the accepted calibration and
transfer diagnostic modules. Analytical geometry never constructs Y_K or the
primary FD features. Source comparisons are deferred until both freezes exist.

| check family | max normalized residual | limit |
| --- | --- | --- |
| eigenpair | 1.747779092e-15 | 1e-10 |
| orthonormal | 1.332267630e-15 | 1e-10 |
| completeness | 1.332340297e-15 | 1e-10 |
| Sx_formula | 1.333152767e-15 | 1e-10 |
| Sy_formula | 1.309488809e-15 | 1e-10 |
| Y_K_imaginary | 8.326672685e-17 | 1e-10 |
| nested_N128_labels | 0.000000000e+00 | 1e-10 |
| nested_N128_analytic_features | 0.000000000e+00 | 1e-10 |
| source_analytic | 7.200827995e-16 | 1e-10 |

Hermiticity, spectra, projectors, numerical Sx/Sy, complex residuals, and matched
N256[::2,::2] vs historical N128 labels/analytic features passed. FD features are
not required to match across grids. Spectral safety retains the existing >=0.5
gap and mu-distance gates and model-specific analytical bounds. Per-case measured
minima and every normalized denominator are in metrics.json/checks.csv.

Accepted training-only RMS column scaling was reused, without centering, target
scaling, intercept, regularization, feature selection or source constraints.
The fit consumed exactly 196,608 calibration rows via lstsq(rcond=1e-12), followed
by conversion to original units. Raw and scaled ranks are both 3.
Raw singular values: [8.263121812580712, 1.584225708608604, 0.2749894854936589].
Scaled singular values: [443.4050067376353, 443.4050067376344, 443.40500673763165].
Raw condition number: 30.0488645875; scaled condition
number: 1.0000000000000082. Stationarity residual is
7.445728289e-16, denominator 12954.7295232;
the accepted normalized threshold is 1e-10. There was one OLS call and one raw
SVD diagnostic, independently counted by the test harness.

fit_sufficient_stats.json provides global and individual C0/CX/CY row counts,
G=X^T X, v=X^T real(Y_K), t=real(Y_K)^T real(Y_K), column norms, label norms and
complex-label imaginary energy. A reviewer can reconstruct the unique OLS
coefficient from G*beta=v; no normal-equation fit was used locally. The global
complex residual sum of squares is t-2 beta^T v+beta^T G beta+||Im(Y_K)||^2.
The saved-statistics test verified stationarity, summation and this residual
against full-grid evaluation, without a second fit. Near-zero residuals obtained
by subtracting these terms have floating-point cancellation; no clipping is used.

diagnostic_sufficient_stats.json supplies FD and analytical statistics for all
six cases. Tests reconstructed every predictor MSE and signed mean within stated
roundoff tolerances. Full-grid maximum errors are measured scalar records, not
reconstructible from Gram statistics alone. The storage-limited return preserves
four fixed witnesses per case and full-array hashes/shapes/dtypes, rather than
pretending it contains enough pointwise data to independently recover every
discarded intermediate or maximum error. No full N256 array cache is retained.

## 5. Resource accounting

Task numerical/test/control time: 5.281622200 s of 60 s, including
1.011644700 s control and 4.269977500 s science/tests.
Retained project time: 89.903397000 s of 600 s. One initial batch, zero repairs.
One CPU worker and seven numerical thread caps set to 2 before NumPy imports.
The runner enforces a 30 s science command ceiling, remaining aggregate budgets,
project lock and Windows Job Object descendant containment. The single intentional
control timeout is 1 s; measured startup/termination overhead is charged as well.
All STARTED records have terminal pairs; no interrupted or hidden attempts exist.

Measured peak worker memory is 138,121,216 bytes. The 2 GiB target is advisory,
not an enforced memory cap. AI usage/cost is unavailable. These times describe
numerical/control subprocesses, not editing, packaging or AI interaction time.

Baseline retained project: 95,132,339 bytes. Full N256 arrays were
kept in RAM and discarded after sufficient statistics/witnesses were produced.
The final ZIP, incremental artifacts and retained project are checked against
4 MiB, 6 MiB and 100 MiB respectively. Exact final sizes and archive SHA are in
the adjacent Q1_2B_T004_return.validation.json sidecar to avoid self-reference.
No prior evidence was deleted and no cap increased.

## 6. Reproduction and changes

Actual completed commands from the project root:

```powershell
& 'C:\Users\goose\AppData\Local\Programs\Python\Python313\python.exe' -B scripts/run_task.py --task Q1_2B_T004 --phase controls
& 'C:\Users\goose\AppData\Local\Programs\Python\Python313\python.exe' -B scripts/run_task.py --task Q1_2B_T004 --phase science
```

Python 3.13.1, NumPy 2.2.2, Windows-11-10.0.26100-SP0.
No installation/download was required. Reuse completed evidence: the runner
refuses a duplicate successful batch. New task-specific evaluator/tests reuse
accepted physics, QA helpers and OLS; only runner registration changed among
execution infrastructure. Full executed snapshots, config, input hashes and
changes.diff are included. No Git commit exists; the prior untracked project is
preserved. All 1232 immutable prior files were verified unchanged.

## 7. Failure analysis and integrity notes

No implementation failures, repairs, numerical-quality failures or unmet
scientific targets occurred. No old physics/grid computations were repeated.
T003 acceptance was added only after matching its exact return archive hash.
Historical state/ledger and source manifests were verified before authorization.
The original FULL_N128 fit and transfer exposure log remain unchanged.

Plan and code hashes precede all N256 evaluation. Exactly C0,CX,CY entered the
single fit; both coefficient freezes precede source comparison, and all Tmix,
Tani,Tcoupled N256 evaluations follow those freezes. The event log records the
ordering. All transfer cases remain EXPOSED, and N256 outcomes are also exposed
for future development. Hashes/logs support workspace chronology, without a
claim about unrecorded activity outside the supplied project.

## 8. State and proposed next step

State version 19 is READY_FOR_REVIEW. All four result flags are true but do not
constitute online acceptance. Retain the compact statistics, both freezes,
witnesses, metrics, code/plan hashes and old evidence. Remaining task budget is
54.718377800 s and project budget 510.096603000 s; these balances do not
authorize more computation. Before/after state and append-only ledger are included.
Next step: online review of the N256 refinement packet. No N512, new fit,
additional models, neural experiment or later task has been started.
