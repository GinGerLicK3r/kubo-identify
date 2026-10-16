# Return - Q1_2B_T003, version 1.0

Status: **READY_FOR_REVIEW**. numerical_quality=true;
frozen_prediction_success=true.
Stages 1 and 2 retain scoped acceptance. Stage 3 is not scientifically accepted.
State versions: 15 before -> 16 authorized -> 17 returned.
Ticket SHA-256: `5e0808188faf3e4f81d566a6fb629a327ee9a2ec7b7ce22875af99b69a98a8a0`.
Source PDF SHA-256: `a73c7222c0b8c1c33162d97ba730330aefc56e3f1730c34b470434f653831dbb`.
Evaluation-plan SHA-256: `832cb2ac95fa1cda7808cf8da8108ff02764f0c7a92d4a328246b2d345528435`.
Original fit-freeze SHA-256: `1c0a0ba0a4f07bb5892c70d42520bb15c8e09055520c16a8153b82df24ff9fd8`.
Executed-source digest: `937a48952b9186459b67603b25d89629d28d55160c292e1971ec107bdc087aae`; component hashes in provenance.json.

## 1. What actually ran

One control probe and one shared science/test batch completed exactly six base
case/grid evaluations and twelve shifted evaluations: 18 batched eigh calls,
110,592 two-by-two matrix samples, and 61,440 base momentum points. Order was
Tmix N64,N128; Tani N64,N128; Tcoupled N64,N128. Each N64 block evaluated actual
shifts +.01,-.01,+.005,-.005; N128 used no shifted solve. Three phase-gauge checks
reused the N128 eigenvectors. Eight tests and all 630 checks passed.
Zero fits, SVDs, repairs, old-suite reruns, additional cases or neural runs occurred.
No missing dependencies or incomplete requested coverage remain.

Science attempt science-01 / 1b008d8c16694186b74be717a2a020c3 ran
2026-10-15T18:41:53.810289+00:00 through 2026-10-15T18:41:55.836208+00:00 UTC. The actual child
commands, caps, parent execution records and logs are included. All arrays were
written directly into arrays/; no duplicate working base-array files were made.

## 2. Scientific result

The fixed original-unit FULL_N128 predictor remains

    Y_hat = 1.0020463772245827 Phi1
            -1.0036633666786445 Phi2
            -1.0077150395439753 Phi3,

where Phi1=(Sx/gap)gxy_FD, Phi2=(Sy/gap)gxx_FD, Phi3=Dx(gxy_FD).
The unrounded coefficients were loaded from the original T002 FIT_FREEZE.json,
not inferred from prose or refitted. N128 was primary before outcomes were accessed.

**Measured:** the old-geometry combined-tilt control Tmix has N128 R=0.649142%.
The two prescribed new geometries have R=0.481475% (Tani) and 0.538411% (Tcoupled).
Each is below the predeclared 2% target, conditional on all numerical-quality
gates passing. These are full-grid relative L2 errors, not a percentage bound
at every momentum. N64 is diagnostic; its Tmix and Tcoupled errors exceed 2%.
All those outcomes are retained without selecting a different grid or predictor.

**Source-defined:** Y_K is the coefficient of i*qx in the symmetric xy/yx part
of the reduced static two-band interband paramagnetic kernel, with occupied
momentum anchored at k and midpoint currents. e=hbar=a_lattice=1, mu=0, T=0.
The source removes a full derivative before Eq. (12) and omits the symmetric
diamagnetic term. This result neither restores them nor establishes a complete
symmetric conductivity, a nonzero linear-q Hall law, or a newly discovered basis.

**Scope:** Tmix shares the calibration geometry; only Tani and Tcoupled change
geometry. These two advisor-selected geometries are a small deterministic
transfer check, not a random population, new topology test or broad OOD claim.

## 3. Evidence table

All four fixed predictors are reported at both resolutions. Only primary FD at
N128 has the predictive 2% criterion. Source FD at N128 has the separate 2%
numerical-quality gate and must improve on N64. Source analytic has a 1e-10
relative L2 quality gate at both grids. Every applicable gate passed.

| case / role | N | primary FD R | primary analytic R | source FD R (QA) | source analytic R (QA) |
| --- | --- | --- | --- | --- | --- |
| Tmix / old geometry, combined scalar terms | 64 | 3.354123% | 0.751201% | 3.864642% | 6.444e-16 |
| Tmix / old geometry, combined scalar terms | 128 | 0.649142% | 0.751201% | 0.988497% | 6.573e-16 |
| Tani / new anisotropic geometry | 64 | 1.776734% | 0.765486% | 2.291781% | 6.748e-16 |
| Tani / new anisotropic geometry | 128 | 0.481475% | 0.765486% | 0.579945% | 6.510e-16 |
| Tcoupled / second new geometry, mixed scalar dispersion | 64 | 2.671613% | 0.766790% | 3.199340% | 6.777e-16 |
| Tcoupled / second new geometry, mixed scalar dispersion | 128 | 0.538411% | 0.766790% | 0.814553% | 6.780e-16 |

Primary N128 absolute errors and label norms (source units):

| case N128 | MSE | absolute RMS | max abs error | label L2 | label RMS | mean residual (real, imaginary) |
| --- | --- | --- | --- | --- | --- | --- |
| Tmix | 1.574299447e-08 | 1.254710902e-04 | 1.182855259e-03 | 2.474080463e+00 | 1.932875362e-02 | [-1.4206534319863808e-06, -1.79980542618702e-20] |
| Tani | 1.489547881e-09 | 3.859466130e-05 | 2.045511791e-04 | 1.026038148e+00 | 8.015923034e-03 | [5.866858623601396e-07, -1.0088398148273295e-20] |
| Tcoupled | 4.007102371e-09 | 6.330167747e-05 | 3.999231581e-04 | 1.504913939e+00 | 1.175714015e-02 | [9.522920828186534e-07, 1.39149356619436e-20] |

The mean residual above equals the BZ integral with measure dkx*dky/(2*pi)^2.
Complex signs are preserved. Integrated errors are absolute diagnostics only;
no relative integral error is formed near zero. evaluations.csv and metrics.json
retain all 24 predictor records, including MSE, RMS, maximum error, label L2/RMS
and signed complex mean residuals at every case/grid.

External-q verification uses all N64 points and has no relation to grid spacing:

| case N64 | R(dq=.01) | R(dq=.005) | fine <5e-4 / decreases |
| --- | --- | --- | --- |
| Tmix | 1.465502488e-04 | 3.664093213e-05 | PASS / PASS |
| Tani | 7.718653077e-05 | 1.929754685e-05 | PASS / PASS |
| Tcoupled | 1.171429610e-04 | 2.928782053e-05 | PASS / PASS |

Separate finite-difference geometry errors (relative L2 vs normalized-d analytic
diagnostics; no separate acceptance thresholds were added):

| case | N | gxx relative L2 | gxy relative L2 | Dx(gxy) relative L2 |
| --- | --- | --- | --- | --- |
| Tmix | 64 | 1.328572964e-02 | 7.996521645e-03 | 3.978419020e-02 |
| Tmix | 128 | 3.354901642e-03 | 1.997288508e-03 | 1.017734221e-02 |
| Tani | 64 | 7.783011394e-03 | 5.790468776e-03 | 2.311092517e-02 |
| Tani | 128 | 1.955530125e-03 | 1.447681647e-03 | 5.848445626e-03 |
| Tcoupled | 64 | 1.062600417e-02 | 6.555075623e-03 | 3.221357460e-02 |
| Tcoupled | 128 | 2.677025276e-03 | 1.638855956e-03 | 8.201745136e-03 |

Analytic safety bounds are derived from the model, not fitted or measured.
Observed base-grid values are listed separately; gap and mu-distance gates are
both >=0.5, with analytic bounds checked to 1e-12 rounding tolerance.

| case | N | observed min gap | analytic gap bound | observed mu distance | analytic mu bound |
| --- | --- | --- | --- | --- | --- |
| Tmix | 64 | 2 | 2 | 0.984795840907 | 0.65 |
| Tmix | 128 | 2 | 2 | 0.984795840907 | 0.65 |
| Tani | 64 | 2.8 | 2.8 | 1.38127638779 | 1.05 |
| Tani | 128 | 2.8 | 2.8 | 1.37975661456 | 1.05 |
| Tcoupled | 64 | 2.6 | 2.6 | 1.28761385379 | 0.9 |
| Tcoupled | 128 | 2.6 | 2.6 | 1.28570563473 | 0.9 |

All shifted spectra also passed the same safety checks; their measured minima
are in exposure_events.jsonl and check details. No unsafe parameters or zero
label/necessary-feature norms were encountered.

## 4. Independent verification

The new model constructs H, Jx, Jy, Hxx and Hxy directly from parameters.
Accepted q1_kernel.py computes the matrix derivative and numerical spectral
sums. Accepted q1_geometry.py constructs periodic centered projector differences.
The new normalized-d diagnostic uses only tx,ty,tz,m, independent of scalar tilt.
Its geometry and the source vector do not enter the Kubo-label path. All accepted
scientific modules, fit modules and old tests remain byte-identical.

| check family | max normalized residual | threshold | status |
| --- | --- | --- | --- |
| eigenpair | 1.747837300e-15 | 1e-10 | PASS |
| orthonormal | 1.332267630e-15 | 1e-10 | PASS |
| completeness | 1.443298008e-15 | 1e-10 | PASS |
| Sx_formula | 1.222668745e-15 | 1e-10 | PASS |
| Sy_formula | 1.110309757e-15 | 1e-10 | PASS |
| Y_K_imaginary | 5.551115123e-17 | 1e-10 | PASS |
| q0_curvature | 4.996003611e-16 | 1e-10 | PASS |
| q1_antisymmetric_zero | 0.000000000e+00 | 1e-10 | PASS |
| gauge_ | 5.301314943e-15 | 1e-10 | PASS |
| nested_ | 0.000000000e+00 | 1e-10 | PASS |

The largest analytic-source relative L2 residual across six blocks is
6.780117497e-16.
Actual finite-q amplitude products were also checked against independent trace
contractions, conjugacy, even KA and odd KS. Direct q1 antisymmetry is an algebraic
control of the chosen kernel; these parity checks do not validate physical
completeness of the representation. Gauge seed 2031 uses PCG64 independent band
phases at N128 in case-table order, with no extra diagonalization. Nested checks
compare N128[::2,::2] against N64, for labels and analytic features.

checks.csv and metrics.json include every gate and its absolute/relative error
and denominator. Scalar metrics document discarded intermediates. Six compressed
base arrays retain complex128 Y_K, float64 Phi_FD/Phi_diag/gap/Sx/Sy and both
complex128 Y_dq arrays for N64. Sx/Sy real storage follows their imaginary checks.
Exact grid indexing is in configuration and array_manifest.json. Predictions
are reconstructed by summing the three column products with original coefficients;
the saved-data test reproduced all 24 error dictionaries exactly, without solves.
Three small witness files contain four fixed N64 points each and their matrices,
eigenpairs and Y_K. Tcoupled Hxy at (pi/2,0) and (0,pi/2) is -0.1 I as required.

## 5. Resource accounting

Task numerical/test/control time: 3.040488800 s of 60 s, including
1.017396300 s control and 2.023092500 s science/tests.
Retained cumulative project time: 84.621774800 s of 600 s. No failures or repairs
were hidden. One initial batch, zero repair cycles, one CPU worker, seven numerical
thread environment caps set to 2 before NumPy import. The control's intentional
timeout was configured at 1 s and its measured overhead is charged. The runner
enforces 30 s science command and task/project remaining time, project locking,
paired ledger events, descendant containment and duplicate-success refusal.

Measured peak worker memory: 78,761,984 bytes; the 2 GiB target is advisory, not an
enforced memory cap. AI usage/cost is unavailable. Numerical subprocess time is
separate from editing, artifact packaging, and AI interaction duration.

Initial retained project size was 85,215,711 bytes. Final archive must
be <=6 MiB, incremental task artifacts (including ZIP and handoff copies) <=12 MiB,
and retained project <=100 MiB. All are checked after sealing; exact final sizes
are in the adjacent Q1_2B_T003_return.validation.json sidecar. No old evidence is
deleted and no array precision is reduced to meet those caps.

## 6. Reproduction and changes

Actual completed commands, from the project root:

```powershell
& 'C:\Users\goose\AppData\Local\Programs\Python\Python313\python.exe' -B scripts/run_task.py --task Q1_2B_T003 --phase controls
& 'C:\Users\goose\AppData\Local\Programs\Python\Python313\python.exe' -B scripts/run_task.py --task Q1_2B_T003 --phase science
```

Python 3.13.1, NumPy 2.2.2, Windows-11-10.0.26100-SP0.
No dependencies were installed. Reuse completed evidence; do not rerun this batch.
The runner, test call guards, executed snapshots and changes.diff are supplied.
This pre-existing project has untracked files and no commits, so provenance uses
hashes and exact snapshots. Configuration, primary freeze and pre-outcome plan
are included. Small review/source context is retained; original manuscript and
old pointwise caches are referenced by hash without duplicating them in this ZIP.
All 1093 immutable prior files were verified unchanged. Only AGENTS.md,
README.md, task registration, state and appended ledger entries changed among
existing files. New code is confined to this ticket's model, diagnostic,
evaluator, test, config, preparation and packaging scripts.

## 7. Failure analysis and integrity notes

No numerical-quality failures, exceptions, rejected cases, repairs, coefficient
changes or prior-suite reruns occurred. Prior local records contained no matching
T003 case outcomes. The advisor's review matches the original T002 archive,
freeze, state/ledger and protected-code hashes; only its scoped stage-2 acceptance
was added. The plan was frozen before case evaluation, and every case/grid's
first evaluation and each eigensolve were logged before computing outcomes.
All Tmix, Tani and Tcoupled outcomes are now EXPOSED for future development.
Historical CP4 exposure records remain intact. Hashes and event records document
local chronology; they do not claim evidence about activity outside this workspace.

The finite-grid coefficient offsets remain. Source predictions are diagnostics,
not replacements for the frozen primary. N64 failures of the hypothetical 2%
predictive target are visible, although the specified predictive target is N128.
Refinement suggests finite-difference error dominates the geometry mismatch;
no continuum extrapolation or unrestricted generalization is established.

## 8. State and proposed next step

Retain all six base files, twelve witnesses in three files, exposure log, frozen
plan/coefficients, source snapshots, metrics and archive. Task time remaining is
56.959511200 s; project time remaining is 515.378225200 s. Remaining budget is
not authorization for more work. The before/after state and append-only ledger
are included; all command starts are reconciled. Stage 3 remains READY_FOR_REVIEW.
The next step is online review of this packet. Any later experiment or retuning
requires a separately authorized ticket with an exposure-aware evaluation plan.
Stop here; no new task, fit or automatic continuation has been started.
