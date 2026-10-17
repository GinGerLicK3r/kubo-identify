# MITS_DC_T003R3 return — ticket version 1.0

Status: **READY_FOR_REVIEW. All prescribed numerical gates passed.** The continuous-domain coefficient learner transferred to all ten fresh M9/M10 blocks. Equal-block RMS relative L2 is **0.205864215%** (<0.5%); worst block is **0.384592218%** (<1%). This is local numerical completion, not scientific checkpoint acceptance or an analytical identity.

## Continuous model selection

The dependencies C_plus(xi_plus), C_minus(xi_minus), C_g(xi_plus,xi_minus) were copied from the T003R2 dependency freeze made before M7/M8 exposure. They were not reselected. The new raw domains are xi_plus in [-1.5,8.0], xi_minus in [-8.2,1.0], with strict gap >1 for the surface. Public inputs remain raw band energies; the only coordinate warp is asinh(xi/0.18).

| Coefficient | Selected target transform | lambda_s | Validation relative L2 | Stabilized pointwise q95 | Retained condition |
|---|---|---:|---:|---:|---:|
| C_plus | LOG_POSITIVE | 1e-05 | 0.018889216% | 0.597793165% | 4.49952238 |
| C_minus | LOG_POSITIVE | 1e-05 | 0.006967820% | 0.419155903% | 4.49952238 |
| C_g | LOG_POSITIVE | 1e-07 | 0.073400796% | 0.312348702% | 10206.7718 |

Every selected model passes the fixed validation requirements relative L2 <0.5% and pointwise q95 <2%. All three selected LOG_POSITIVE. Selection followed the frozen hierarchy: among eligible passing candidates, minimize q95, then relative L2, then prefer larger lambda, then IDENTITY only for an exact tie. There are 48 candidate records, 44 numerically eligible and 24 passing validation; all rejected candidates and sign violations remain in `transform_smoothness_candidates.csv`.

The stabilized pointwise error is abs(prediction-target)/max(abs(target),1e-6*training_RMS), with NumPy linear quantiles. No threshold was changed after data evaluation. IDENTITY fits physical values. LOG_POSITIVE is permitted only for strictly positive finite training values and fits log(C)-mean_train(log(C)); its geometric-mean scale uses training data only. Physical predictions are exp(log_scale+predicted_log_coefficient), without clipping. Both use the existing generic training-RMS-normalized spline solve and physical/transformed-unit restoration. The functions contain no supplied Fermi, Lorentzian, inverse-gap, spectral-integral or paper coefficient features.

Univariate cubic bases have 24 functions; the surface has 20x20. Both transformations use the exact eight-value smoothness path [0,1e-10,1e-9,1e-8,1e-7,1e-6,1e-5,1e-4], the shared second-difference penalty and deterministic augmented-design SVD. The retained-condition eligibility bound is 1e5. No extra ridge or fit intercept was added. Maximum recorded normalized KKT residual is 4.23725732619e-10. Full candidate parameter arrays are retained.

## Frozen continuous sampling and tomography

All **826** raw spectral points were saved and hashed before the first new coefficient measurement. Each univariate line has 49 equally spaced warped-coordinate training nodes including both endpoints, 48 interval-midpoint validation nodes, and 48 alternating 1/4- and 3/4-interval final nodes. C_plus is measured with xi_minus=-2.6; C_minus with xi_plus=2.2. The surface has 320 scrambled-Sobol train, 96 validation and 96 final points, plus 24 train boundary anchors (six per edge).

Sobol seed is 20261017. The predeclared fixed draw is 4096 rows, filtered by the strict gap rule; the first 512 accepted rows are assigned in stream order to the 320/96/96 splits. The 24 warped-spaced edge anchors include all admissible rectangle corners once and approach the excluded gap boundary with fixed margin 1e-6. Exact point sets, retained stream indices, rejection counts and boundary kinds are in `CONTINUOUS_POINT_MANIFEST.json`; all splits are disjoint. These are fresh continuous points, not a resplit of the old coarse table.

Training plus validation measured 634 points (442 train and 192 validation); the gated continuous-final stage measured 192 more. The existing eight-jet pipeline produced **6,608 new raw local Kubo labels**. Exact-coordinate lookup found zero reusable old tomography pairs; no old calculation was repeated. Each local measurement saves all three inverted coefficients, but each learner uses only its designated coefficient and prescribed point subset.

Every local matrix has rank 3. Maximum condition number: 1.9814470858; maximum raw-label reconstruction relative L2: 1.02475075417e-15; maximum independent-subset discrepancy: 1.89136918638e-15. The unchanged gates are condition <=30, reconstruction <=1e-10, subset discrepancy <=1e-8. All pass. Raw labels use the unchanged full matrix-resolvent backend; geometry uses the unchanged generic spectral projector derivative. Numerical QA and every tomography check are saved.

## Coverage and continuous spectral-final test

Each frozen function stores its raw dependency domains, measured train minima/maxima, exact training coordinates, warp, basis knots and nearest-support diagnostics. Univariate predictions outside actual train min/max are prohibited. The surface rejects coordinates outside the fixed rectangle, outside measured coordinate extrema, or with gap <=1. Nearest distances are measured in warped coordinates normalized by fixed-domain widths; they are diagnostics, not an invented additional threshold or a continuum error certificate.

Before any final response/feature evaluation, spectrum-only checks covered every point of M9/M10 at all five chemical potentials. They construct only the specified Hamiltonian and eigenvalues, with no current vertices, eigenvectors, geometry or Kubo response. All 30 model/condition/coefficient coverage checks passed. The spectrum caches and their hashes are retained and matched against the later full eigensystems.

The selection freeze precedes all 48+48+96 continuous-final targets. No fitting or selection follows that exposure.

| Coefficient | Final relative L2 | Final pointwise q95 | Final pointwise maximum | Sign violations |
|---|---:|---:|---:|---:|
| C_plus | 0.015291482% | 0.666188337% | 0.996572769% | 0 |
| C_minus | 0.006309489% | 0.488853596% | 0.722805924% | 0 |
| C_g | 0.073587937% | 0.292427607% | 1.249203454% | 0 |

Every coefficient passes relative L2 <1% and q95 <3%. `CONTINUOUS_COEFFICIENT_FREEZE.json` was written only after those checks passed. The full selection and coefficient freezes, exact model parameters and event chronology are included. `frozen_coefficient_samples.csv` samples each univariate function on 201 warped-spaced nodes and the surface on the valid part of an 81x81 warped grid, after freeze and without new labels.

## Fresh M9/M10 response test

The ticket's M9/M10 Hamiltonian parameters were frozen before evaluation and never changed. Fixed settings are N=64, T=0.15, Gamma=0.18, mu=-1.5,-0.8,0,0.8,1.7, GL160 on [-4,4], and e=hbar=k_B=1. Predictions use the frozen coefficient functions times the accepted velocity squares and projector metric. Independent full matrix Kubo labels are generated for every block. The error norm is over each block's 4,096 pointwise Yxx samples, not an integrated-response error.

| Model | mu | Relative L2 | Absolute RMS | Gate (<1%) |
|---|---:|---:|---:|---|
| M9 | -1.5 | 0.021999683% | 7.38997719732e-05 | PASS |
| M9 | -0.8 | 0.126302560% | 1.4808667016e-05 | PASS |
| M9 | 0.0 | 0.236903256% | 1.37129532374e-06 | PASS |
| M9 | 0.8 | 0.138478874% | 6.1712988581e-07 | PASS |
| M9 | 1.7 | 0.318555898% | 2.24947137878e-05 | PASS |
| M10 | -1.5 | 0.136924586% | 5.90861159828e-06 | PASS |
| M10 | -0.8 | 0.168443091% | 7.73784003752e-07 | PASS |
| M10 | 0.0 | 0.384592218% | 2.89169204456e-06 | PASS |
| M10 | 0.8 | 0.185353993% | 5.67380672528e-05 | PASS |
| M10 | 1.7 | 0.034616758% | 0.000211584875601 | PASS |

All ten pass. Equal-block RMS is 0.205864215% and worst block is 0.384592218%. M9/M10 are now permanently exposed and cannot serve as fresh tests after retuning. The optional M7/M8 diagnostic evaluation was omitted; neither model entered fitting, selection, stopping or acceptance. Their prior failed results remain unchanged.

## Implementation, tests and reproduction

New generic modules are `continuous_sampling.py` and `continuous_coefficients.py`: dependency-specific line/Sobol/boundary sampling, IDENTITY/LOG_POSITIVE target handling, continuous error metrics, training-support guards, and serializable frozen functions. They work with arbitrary coefficient names and raw coordinates; the domain's linear admissibility constraint is supplied as configuration, not as a learned energy feature. Benchmark orchestration is `mits_dc_continuous_run.py`. Existing spline, dependency, tomography, raw Kubo and geometry code remains unchanged.

Eleven preflight tests passed, including multi-decade positive targets, rejection of log fitting for sign-changing targets, between-node tail metrics, serialization, measured-support rejection, surface gap/domain rejection, immutable disjoint splits, final gates, information boundaries and old tomography integrity. Later stages verify saved evidence without repeating those fixtures. Across six test processes there are 26 passing executions, 40 intentional skips, no failures and no errors. All 850 recorded numerical checks passed. The one-second control probe verified thread caps and enforced timeout.

Actually executed commands from the canonical repository:

```powershell
& 'C:/Users/goose/AppData/Local/Programs/Python/Python313/python.exe' -B scripts/run_task.py --task MITS_DC_T003R3 --phase controls
& 'C:/Users/goose/AppData/Local/Programs/Python/Python313/python.exe' -B scripts/run_task.py --task MITS_DC_T003R3 --phase preflight
& 'C:/Users/goose/AppData/Local/Programs/Python/Python313/python.exe' -B scripts/run_task.py --task MITS_DC_T003R3 --phase tomography
& 'C:/Users/goose/AppData/Local/Programs/Python/Python313/python.exe' -B scripts/run_task.py --task MITS_DC_T003R3 --phase fit
& 'C:/Users/goose/AppData/Local/Programs/Python/Python313/python.exe' -B scripts/run_task.py --task MITS_DC_T003R3 --phase spectral_test
& 'C:/Users/goose/AppData/Local/Programs/Python/Python313/python.exe' -B scripts/run_task.py --task MITS_DC_T003R3 --phase test_m9
& 'C:/Users/goose/AppData/Local/Programs/Python/Python313/python.exe' -B scripts/run_task.py --task MITS_DC_T003R3 --phase test_m10
```

Exact subprocess argv, environment, timeouts, elapsed time and saved stdout/stderr are under `logs/`. These are the executed reproduction commands, not authorization to replay completed work: existing-result guards refuse duplicate stages. A separately authorized clean reconstruction needs the saved configuration, point manifest, executed-source snapshot and listed parent evidence. All numerical datasets and fitted candidate parameters are included for review without regeneration.

Task use: **48.009614600/75 s**. Prior cumulative use: 500.365606200 s. New cumulative use: **548.375220800/600 s**, leaving **51.624779200 s**. Each command stayed below 30 s; two numerical threads, one worker, no GPU, no repairs. Standard-library formatting, provenance checks and packaging are outside numerical subprocess accounting; AI usage is unavailable and not invented. No dependencies installed, no neural training, symbolic regression, source-formula lookup, Git push or merge occurred.

The T003R2 archive and all 130 manifested files were verified before work. Earlier failed packets and their STOP records were preserved, as were the ledger byte prefix and unrelated dirty repository changes. Versions, complete configuration, parent/source/data/freeze/state/ledger hashes, before/after Git status and task-local source diff are included. Base Git commit: `f2ce675afe1b07170bcbbd4a4144618d31c70abf`.

## Remaining uncertainties and scientific status

The results support numerical functional recovery for this fixed two-band longitudinal DC benchmark over the prescribed domain at T=0.15 and Gamma=0.18. They do not prove an exact analytical identity, symbolic energy function, continuum-wide uniform error bound, arbitrary-Hamiltonian generality, or transfer to other temperature/broadening settings. Nearest-support distances describe sample coverage, not error certification. No new quadrature/grid extrapolation was performed; those settings were fixed by the ticket.

The supplied online review contains source-aware post-failure diagnosis and is preserved as external guidance. None of its exact coefficient values or source formula was used as a learner target or feature; historical exposure means this is not source-blind discovery. Prior negative findings and all rejected new candidates remain available. READY_FOR_REVIEW records local numerical completion only; scientific acceptance remains pending. Stop here with no symbolic distillation or next task.
