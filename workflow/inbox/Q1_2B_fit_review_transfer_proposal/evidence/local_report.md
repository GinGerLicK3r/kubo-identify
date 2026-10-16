# Return - Q1_2B_T002, version 1.0

Status: **READY_FOR_REVIEW**. matches_source=true.
Stage 1 remains accepted; stage 2 is not yet scientifically accepted.
State versions: 13 before -> 14 authorized -> 15 returned.
Ticket SHA-256: `f149a5374c11837fef9ba5d35333d8cf7d08ebb3baf7f049395bf692da411237`.
Plan SHA-256: `9563aa3f6d5ee04c4a447b0569ed5a0841bc548de4f475e094cd7c77c03daccf`.
Fit-freeze SHA-256: `1c0a0ba0a4f07bb5892c70d42520bb15c8e09055520c16a8153b82df24ff9fd8`.
Executed-source digest: `3ec8b6b933d93d43eb7236bc97e1c3ef93890bef340209d72727e9b24e12a8e4`; component hashes are in provenance.json.

## 1. What actually ran

One shared fit/test batch performed exactly six unique numpy.linalg.lstsq calls
and three unscaled SVD-only diagnostics. Eight tests and all 415 checks
passed. There were zero Hamiltonian/eigensolver/projector/q-evaluation calls,
old-suite reruns, synthetic fits, regularization searches, repairs or neural runs.
All nine existing T001 files and 189 fields passed shape/dtype/hash verification.

Order: FULL_N128 (predeclared primary), FULL_N64, FULL_N32, DROP_PHI1_N128,
DROP_PHI2_N128, DROP_PHI3_N128. The full fits used 49,152, 12,288 and 3,072
pointwise rows respectively; every N128 ablation used the same 49,152 rows.
All C0/CX/CY points were retained in case order and C-order momentum flattening.

The science attempt science-01 / 08ff214236a24ab0a839969fbec69358 ran
2026-10-15T17:12:00.327997+00:00 through 2026-10-15T17:12:01.923063+00:00 UTC. The charged control
probe verified the registered task before this batch. Actual logs and call-audit
records are included. No dependency was installed and no plot was generated.

## 2. Scientific result

The primary numerical-feature predictor is

    Y_hat = 1.0020463772245827 Phi1
            -1.0036633666786445 Phi2
            -1.0077150395439753 Phi3.

The largest absolute coefficient difference from (1,-1,-1) is
0.0077150395439753439 (0.771504% of unit source magnitude),
below the predeclared 0.05 target. The worst individual primary calibration
relative L2 error is 0.670574%, below 2%.
Both descriptive pilot targets pass. They were not solver acceptance tests and
were evaluated only after all six results were frozen.

This estimates three coefficients in the supplied basis for one shared geometry
and three scalar-tilt controls. It is not unrestricted symbolic discovery or
new-Hamiltonian generalization. The observable remains the symmetric first-q
coefficient of the reduced static interband paramagnetic kernel; it is not a
completed physical symmetric conductivity or a nonzero first-q Hall response.

## 3. Evidence tables

Coefficients retain full precision in FIT_FREEZE.json and coefficients.json/CSV.
Errors below are percentages of full-grid relative L2 against the original
complex Y_K. evaluations.csv stores all label norms, absolute RMS/max errors and
MSE values for 57 records: 18 own-grid case + 6 pooled, 6 cross-resolution,
9 fixed-fit analytic-feature and 18 unfitted-source records.

| Fit | A | B | C | C0 error % | CX error % | CY error % | Pooled error % |
|---|---:|---:|---:|---:|---:|---:|---:|
| FULL_N128 | 1.00204637722 | -1.00366336668 | -1.00771503954 | 0.670574 | 0.669525 | 0.638530 | 0.658984 |
| FULL_N64 | 1.00823592812 | -1.01464160237 | -1.03061787343 | 2.647299 | 2.643164 | 2.520890 | 2.601578 |
| FULL_N32 | 1.03370464259 | -1.05839327019 | -1.11879990532 | 10.067181 | 10.051552 | 9.587953 | 9.893858 |
| DROP_PHI1_N128 | 0 | -1.00366336668 | -1.00771503954 | 0.670574 | 5.785281 | 0.638530 | 3.328016 |
| DROP_PHI2_N128 | 1.00204637722 | 0 | -1.00771503954 | 0.670574 | 0.669525 | 31.492694 | 18.812363 |
| DROP_PHI3_N128 | 1.00204637722 | -1.00366336668 | 0 | 100.000000 | 99.834757 | 94.913739 | 98.162558 |

Signed coefficient errors (fitted minus source; no snapping or extrapolation):

| Fit | dA | dB | dC |
|---|---:|---:|---:|
| FULL_N128 | +0.00204637722458 | -0.00366336667864 | -0.00771503954398 |
| FULL_N64 | +0.00823592811773 | -0.0146416023739 | -0.0306178734253 |
| FULL_N32 | +0.0337046425907 | -0.0583932701934 | -0.118799905321 |
| DROP_PHI1_N128 | -1 | -0.00366336667865 | -0.00771503954397 |
| DROP_PHI2_N128 | +0.00204637722458 | +1 | -0.00771503954397 |
| DROP_PHI3_N128 | +0.00204637722458 | -0.00366336667865 | +1 |

Fixed primary coefficients applied to coarser numeric features (calibration only):

| Grid | C0 error % | CX error % | CY error % |
|---|---:|---:|---:|
| 32 | 14.104349 | 14.082861 | 13.508823 |
| 64 | 3.455878 | 3.450532 | 3.304028 |

Post-freeze diagnostics; every fitted analytic prediction uses its same-grid full fit:

| Grid | Case | Source on FD error % | Source on analytic error % | Fixed fitted on analytic error % |
|---|---|---:|---:|---:|
| 32 | C0 | 14.5930875 | 6.67929817e-14 | 11.8799905 |
| 32 | CX | 14.5708723 | 6.38792906e-14 | 11.8619413 |
| 32 | CY | 13.9817701 | 6.58207409e-14 | 11.4246583 |
| 64 | C0 | 3.97841902 | 6.79283981e-14 | 3.06178734 |
| 64 | CX | 3.97228183 | 6.99077146e-14 | 3.05709431 |
| 64 | CY | 3.80875036 | 6.78220398e-14 | 2.94239589 |
| 128 | C0 | 1.01773422 | 6.64519622e-14 | 0.771503954 |
| 128 | CX | 1.0161592 | 7.2131371e-14 | 0.77031886 |
| 128 | CY | 0.974132579 | 7.33769812e-14 | 0.741292082 |

Ablation loss increases are on the same N128 calibration data:

| Omitted feature | Pooled MSE | Increase from full |
|---|---:|---:|
| (Sx/Delta)*gxy_FD | 4.00723098445e-07 | 3.8501138588e-07 |
| (Sy/Delta)*gxx_FD | 1.280443347e-05 | 1.27887217574e-05 |
| Dx(gxy_FD) | 0.00034863052716 | 0.000348614815448 |

The full pooled MSE is 1.57117125645e-08. All ablations
increase it beyond rounding tolerance 3.61804260304e-14.
Dropping Phi1 principally affects CX; dropping Phi2 affects CY; dropping Phi3
removes the C0 derivative signal (100% relative error). This supports usefulness
within the supplied library and controls, not unrestricted physical uniqueness.

## 4. Independent verification and numerical limitations

The fitting function receives only scaled numeric design, real labels and
retained-column indices. Column RMS values are computed once per grid with no
centering or label scaling. N128 ablations reuse the full N128 scales. The solver
uses rcond=1e-12 and SVD-based lstsq; no normal-equation inversion, source-vector
initialization, sign constraint, intercept, feature addition or analytic-feature
fit is present. Real labels are extracted only after checking each complex
imaginary residual. Error reports keep the original complex labels.

All full/reduced solves have rank 3/2. The scaled condition numbers are within
rounding of 1 for these controls. The raw three-column condition numbers and
RMS scales are:

| Grid | Raw condition | RMS Phi1 | RMS Phi2 | RMS Phi3 |
|---|---:|---:|---:|---:|
| 128 | 29.9216966332 | 0.000619225687891 | 0.0035630793681 | 0.0185282831806 |
| 64 | 29.4283542886 | 0.000615413196216 | 0.0035244584514 | 0.0181105975721 |
| 32 | 27.6703226836 | 0.000600076077798 | 0.00337777002969 | 0.0166042987074 |

Exactly one raw full-library SVD was performed per grid. Reduced models have
their scaled singular values from their own allowed least-squares call; no
additional raw ablation SVD was performed. Singular values, rank convention and
conditioning fingerprints are in metrics.json.

Maximum restoration residual: 1.445752913e-16.
Maximum stationarity residual: 5.534173461e-16.
Both are <=1e-10 using the ticket's denominators. Tests reconstructed all 17
saved prediction vectors in original units, all 57 complex-label error records,
exact excluded-column zeros, nesting inequalities and freeze/event ordering.
Eigensolvers/inversions were guarded to fail, and physics imports were blocked.

Coefficients approach the source values with grid refinement in these measured
results; no monotonicity was required or extrapolation performed. The numerical
fit partly compensates for finite-difference feature error. For example, the
N128 C0 fit error on FD features is 0.670574%, while the same frozen coefficient
on analytic features gives 0.771504%. The unfitted source combination on analytic
features remains at numerical precision. These diagnostics cannot replace the
primary numeric-feature result or establish independent formula discovery.

## 5. Resource accounting

Science/test subprocess: 1.591344100 s.
Control subprocess: 1.004051600 s, including startup and
termination overhead around a 1.0-second intentional timeout. Task total:
2.595395700/30 s; remaining 27.404604300 s. Project total:
81.581286000/600 s; remaining 518.418714000 s. The prior project usage
78.985890300 s is preserved. No repair was used.

The 15-second per-command cap, remaining budgets, project lock, one-worker
Windows Job Object and two-thread environment caps were enforced by the runner.
Science PeakWorkingSetSize was 59437056 bytes. The 2 GiB
memory target remains advisory. AI usage/cost: unavailable. Administrative file
inspection, editing and packaging are separate from numerical subprocess time.
The control marker retains its legacy CP2_CAPS_OK text, but explicitly checks
the new QGEOM_TASK_ID and all seven thread caps.

Prediction storage is 2290826 compressed bytes, written once
at its final packet path. No T001 NPZ was duplicated. The return, new-task and
retained-project caps are 5/8/100 MiB. resource_accounting.json records pre-seal
actual totals and the final sibling Q1_2B_T002_return.validation.json records
archive bytes/hash/CRC and final storage gates. No older evidence was deleted.

## 6. Reproduction, files and provenance

Actual successful commands from the existing project root:

```powershell
& 'C:\Users\goose\AppData\Local\Programs\Python\Python313\python.exe' -B scripts/run_task.py --task Q1_2B_T002 --phase controls
& 'C:\Users\goose\AppData\Local\Programs\Python\Python313\python.exe' -B scripts/run_task.py --task Q1_2B_T002 --phase science
```

These document a completed batch; the runner refuses duplicate successful fits.
Do not reset its state or ledger. Python 3.13.1, NumPy
2.2.2, standard-library unittest, Windows-11-10.0.26100-SP0. No installs occurred.

New scientific code: src/qgeom/q1_fit.py and q1_fit_evaluate.py; tests/test_q1_fit.py;
configs/Q1_2B_T002.json. run_task.py adds the ticket registration and decisive
rank/linear-algebra/input stop names. prepare_q1_fit.py and package_q1_fit.py are
administrative. All small code/tests, the actual diff, frozen plan and original
review/input manifest are included. Pre-existing untracked work was preserved;
no commit is claimed.

FIT_FREEZE.json contains all six unrounded original/scaled coefficient vectors,
supports, scales, ranks and input/code hashes, with FULL_N128 fixed as primary.
fit_events.jsonl places the freeze after all fits and before source/geometry
diagnostics. Its bytes remain unchanged after those comparisons.

predictions.npz holds 17 float64 vectors with no rounded tables, duplicated
coordinates or raw eigenpairs. prediction_index.json maps each vector to its
fit, grid and feature field, and each evaluations.csv row supplies start/stop
slices. Case order is C0,CX,CY, with N*N contiguous C-order momentum rows per case.
Reconstruction uses the immutable T001 paths/hashes in incoming_review/INPUTS.json.
The T001 final delivery sidecar is included as a historical administrative copy.

## 7. Failure analysis and integrity notes

There were no failed scientific gates, test failures, implementation repairs,
missing inputs, rank failures or new physics runs. A recovery failure would have
been reported separately from linear-algebra correctness; both pilot targets
happened to pass. Coarse-grid errors and all ablation failures to predict well
are retained. They did not trigger retuning or a primary-model change.

All 949 prior files outside the five permitted administrative paths
retain their hashes, including T001 source/data and CP1-CP4 evidence. The old
ledger is an exact prefix of the new ledger and every completed command has
STARTED/terminal records. The only source stage acceptance added is the matching
supplied stage-1 review; the local executor does not accept stage 2.

## 8. State and proposed next step

Returned live state 15 marks Q1_2B_T002 READY_FOR_REVIEW and preserves stage-1
acceptance, earlier absorption checkpoints, cumulative budgets and exposed-test
history. Before/authorization/after state and ledger records are included.
Keep the fit freeze, prediction arrays, original T001 inputs and event log.

Next action: online review. If separately authorized after acceptance, a future
ticket could evaluate these frozen coefficients on new geometry/scalar-dispersion
cases. No such ticket, model, test case or stage-3 code was created here. Stop.
