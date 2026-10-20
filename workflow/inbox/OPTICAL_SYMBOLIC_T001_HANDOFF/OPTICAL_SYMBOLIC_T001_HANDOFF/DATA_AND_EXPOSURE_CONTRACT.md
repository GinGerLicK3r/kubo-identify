# Data, conventions and no-answer boundary

## Immutable source data

Exact NPZ hashes and array shapes are recorded in the main task. The published-answer side stays online. The local symbolic learner sees only numerical tomography arrays and raw variable names.

- TRAIN (736 spectra): existing coefficient-tomography table.
- EXPOSED_DEVELOPMENT (128 spectra): already used in T002R and T003, **not** an untouched test.
- STILL SEALED: T002R 96 spectral-final points, 24 independent-jet checks, and OPT_F1/OPT_F2 periodic Hamiltonians.

The first two are the only datasets accessible before both symbolic candidates pass the predeclared gate and the immutable discovery freeze exists.

## Microscopic observable conventions

```text
2 bands, lower occupied, upper empty
T=0, mu=0, q=0
e=hbar=a=1
eta=0.12 fixed
L target: real_absorptive_xx
H target: imag_absorptive_xy
structures: [g_xx,g_yy,g_xy,Omega_xy,v_lower_x_sq,v_upper_x_sq]
```

These are the **specified absorptive interband optical tensor components**, not a claim to the full physical retarded optical conductivity. Keep all signs, normalizations, channel names and raw-label conventions identical to T001/T002R.

## Authoritative source restrictions

During search/selection, local Codex must not read or import:

- the online review that derives the optical coefficient functions from microscopic algebra;
- external papers' published geometric optical formulas;
- hard-coded denominator/pole functions or special optical energy weights;
- an already simplified coefficient evaluator;
- generated data from the still-sealed 96 spectral and final-Hamiltonian tests.

Historical experiment files and the old known source context may exist in the repository, so this study is *algorithmically answer-restricted*, not historically or psychologically double-blind. Record source-path access and candidate-generation code so the restriction is auditable.

Do not use the failed optical splines' predictions as coefficient targets. Directly use `coefficients_0[:,0]` and `coefficients_1[:,3]`, which were independently tomographed from raw Kubo labels.

## Freeze chronology and immutable evidence

- Prior T002/T002R/T003 STOP records and failed results are preserved exactly.
- New task namespace `OPTICAL_SYMBOLIC_T001` must not modify those records.
- If the first target passes but the second does not, **no holdout opens**.
- Frozen formulas cannot be changed, rounded, pruned, or re-ranked after the first reserved evaluation.
- Reserved data remain reserved even if no candidate can be found.
- Once a reserved set is opened, mark it exposed permanently even if the candidate fails.

## Why independent coefficient search is identifiable here

The two coefficient functions come from different observable tensor targets and multiply different structural channels. They are not two separately identifiable terms multiplying one identical `g_xx` column. If two candidate terms multiply algebraically identical structures, a generic structural solver can identify only their sum unless additional independent microscopic observables distinguish them.
