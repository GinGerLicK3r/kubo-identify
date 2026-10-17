# MITS_DC_T003R return — ticket version 1.0

Status: **FAILED: coefficient validation.** Implementation and bounded verification are complete. The fixed spline path misses the required C_plus accuracy. No settings were changed, no failed check was discarded, and no repair or further experiment was run.

## Measured result

| Coefficient | Selected lambda_s | Validation relative L2 | Absolute RMS | Gate (<1%) |
|---|---:|---:|---:|---|
| C_plus | 1e-06 | 1.072816570% | 0.0163822352839 | FAIL |
| C_minus | 1e-05 | 0.612539354% | 0.0107264266021 | PASS |
| C_g | 1e-07 | 0.917560404% | 0.00214017486785 | PASS |

The failure is 1.072816570% for C_plus against the unchanged strict 1% threshold. C_minus and C_g pass validation, but all three must pass. No coefficient-function freeze or spectral-selection lock was written. The 19 spectral-final coefficient targets, M4 diagnostic predictions, and all M7/M8 features and responses remain uncomputed. M7/M8 remain reserved. M4 caches were verified as reusable, then left unused because the gate did not open.

## Coefficient tomography

The frozen 197-point manifest has 142 training, 36 validation, and 19 reserved spectral-final points. Membership uses 32-bit FNV-1a on the little-endian signed integer hundredths of the two raw energies; exact integer filtering enforces the strict gap >1 condition. The split was saved before any coefficients were measured.

At each of the 178 train/validation points, eight fixed Hermitian jets supply 1,424 independent raw matrix-resolvent labels in total. The three structures are a squared, b squared, and the metric computed using the existing generic spectral projector derivative. Off-diagonal jet entries are scaled by the local gap solely to condition the measurement design; no gap or inverse-gap feature enters the spline. Two disjoint four-jet subsets provide independent inversions. Their ranks and coefficients are saved.

All local matrices have rank 3. Maximum condition number is 1.9814470858 (target <10, required <=30). Maximum reconstruction relative L2 is 8.35963081859e-16; maximum independent-subset coefficient relative discrepancy is 1.74471798614e-15. The thresholds remain 1e-10 and 1e-8. The near-zero norm branch was fixed at 1e-12 before execution. All measured points passed.

Raw labels use the unchanged matrix backend, T=0.15, Gamma=0.18, GL160 on [-4,4], and e=hbar=k_B=1. Maximum inverse residual is 4.57756679852e-16; label imaginary magnitude 1.48164076713e-17; minimum label 3.29938333151e-06. No decomposed response or source coefficients were used.

## Generic implementation and fitting

`tomography.py` contains physics-independent overdetermined inversion and subset diagnostics. `coefficient_table.py` accepts only named raw spectral coordinates and measured coefficient tables. `mits_dc_tomography_run.py` supplies the benchmark jets, raw labels, fixed split, and exposure gates. The earlier sparse, neural, spectral-backend and failed T003 source/results remain unchanged.

Each output uses a cubic 18x18 tensor B-spline in asinh(xi/0.18), with uniformly spaced clamped knots on the ticket's fixed warped domains. The shared C-order second-difference roughness is retained. The objective is mean squared coefficient residual/2 plus lambda_s times squared second differences/2. Training RMS normalization is undone in physical predictions and introduces no intercept or extra ridge. epsilon_C is 1e-8 times max(training RMS,1e-30); every validation reference is outside the near-zero branch.

All seven prescribed lambda values were solved using augmented-design SVD least squares. Lambda zero uses the minimum Euclidean norm solution. SVD cutoff is machine epsilon times the larger design dimension. Selection minimizes validation relative L2 independently for each output, with larger lambda preferred only for exact ties. There was no final-test input to fitting or selection.

Maximum normalized KKT residual over all 21 coefficient/path results is 6.79227381839e-15, below 1e-10. The lambda-zero data design has 142 rows, 324 coefficients and measured rank 141; positive-penalty augmented designs have rank 324. Solver convergence therefore does not establish the required interpolation accuracy. `coefficient_fit_path.csv` preserves the entire path and train/validation errors.

`coefficient_surface_samples.csv` samples the validation-selected **unaccepted candidate** on the predeclared 81x81 raw-coordinate grid without computing any new labels. Rows include the gap>1 physical-domain mask. Values outside that mask are unsupported spline continuations within its rectangular basis domain, with no physical claim. These are not frozen or validated coefficient functions. Model parameters and all seven candidate tensors are included.

## Tests, commands and accounting

The control probe verified the two-thread, one-worker timeout enforcement. Eight preflight tests passed: generic inversion and rank/zero failures; spectral/interband metric and phase agreement; basis partition/domain rejection and shared roughness; synthetic spline recovery, constant output scaling and serialization; information boundaries; frozen split and exposure gate. Subsequent stages checked saved evidence without repeating these fixtures. Across three test processes there are 11 passing test executions, 12 intentional skips, one scientific acceptance failure, and no test errors. The saved failure is the required validation gate, not a hidden exception. There are 897 passing and 1 failing recorded numerical checks.

Actually executed commands, from the canonical repository (exact subprocess argv, environment, output and exit status are under `logs/`):

```powershell
& 'C:/Users/goose/AppData/Local/Programs/Python/Python313/python.exe' -B scripts/run_task.py --task MITS_DC_T003R --phase controls
& 'C:/Users/goose/AppData/Local/Programs/Python/Python313/python.exe' -B scripts/run_task.py --task MITS_DC_T003R --phase preflight
& 'C:/Users/goose/AppData/Local/Programs/Python/Python313/python.exe' -B scripts/run_task.py --task MITS_DC_T003R --phase tomography
& 'C:/Users/goose/AppData/Local/Programs/Python/Python313/python.exe' -B scripts/run_task.py --task MITS_DC_T003R --phase fit
```

The last command returned exit code 1 with `Required check failed: coefficient_validation`. No later scientific command was executed. These are the reproduction commands for the recorded run, not permission to rerun in the live repository: existing-result and STOP guards deliberately refuse repetition. A separately authorized clean reconstruction needs the supplied config, split, executed sources and matching parent evidence listed in `prepared_plan.json`. Saved data and all candidate models are included for review without regeneration.

Task use: 5.764222300/95 seconds. Prior cumulative use: 456.831187000 seconds. New cumulative use: 462.595409300/600 seconds; project remainder: 137.404590700 seconds. Task remainder 89.235777700 seconds is not permission to retune. Every command stayed below 30 seconds. Repair cycles: 0. No dependencies installed; no GPU, neural training, symbolic regression, source-formula lookup, push, or merge.

Python, NumPy, SciPy, Matplotlib and platform versions are in `versions.json`; configuration, incoming/archive, split, executed-source, state and ledger hashes are recorded. Git base: `f2ce675afe1b07170bcbbd4a4144618d31c70abf`. The repository was already dirty; `git_status_before.txt`, `git_status_after.txt`, before snapshots and the task-local code diff distinguish these changes from prior work. All 147 files in the T003 parent return were checked before execution, and protected prior sources and returns plus the ledger byte prefix were checked again at packaging.

## Limits and remaining uncertainty

The evidence supports stable local coefficient identification for the sampled fixed-broadening points. It does not establish an accepted global coefficient function, symbolic identity, source-blind discovery, continuum accuracy, or transfer to M7/M8. The unexecuted spectral-final/global orchestration remains gated code; its real-data acceptance path was not exercised. The supplied online review is preserved as external guidance and is not counted as local computation or new checkpoint acceptance. Historical source exposure prevents a source-blind claim even though no source final formula was used here.

The C_plus miss is near the threshold but remains a failure. Changing knots, sampling, split, smoothness path or thresholds would require a separately authorized task; no such change was made. Return for review and stop.
