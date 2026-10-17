# MITS_DC_T003R2 return — version 1.0

Status: **FAILED — frozen global-Hamiltonian response test.** The generic spectral-dependency selector is implemented and its train/validation and reserved spectral-coefficient gates passed. The frozen functions fail transfer to M7/M8: nine of ten blocks exceed the strict 1% limit, and equal-block RMS relative L2 is **57.707548783%** against <0.5%. No retuning or post-exposure refit occurred. Stop for review.

## Selected raw-coordinate dependencies

Every coefficient received the same four candidate classes. No output was preassigned to a coordinate.

| Coefficient | Selected class | lambda_s | Validation relative L2 | Retained design condition |
|---|---|---:|---:|---:|
| C_plus | XI_PLUS | 1e-08 | 0.138417555% | 3182.18305 |
| C_minus | XI_MINUS | 1e-07 | 0.028427487% | 21.2178439 |
| C_g | FULL_2D | 1e-06 | 0.918710140% | 3460.86125 |

All three selected classes pass the unchanged <1% validation threshold. The C_g selection reuses the existing T003R FULL_2D result at lambda=1e-6; the earlier lambda=1e-7 candidate is ineligible under the new <=1e4 condition limit. There are 66 coefficient/candidate records: three constants, 42 univariate path results, and 21 reused full-2D path results. All 12 excluded candidates remain in `dependency_candidates.csv` with reasons. The seven exact nonconstant smoothness values are unchanged.

Per class, selection minimizes validation relative L2 among eligible candidates. Across acceptable classes, the hierarchy is fewest raw coordinates, smallest validation relative L2, fewest parameters, then larger lambda for exact ties. Constants have one parameter and no smoothness parameter; finite constants are always numerically eligible. No empirical invariance statistic enters selection.

## Data reuse and generic implementation

All 178 T003R train/validation coefficient rows and 1,424 raw matrix labels were reused after provenance checks. No train/validation label or tomography inversion was regenerated. All 94 files in the T003R return were verified, as was its archive SHA-256 `b560c825ffc0ed2b04e4d4a40f24966e8e759c0089bee8032736f38edd6705e2`. The prior failed return and STOP remain unchanged. The copied spectral split is byte-identical, with 142 train, 36 validation, and 19 spectral-final points.

The existing full-2D coefficient tensors and path diagnostics were also reused: their data order, training RMS, asinh warp, fixed knots/domains, cubic 18x18 basis, second-difference penalty, solver and source hashes match this task. The new condition/selection rules were applied to those saved results without refitting. New univariate models use the unchanged generic `SmoothCoefficientTableModel`, cubic 18-function bases, asinh(xi/0.18), and their respective fixed domains. All fits retain training-only RMS scaling and physical-unit restoration, no centering, intercept, extra ridge, or source-derived coordinates. The numerical condition is that of the retained singular subspace of the augmented design, including the penalty for positive lambda. Normal-equation/KKT residuals and parameter counts are recorded.

`spectral_dependencies.py` extends the generic coefficient-table layer with subset enumeration, selection, invariance diagnostics and serialization. `DependencyCoefficientModel.coefficient(name, **raw_coordinates)` sends only the frozen dependency tuple to its spline. Unused declared coordinates do not affect prediction or domain validation; missing required and unknown coordinates are rejected. Coefficient names and dependency sets come from configuration, not Mitscherling-specific conditionals. `mits_dc_dependencies_run.py` handles reuse, freezes, exposure and the unchanged raw Kubo/geometry backends.

## Empirical invariance (exposed rows only)

| Coefficient | Fixed coordinate | Repeated groups | Max within-group range | RMS within-group std | Normalized dispersion |
|---|---|---:|---:|---:|---:|
| C_plus | xi_plus | 21 | 3.10862446895e-15 | 6.40171182654e-16 | 3.61231899899e-16 |
| C_minus | xi_plus | 21 | 3.90996563002 | 0.765344352969 | 0.49625794183 |
| C_g | xi_plus | 21 | 0.352124750503 | 0.0723573243712 | 0.302051082849 |
| C_plus | xi_minus | 21 | 3.90995196233 | 0.842379935098 | 0.475333024411 |
| C_minus | xi_minus | 21 | 3.5527136788e-15 | 6.76039432009e-16 | 4.38351620187e-16 |
| C_g | xi_minus | 21 | 0.34936964033 | 0.0779864893582 | 0.325549676732 |

Dispersion uses population standard deviations within exact-equal-coordinate groups with at least two rows, then an unweighted RMS over such groups. Normalization uses the global RMS over the 178 exposed coefficient values. These finite-table diagnostics support the selected dependency structure but are not a proof of exact independence.

## Reserved spectral coefficient test

The dependency freeze was written before any of the 19 reserved coefficient targets were measured. The unchanged eight-jet raw Kubo/projector pipeline then generated 152 new local labels. Every reserved tomography rank, condition, reconstruction and independent-subset check passed. No refitting occurred.

| Coefficient | Spectral-final relative L2 | Absolute RMS | Gate (<2%) |
|---|---:|---:|---|
| C_plus | 0.047764728% | 0.000910032561265 | PASS |
| C_minus | 0.016962181% | 0.000389224603032 | PASS |
| C_g | 0.369767774% | 0.00102464949834 | PASS |

All reference norms are outside the preexisting near-zero branch. Both `DEPENDENCY_SELECTION_FREEZE.json` and `COEFFICIENT_FUNCTION_FREEZE.json` are valid records of the gates actually passed; their continued existence does **not** mean global transfer passed. The dependency freeze includes chosen classes/lambdas, knots, domains, warp, scales, coefficient arrays, data/split hashes and source hashes. `events.jsonl` records the ordering and immutable exposure.

`coefficient_surface_samples.csv` contains 81x81 samples of the frozen coefficient functions and the gap>1 physical-domain mask, generated only after the coefficient-function freeze. Outside that mask, the rectangular spline values have no physical validation claim. These functions passed the finite spectral test but failed the subsequent global test.

## Frozen M7/M8 response test

Both global Hamiltonians were unchanged from their reserved specifications. Settings: N=64, T=0.15, Gamma=0.18, mu=-1.5,-0.8,0,0.8,1.7, GL160 on [-4,4], e=hbar=k_B=1. Raw energies and the accepted spectral-projector metric backend supply the same three structures. Predictions use the frozen coefficients in the fixed order C_plus, C_minus, C_g. The matrix-resolvent labels remain independent of this decomposition. Errors are relative L2 over each block's 4,096 pointwise Yxx samples, not integrated-response errors.

| Model | mu | Relative L2 | Absolute RMS | Gate (<1%) |
|---|---:|---:|---:|---|
| M7 | -1.5 | 9.672149348% | 0.00786646544065 | FAIL |
| M7 | -0.8 | 111.455413350% | 0.00251158399869 | FAIL |
| M7 | 0.0 | 113.199229674% | 0.000586012161478 | FAIL |
| M7 | 0.8 | 40.042710819% | 0.000986298624728 | FAIL |
| M7 | 1.7 | 1.153826518% | 0.00210617488166 | FAIL |
| M8 | -1.5 | 7.819376195% | 0.0108195224851 | FAIL |
| M8 | -0.8 | 58.533961033% | 0.00263781536985 | FAIL |
| M8 | 0.0 | 51.098140765% | 0.000249538140729 | FAIL |
| M8 | 0.8 | 16.379531482% | 0.000420677024583 | FAIL |
| M8 | 1.7 | 0.510239439% | 0.00111077052965 | PASS |

Equal-block RMS relative L2: 57.707548783%; worst block: 113.199229674%. One block passes and nine fail. As specified in the configuration before execution, all ten frozen blocks were retained and the global acceptance check ran at the end of M8. The M7 stage's process pass means its five evaluations completed, not that its response accuracy passed. The failed final acceptance test and traceback are preserved. M7/M8 are permanently exposed and cannot be used as fresh tests after retuning.

## Tests, reproduction and budget

Twelve preflight tests passed, covering first/second-coordinate selection, a genuine interaction requiring both coordinates, constant selection, unused-coordinate invariance, frozen serialization, stability exclusion, reserved-data gates, unchanged T003R tomography integrity and source boundaries, and diagnostic grouping. Synthetic functions are unrelated to Mitscherling. Later stages check saved evidence without repeating those fixtures. Across five test processes: 19 passing executions, 40 intentional skips, one scientific acceptance failure, no test errors. Recorded numerical checks: 41 pass, 1 fail. No repair cycle was consumed.

Actually executed commands from the canonical repository:

```powershell
& 'C:/Users/goose/AppData/Local/Programs/Python/Python313/python.exe' -B scripts/run_task.py --task MITS_DC_T003R2 --phase controls
& 'C:/Users/goose/AppData/Local/Programs/Python/Python313/python.exe' -B scripts/run_task.py --task MITS_DC_T003R2 --phase preflight
& 'C:/Users/goose/AppData/Local/Programs/Python/Python313/python.exe' -B scripts/run_task.py --task MITS_DC_T003R2 --phase selection
& 'C:/Users/goose/AppData/Local/Programs/Python/Python313/python.exe' -B scripts/run_task.py --task MITS_DC_T003R2 --phase spectral_test
& 'C:/Users/goose/AppData/Local/Programs/Python/Python313/python.exe' -B scripts/run_task.py --task MITS_DC_T003R2 --phase test_m7
& 'C:/Users/goose/AppData/Local/Programs/Python/Python313/python.exe' -B scripts/run_task.py --task MITS_DC_T003R2 --phase test_m8
```

The final command returned exit code 1 with `Required check failed: final_response_acceptance`. Exact argv, thread environment, timeout, stdout/stderr, elapsed time and exit status are under `logs/`. These commands document the executed reproduction path; guards deliberately refuse replay in the current stopped workspace. A separately authorized clean reconstruction would require the saved config, reused evidence and executed-source snapshot. All measured data and fitted parameters needed for reviewing this return are included; regeneration is unnecessary.

Task use: **37.770196900/65 s**. Prior project use: 462.595409300 s. Cumulative use: **500.365606200/600 s**; remaining project allowance 99.634393800 s. All commands stayed below 30 s, using two numerical threads, one worker and no GPU. Remaining allowance is not authorization for another fit. All failed and control subprocess time is included in the append-only ledger. AI interaction usage is unavailable and not invented.

Versions/configuration, source/parent/data/split/state/ledger hashes, Git before/after status, task-local code diff, both freezes, raw datasets and saved test output are included. Git base is `f2ce675afe1b07170bcbbd4a4144618d31c70abf`; the preexisting dirty repository was preserved. No dependency installs, source-formula lookup, neural training, symbolic regression, push, merge or next task occurred.

## Interpretation and remaining uncertainties

The data support numerical identification of the sampled coefficients and automatic selection of their raw-variable dependencies. Small aggregate errors on the fixed 36-point validation and 19-point spectral test do not establish accurate coefficient interpolation over all spectra visited by full Hamiltonians. The global failure is decisive for this ticket. Absolute block errors are included because relative errors can be sensitive to small response norms; this does not excuse or change the thresholds. The source of the transfer error has not been isolated by an additional calculation, and no new diagnostic experiment was run after failure.

This is not a symbolic identity, analytical proof, source-blind discovery, or accepted general formula. The supplied online review is external guidance, not a substitute for the local measurements. Historical source exposure prevents a source-blind claim, although no published final formula or T001/T002 fitted constants entered this learner. Preserve the passed intermediate gates and failed final test together. Return for review and stop; no symbolic distillation or further task is authorized.
