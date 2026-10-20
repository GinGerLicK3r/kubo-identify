# Verified data and repository reuse contract

## Why this ticket uses saved arrays

`OPTICAL_T002R` already completed the expensive/meaningful physics-side checks:

- source-independent optical Kubo labels and projector-geometric features;
- six-column full and disjoint-half coefficient tomography;
- 736 exposed TRAIN spectral points and 128 exposed VALIDATION spectral points;
- all 36 fixed spline candidates and full response-error tables;
- numerical integrity and provenance gates.

The next task evaluates **a method on those fixed data**, not another optical response calculation. No labels from the 96 reserved spectral points, the 24 independent-bank spectra or OPT_F1/OPT_F2 should be generated or accessed.

## Exact available arrays

In the T002R return, `train_pooled.npz` contains:

```text
Delta                 (736,) float64
omega                 (736,) float64
coefficients_0        (736,6) float64
coefficients_1        (736,6) float64
structures            (736,16,6) float64
labels_0              (736,16) float64
labels_1              (736,16) float64
```

`validation_new_tomography.npz` has corresponding arrays with 128 spectral rows. These are all exposed. Indices for structures/coefficients are fixed:

```text
0 g_xx
1 g_yy
2 g_xy
3 Omega_xy
4 v_lower_x_sq
5 v_upper_x_sq
```

Target 0: `real_absorptive_xx` (longitudinal).
Target 1: `imag_absorptive_xy` (optical Hall).

Do not infer input paths from an online sandbox ZIP. Discover the original files in the **actual local repository**, verify hashes against the T002R return/manifests and original task config, and stop if provenance fails.

## Existing generic APIs to reuse

```text
qgeom.discovery.smooth_coeff.ContinuousCoefficientFunction
qgeom.discovery.smooth_coeff.rerank_coefficient_candidates
qgeom.discovery.coordinate_charts.AffineMonotoneChart
qgeom.validation.response_gates
qgeom.validation.coverage
qgeom.validation.freeze
qgeom.validation.provenance
```

The optical benchmark adapter is `qgeom.benchmarks.optical_tensor`.

The original diagnostics are serialized in:

```text
candidates_real_absorptive_xx_12x20.json
candidates_imag_absorptive_xy_16x28.json
best_validation_diagnostics.json
validation_selection.json
complete_validation_response_errors.csv
```

The original best Hall **rejected** diagnostic was `16x28 / IDENTITY / lambda=1e-7`, maximum response error `0.02134957533`, equal-spectrum RMS `0.00306149505`. The best longitudinal **partial passing** diagnostic was `12x20 / LOG_FIXED_SIGN / lambda=1e-9`, max error `0.00129664356`. Neither is an accepted complete model.

## Interface expectations

The new generic learner must support:

```python
fit(raw_spectral_coordinates, coefficient_samples, config)
predict(raw_spectral_coordinates)
serialize()
deserialize()
```

Its predictions must be accepted by the **existing** physical grouped-response evaluator. Only optical orchestration knows which source array is Hall, how to read saved NPZ, and which structural column is active. The rational learner itself must not import a benchmark, Kubo observable, quantum metric or Berry curvature.

Prefer adapting the current model protocol if it exists instead of introducing a parallel hierarchy. Source-tree names are examples; preserve the live repository conventions.

## Core change review

For any core file changed, document whether the modification is:

1. a new generic estimator;
2. a necessary extension of the existing estimator interface;
3. a benchmark-only adapter.

The old spline implementations, saved candidates, T002 and T002R STOP artifacts and all benchmark histories must remain intact. Preserve compatibility with Q1, Mitscherling, Xiang and optical calibration tests.
