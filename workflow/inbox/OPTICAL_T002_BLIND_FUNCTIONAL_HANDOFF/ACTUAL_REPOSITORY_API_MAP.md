# Accepted T001 repository API map — inspect/reuse, do not reimplement

This map is based on `OPTICAL_T001_return.zip` actually supplied and reviewed. It is **not** a claim that the local checkout is unchanged: inspect git status and re-check module signatures.

| Responsibility | Actual existing code / callable | T002 handling |
|---|---|---|
| Raw microscopic tensor | `qgeom.observables.optical.optical_tensor` | **Reuse unchanged** |
| Optical absorptive projections | `hermitian_absorptive`, `absorptive_target` | Reuse |
| Thin filled-band observable | `qgeom.benchmarks.optical_tensor.observable.OpticalTensorObservable` | Adapt only spectral-point construction if needed |
| Local Hermitian jets | `qgeom.benchmarks.optical_tensor.models.local_model` | Reuse frozen 16-jet bank |
| Six structural channels | `qgeom.benchmarks.optical_tensor.structures.grammar` | Reuse all six, same order |
| Geometry backend | `band_state`, `qgeom.geometry.projectors` | Reuse spectral-projector derivatives |
| Dataset orchestration | `qgeom.discovery.pipeline.build_discovery_dataset` | Reuse; not a new optical pipeline |
| Tomography | `qgeom.discovery.tomography.tomograph_coefficients` | Reuse with `(points,16,6)` and `(points,16)` |
| Smooth functions | `qgeom.discovery.smooth_coeff.fit_coefficient_function`, `ContinuousCoefficientFunction` | Reuse; add generic signed-log transform if needed |
| Coefficient table splines | `qgeom.discovery.coefficient_table.SmoothCoefficientTableModel` | Reuse spline, no duplicate fitter |
| Continuous validation | `qgeom.validation.metrics.continuous_metrics` | Reuse |
| Support/domain guards | `qgeom.validation.coverage.CoverageGuard` | Extend generically for invertible chart if required |
| Freeze/identity | `qgeom.validation.freeze.freeze_record`, `qgeom.validation.provenance.*` | Reuse append-only records |
| Prior accepted calibration | `qgeom.benchmarks.optical_tensor.calibration` | Keep immutable; do not rerun |

The T001 optical kernel explicitly uses **both** ordered interband pairs, `+i` normalization, retarded `omega+i eta`, filled lower band, and **no contact/intraband terms**. The T002 task must not alter this.

### Actual tomo API shape

```python
result = tomograph_coefficients(
    raw_labels=labels,                # (N_spectra, 16)
    structure_matrix=structures,      # (N_spectra, 16, 6)
    spectral_coordinates={
        'Delta': gap_array,           # shape (N_spectra,)
        'omega': omega_array,
    },
    group_ids=spectral_ids,           # one unique ID per spectral point
    conditioning_policy={
        'subsets': [list(range(8)), list(range(8,16))],
        'max_condition': 100,
        'max_residual': 1e-10,
        'max_subset_discrepancy': 1e-8,
        'near_zero_norm': 1e-12,
    },
)
```

Use separate calls for `real_absorptive_xx` and `imag_absorptive_xy`. Validate the actual current dictionary keys if the repository has changed, and reuse its existing `conditioning_policy` helper if present.

### Generic implementation boundary

Benchmark-specific only:

```text
qgeom/benchmarks/optical_tensor/functional_learning.py
qgeom/benchmarks/optical_tensor/final_models.py
configs/OPTICAL_T002.json
```

Generic extension only when unavoidable:

```text
qgeom/discovery/smooth_coeff.py         # LOG_FIXED_SIGN transform
qgeom/discovery/coordinate_charts.py    # invertible source-side chart and serialization
qgeom/validation/coverage.py            # raw physical bounds + chart-domain guard
```

Do **not** invent new APIs elsewhere if these can be extended compatibly. Existing Mitscherling continuous-coefficient models must still load and predict without migration errors.

### Documentation

Record method and limitations in an optical benchmark-specific README. Public package README may link to it without presenting the learned curves as exact formulas.
