# Smooth coefficient discovery — MITS_DC_T003

This is the primary functional-discovery layer for learning unknown spectral
coefficient functions. The existing sparse energy-library LASSO workflow remains
an intact baseline. The implementation uses generic cubic tensor B-splines and
group sparsity over complete structural-channel surfaces, without supplying
candidate energy powers or paper-specific spectral weights.

The bounded T003 benchmark **failed its validation criterion** and stopped
before any M7/M8 response or feature exposure. No model was selected or frozen.
This negative result is preserved in the [report](../workflow/outbox/MITS_DC_T003/report.md)
and [return ZIP](../workflow/outbox/MITS_DC_T003_return.zip).

## Public components

- `qgeom.spline_basis`: shared clamped knots, sparse tensor basis, and
  second-difference roughness. The knot/roughness utilities were extracted
  from NN002; its wrappers retain exactly the previous arrays and behavior.
- `qgeom.smooth_coeff.SmoothCoefficientModel`: raw-coordinate validation,
  training-only scaling, sparse design, physical coefficient evaluation,
  prediction and serialization.
- `qgeom.smooth_coeff.refit` / `fit_groups`: unpenalized-support quadratic
  refits with the prescribed roughness and deterministic group-sparse fitting.
- `qgeom.functional_discovery`: generic validation scoring, smoothness
  selection, group-penalty normalization and post-group support selection.
- `qgeom.mits_dc_smooth_run`: benchmark extraction, caches and exposure gates.

The functional layer requires SciPy (already installed in this execution
environment). It does not import a physics observable or neural framework.

```python
from qgeom.smooth_coeff import SmoothCoefficientModel

model = SmoothCoefficientModel(
    spectral_names=["xi_bar", "gap"],
    structure_names=["vpx2", "vmx2", "gxx", "gyy", "gxy"],
    degree=3,
    n_basis=[16, 10],
    spectral_domain=[[-2.6, 2.6], [1.0, 12.5]],
)
# Supplied mappings contain only raw coordinates and structural channels.
problem = model.prepare(training_spectral, training_structures, training_target)
# Run the declared validation protocol using functional_discovery utilities.
# After a fit is accepted, set_fit installs its coefficient blocks.
# model.coefficient("gxx", xi_bar=..., gap=...) returns physical units.
# model.predict(spectral, structures), model.save(path), and .load(path)
# preserve normalization, knots, all coefficient blocks and active channels.
```

`prepare` uses only training data: y and each structure are divided by their
RMS, without centering or an intercept. A zero structural channel has unit
placeholder scale and zero penalty weight and is excluded from active fits.
Out-of-domain samples raise an error; they are never clipped or extrapolated.
Physical surfaces restore the factor target_RMS / structure_RMS.

The objective is mean squared response error plus second-difference roughness
and a weighted sum of coefficient-block L2 norms. The solver uses deterministic
FISTA, restarts and objective-decreasing active-group Newton steps. It checks
global block KKT residuals, including inactive groups, against 1e-8. Quadratic
refits add no unrequested ridge floor. Sparse sample designs are reduced to
an 800-by-800 sufficient-statistic system for this benchmark.

## Actual bounded result

Only M1-M3 training and M4 validation data were evaluated: 12 cached label
blocks were reused; eight missing mu=-0.8/+0.8 blocks were generated through
the unchanged raw matrix backend. T=.15, Gamma=.18, N64, GL160 and all five
chemical potentials remained fixed. M5/M6 were not reevaluated; M7/M8 remain
reserved. Only their parameter-based minimum-gap bounds were checked.

All seven smoothness fits and all 17 group-path points converged. Validation
selected lambda_s=1e-5. Three nonempty channel supports appeared and were
refitted. None passed the requirement that every M4 block have relative L2
error below 1%. The best refit used vpx2, vmx2, gxx and gyy: RMS relative error
335.784%, worst block 723.748%. These are fractional errors 3.35784 and 7.23748,
not 3.36% and 7.24%. gxy was inactive throughout the group path; no channel
was manually pruned.

The generic synthetic response and coefficient recovery errors were both
below 1.7e-14. Partition of unity, roughness conventions, legacy helper
equivalence, zero-channel sparsity, scaling, deterministic solver behavior,
serialization, information boundaries and reserved-data gates passed. The
benchmark's spectral geometry and raw-label quality checks passed. The final
stage's failed test records the prescribed scientific stop, not a successful
selection. All failed candidate fits and original logs are retained.

No selection freeze or post-freeze coefficient grid was produced. The report
lists unavailable artifacts explicitly rather than creating a fabricated freeze
that could open the reserved-data gate. All candidate spline coefficient
blocks and the training quadratic system are saved for review.

Possible limitations include the fixed basis resolution and joint spectral/
structural coverage. This run did not isolate the cause or establish coefficient
identifiability. No knots, penalties, scales, model sizes or thresholds were
changed after the outcome. Further calculations require a new task.
