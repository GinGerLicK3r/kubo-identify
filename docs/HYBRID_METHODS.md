# Combining analytic geometry with coefficient-function discovery

The hybrid implementation uses Phu's analytic projector/energy derivatives and
candidate grammars with our independent microscopic labels, coefficient
tomography and existing smooth learner. The two approaches now share one array
representation. No whole branch was merged and no historical result was changed.

```mermaid
flowchart LR
    H[Hamiltonian and analytic derivatives] --> Y[Independent microscopic labels]
    H --> J[Projector and energy jets]
    J --> G[Geometric channels and candidate grammar]
    G --> A[Prescribed energy factors: LASSO and OLS]
    G --> T[Matched-spectrum coefficient tomography]
    Y --> A
    Y --> T
    T --> B[Raw spectral inputs: smooth coefficient functions]
    A --> V[Frozen prediction checks]
    B --> V
```

## Reusable implementation

| Layer | Implementation | Contract |
|---|---|---|
| Analytic derivatives | [projector_jets.py](../src/qgeom/geometry/projector_jets.py) | Differentiate projector identities using supplied Hamiltonian derivatives; isolated bands, including multiband Hamiltonians. |
| Geometric forms | [hermitian_forms.py](../src/qgeom/geometry/hermitian_forms.py) | Metric, Berry curvature and higher projector-trace forms, with StructuralChannel adapters. |
| Prescribed candidate grammars | [interband](../src/qgeom/geometry/library_generator.py), [intraband](../src/qgeom/geometry/intraband_library.py) | Retain the colleague's two-band, two-dimensional study scope and derivative/energy-degree rules. |
| Common representation | [hybrid.py](../src/qgeom/discovery/hybrid.py) | Separate each supplied candidate into a pure geometry channel and an explicit energy factor, without dividing by geometry. |
| Existing learners | [tomography](../src/qgeom/discovery/tomography.py), [sparse baseline](../src/qgeom/discovery/sparse_baseline.py), [smooth coefficients](../src/qgeom/discovery/coefficient_table.py) | Estimate constants in prescribed products or learn coefficient functions from raw spectral coordinates. |
| Physical integration pilot | [hybrid_comparison.py](../src/qgeom/benchmarks/q1_two_band/hybrid_comparison.py) | Independent Q1 labels and geometry of periodic isospectral two-band models. |

The four imported modules retain their submitted mathematical implementations.
Headers identify Phu's contribution, source commit
`82601666d111b70e87805df7a5553cbe5b177708`, original paths and hashes. Their original
`[M]`/`[H]` convention references belong to that commit's `docs/notes/CONVENTIONS.md`.
In code, for example, `g_ab=Tr[(d_a P)(d_b P)]/2`,
`Omega_ab=i Tr[P(d_a P)(d_b P)-P(d_b P)(d_a P)]`, and `T` is the cyclically averaged
imaginary third-order projector form. No normal-frame quantities were added.

The common representation gives

\[
X_\ell=G_{j(\ell)}E_\ell,
\qquad C_j=\sum_{\ell:j(\ell)=j}\beta_\ell E_\ell.
\]

```python
from qgeom.discovery.hybrid import separate_candidate_library

separated = separate_candidate_library(columns, context)
X = separated.reconstruct_features()        # Supplied energy/geometry products
G = separated.geometry_matrix              # Coefficient-free geometry
C = separated.coefficient_table(beta)      # Regroup a fitted constant vector
# Alternatively: use G and independent labels in tomograph_coefficients,
# then fit C from independently supplied raw spectral coordinates.
```

`coefficient_table(beta)` is algebraic regrouping, not free function learning.
Zero geometric values do not cause division or destroy the energy coefficient.
Exactly matching Block tuples are deduplicated; general linear dependencies
still require a rank check. Within a tomography group, all energy quantities
and derivatives on which the coefficients depend must be held fixed. Merely
matching eigenvalues is insufficient at higher momentum order.

## Controlled Q1 result

Both arms used the same independent Kubo labels and analytic geometry, at one
momentum, with independent variation of `(Delta,Sx,Sy)`. TRAIN used 144 spectra,
validation 72 and reserved interpolation 72. Eight previously exposed angular
textures determined the coefficient table; four other previously exposed
textures supplied transfer controls. The test contains 864 independent response
labels. These are not fresh Hamiltonian-family tests.

| Quantity | Prescribed energy dictionary | Raw-coordinate spline hybrid |
|---|---:|---:|
| Learned representation | 3 selected constants from 12 candidates | 448 cubic-spline parameters across 4 coefficient functions |
| Inverse-gap feature supplied | Yes | No |
| Worst test relative response error | 1.1345e-15 | 4.6510e-4 (0.04651%) |
| Worst error on the four geometry-transfer controls | 1.0005e-15 | 3.6724e-4 (0.03672%) |
| Nonconstant coefficient relative errors | approximately 1e-15 | 4.7135e-4 each (0.04714%) |
| Constant coefficient absolute RMS error | 2.22e-16 | 9.42e-16 |
| Zero coefficient absolute RMS error | 0 | 2.80e-16 |

The sparse arm selected `[0,3,7]`, approximately `(1,-1,-1)`, without coefficient
snapping. The spline received all three raw inputs for every output: no
inverse-gap input, known dependency assignment, forced constant/zero channel,
or analytic coefficient teacher. Regularization was selected on validation.
The reference law was evaluated only after the predictors were frozen.

All 14 focused software tests and 128 physical/serialization/domain checks
passed, as did the four frozen outcome gates. Tomography's maximum condition
number was 9.0297 and its maximum reconstruction residual was 2.093e-15.
The independent finite-q diagnostic improved from 9.318e-8 to 2.329e-8 under a
step halving. Consequently the approximately 1e-15 fit agreement is not an
independent finite-q accuracy certificate at that precision.

![Frozen comparison](../workflow/outbox/QGEOM_HYBRID_Q1_PILOT_20261022/comparison.png)

The historical finite-difference results provide context, not a third matched
arm in this pilot. No old NN, DC, optical, nonlinear or colleague experiment was
rerun. This comparison does not establish a causal improvement over our earlier
NN pilot because its data, model and objective are different.

## Which approach can be more general?

There is no single winner across all meanings of generality.

| Goal | Assessment supported by implementation and this pilot |
|---|---|
| Accurate compact identity when the functional family is known | The prescribed dictionary is preferable here: fewer parameters and numerical precision. Its accuracy depends on library completeness. |
| Unknown energy dependence within a sampled domain | The hybrid function path is more flexible: it can learn without including `1/Delta` explicitly. This pilot verifies interpolation, not arbitrary functional recovery. |
| Higher momentum orders | Analytic jets and rule-generated channels are a useful shared foundation. Neither approach removes rapid library growth, geometric identities or correlated features. No new high-order response fit ran here. |
| Broader Hamiltonian classes | The isolated-band jet engine supports more than two bands, with a three-band order-five correctness check. Response formulas and supplied grammars do not automatically inherit that generality. |
| Extrapolation outside the spectral domain | Not established for the learned spline; its domain guard rejects an out-of-box query. A justified analytic dictionary may extrapolate better, but is not guaranteed by a small residual. |
| An interpretable formula after learning | Keep the existing bounded rational/structured-spectral path as a later option. This pilot did not distill the new spline or prove an identity. |

The recommended future architecture is the shared hybrid framework: reliable
analytic geometry, explicit independent labels, rank-aware tomography, then a
choice between supplied functions, flexible coefficient learning and justified
spectral-factor constraints. Use the least restrictive coefficient model that
meets the intended scientific question, and keep the supplied-dictionary fit as
a control. The narrower dictionary method remains valuable inside that framework.

The remaining bottleneck for higher-order free-function discovery is designing
independent geometric probes with **all relevant energy derivatives** fixed, while
keeping the resulting coordinate dimension manageable. This is a design problem
that more samples or a larger neural network alone do not resolve.

## Evidence and reproduction

See the [return report](../workflow/outbox/QGEOM_HYBRID_Q1_PILOT_20261022/report.md),
[metrics](../workflow/outbox/QGEOM_HYBRID_Q1_PILOT_20261022/metrics.json), and
[frozen configuration](../configs/QGEOM_HYBRID_Q1_PILOT_20261022.json).
The return includes actual commands, saved models/data, logs, a source diff and
provenance. The accounted task is closed; reuse its evidence. A new execution
requires a separately authorized budget and must not reset the cumulative ledger.
