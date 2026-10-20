# Actual API and data map from the T004 return

These interfaces were inspected in the returned source snapshot. The live checkout may contain newer work; inspect and preserve it before editing.

## Existing code to reuse

- `qgeom.observables.nonlinear_dc.NonlinearDCGreenFunction.evaluate(h,ha,hb,hc,hbc)` accepts batch-matrix inputs directly. Set `temperature=0`, `chemical_potential=0`, `gamma=0.18`, and retain all source-convention defaults. There is no need for a new jet-specific Kubo derivation.
- `qgeom.observables.tensor_projection.project_quadratic_tensor(raw).hall` accepts `(...,d,d,d)` real input-symmetric tensors. Do not manually change its projection convention.
- `qgeom.benchmarks.ulrich_nlhe.run.eigenbasis_diagnostic(matrices,mu,gamma)` is the already-implemented independent scalar-index-sum diagnostic. Reuse it only for the fixed 54 component checks; do not move paper-specific algebra into the learner.
- `qgeom.discovery.tomography.tomograph_coefficients(raw_labels,structure_matrix,spectral_coordinates,group_ids,conditioning_policy)` expects `(groups,measurements)` labels and `(groups,measurements,channels)` structures. For T005 calibration the shapes are `(3,32)` and `(3,32,11)`.
- Its underlying solver `coefficient_tomography` fits a full supplied calibration matrix and two explicitly disjoint subsets. It does NOT implement training-only scaling automatically. Apply the documented calibration scaling outside it, save those scales, and restore physical coefficients explicitly.
- `qgeom.validation.structural_identifiability.structural_rank` supplies RMS-scaled rank diagnostics and original-column maps. The canonical list for this task is fixed algebraically; do not select different QR names after looking at responses.
- `qgeom.validation.freeze`, `provenance`, existing accounted runners, and serialization should be reused.

## Exact T004 input shapes

`local_jets.npz`: H0 `(192,2,2)`; J `(192,2,2,2)` with J[:,axis]; Hessian `(192,2,2,2,2)` with Hessian[:,axis1,axis2].

Each `local_jet_candidates_h*.npz`: raw and hall `(192,19,2,2,2)`; y;xx columns `(192,19)`; first geometric derivatives `(192,2,2,2)`.

Use the full `hall` candidate array for both tensor components, not the y;xx scalar columns for an x;yy prediction. Reshape leading 192 into `(3,64)` only, preserving anchor order.

## Independence boundary

Raw labels may consume H0, J, Hessian, temperature, chemical potential, and Gamma. They must not consume candidate tensors or coefficient fits. Feature arrays are the already-hashed T004 objects. They must not be replaced with response-derived structures.

No new `ulrich_tomography_solver` is needed. A benchmark adapter performs matrix assembly and calls the existing generic functions. Any genuine generic extension needs a source-independent test and a written reason; do not rearchitect the repository during this calibration task.
