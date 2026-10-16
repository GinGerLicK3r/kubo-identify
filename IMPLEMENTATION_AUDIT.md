# Objective and completion evidence

Objective: build a reusable package accepting a user Hamiltonian H(k), a Kubo/reference observable with its target limit or derivative rule, and a manually specified energy/spectral/geometric candidate library; independently compute labels and features, perform sparse/linear identification, validate on separate Hamiltonians, and return a readable recovered integrand with coefficients and diagnostics.

The earlier static-network handoff is a separate completed calculation. Its data and finite calculation allowance have not been reused as training data, package specification, or scientific evidence for this objective.

The Git repository includes an unchanged snapshot of the successful 29-test/four-example verification under `evidence/v0.1.0/verification/`. Paths below referring to `artifacts/` describe the original local runs; generated runs and temporary installation environments are not tracked in Git.

## Requirement-by-requirement audit

| Requirement | Authoritative implementation | Verification |
|---|---|---|
| User supplies H(k) | `Hamiltonian` in `core.py`: callable matrix, any finite band count and positive momentum dimension, optional analytic matrix derivative | Editable custom-problem CLI run; analytic versus numerical dH test; two- and three-band examples |
| User supplies Kubo/reference observable | `Reference` in `pipeline.py`: callback receives matrix data and control, with explicit units/conventions | Dense-resolvent response in `demo.py` and independent trace reference in pipeline tests |
| User defines target limit or derivative | `Direct`, `Derivative`, `Limit`, `Component`, and public `TargetResult` custom-rule interface in `targets.py` | Nonpolynomial complex derivative, derivative/factorial convention, positive/negative one-sided limits, divergent-limit rejection, and physical zero-frequency-limit CLI example |
| Manual spectral/geometric candidate library | `Candidate` and `Library` in `features.py`, with energy, gaps, interband geometry, weighted spectral sums, subspace geometry and callable composition | Composition test, custom callback test, explicit example candidate lists; no automatic library generation |
| Independently computed labels/features | Entire reference pass before feature pass; each calls the supplied model independently; reference context has no library/features; spectral context has no labels | Event-order/API-separation test, label invariance under library replacement; resolvent labels versus spectral features; geometry also checked against analytic and finite-difference projector formulas |
| Sparse and linear identification | Scaled STLSQ and least squares in `identify.py`; real/complex coefficients; optional model balancing | Known sparse/dense complex fits, candidate-unit rescaling, zero response and rank-deficiency tests |
| Validation on separate Hamiltonians | Disjoint-ID/object/callback checks; identical-grid matrix hashes; immutable fitted coefficients; validation evaluated after fitting | Distinct two-band and three-band holdouts; changed validation response causes MISMATCH without changing fit; relabeled identical data rejected |
| Human-readable integrand and coefficients | `FitResult.expression`, Markdown coefficient table and CLI output | CLI recovered coefficients 2 and 0.7, all selected/deselected terms recorded; report round-trip test |
| Diagnostics and reproducibility | JSON rank/conditioning/null directions, target refinement, holdout residuals, model-omission sensitivity; NPZ labels/features; checksums; source excerpts and environment | Checksummed saved arrays and reloaded predictor match; wrong library yields MISMATCH; failed target gives TARGET_UNRESOLVED; rank deficiency gives VALIDATED_NONUNIQUE |
| Reusable distribution | `pyproject.toml`, package entry point, editable examples, local build/install verifier | `tools/package.py` builds wheel and source distribution, checks wheel payload against source, installs to an isolated workspace directory, verifies imported path, and runs the installed CLI |

## Verified scientific examples

The derivative example fits the omega-squared Taylor coefficient of a dense-resolvent response. Its recovered coefficients are approximately 2 and 0.7 multiplying the inverse-gap-weighted xx and yy interband metrics. The main pointwise run uses 147 training and 144 validation observations, with maximum held-out residual about 1.82e-12. The held-out Hamiltonians include a coupled three-band system; the formula uses a sum over gaps rather than substituting a single two-band gap.

The integrated example fits quadrature-integrated labels with the same explicit order of operations and recovers the same coefficients. Its maximum held-out residual is about 2.69e-13. This establishes agreement for those quadrature observations, not a unique continuum integrand.

The one-sided limit example instead takes eta -> 0+ on the imaginary-frequency axis and recovers coefficients 2 and 0.7 multiplying positive-gap-weighted metrics; its maximum held-out residual is about 6.91e-13. This exercises a different target and different spectral powers through the user problem interface.

The final numerical/CLI verification record is saved under `artifacts/verification_*` with per-command logs, measured times and source hashes. The final install verification is saved under `artifacts/installation_*` with build/install/import/CLI logs and the wheel checksum. The distributed bundle includes the selected successful records. Tests previously exposed a sandbox temporary-directory permission problem; tests now create and clean temporary data only within their checked workspace test directory. No scientific test failure was hidden or reclassified as success.

## Scope that remains explicit

- This is a generic finite-Hermitian-matrix numerical identification package, not a proof engine. A manual library and reference can be wrong or incomplete.
- Reference and feature paths are separated by the package API. The package cannot inspect arbitrary Python callbacks well enough to certify their scientific independence.
- Validation split checks catch direct reuse; the user remains responsible for choosing physically informative and distinct validation models.
- Built-in geometry requires gaps for the requested band/subspace. Internal subspace degeneracy is supported through trace geometry; arbitrary crossings and non-Hermitian models need different definitions.
- Numerical convergence estimates are sensitivity checks. Mesh refinement, Hilbert-space truncation, external solver error and asymptotic assumptions remain part of the user's scientific specification.
- A successful result does not imply unique coefficients when the library is deficient, or a unique local integrand from integrated observations. Those cases are reported explicitly.
- STLSQ is a deterministic sparse heuristic, not guaranteed global sparsity optimization. Options are never chosen using the held-out validation labels.

These limitations describe the mathematical scope and evidence; they do not remove any requested package capability.
