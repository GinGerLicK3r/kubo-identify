# Q1_2B_T005 — Online scientific review

Review date: 2026-10-15.
Decision: **ACCEPT CHECKPOINT** — feature identification on H1–H6 within the fixed 12-column symmetry-compatible library.

## Accepted measured result

The primary support was selected using the predeclared validation rule before comparison with the manuscript source expression. The minimum-cardinality validation-acceptable support is exactly

- `Mx_m1 = (Sx/Delta) g_xy`,
- `My_m1 = (Sy/Delta) g_xx`,
- `Dx_0 = partial_x g_xy`.

The unpenalized original-unit refit is

`Y_hat = 1.0006995085712065 Mx_m1 - 1.000450142878902 My_m1 - 1.0014363221717797 Dx_0`.

Validation errors are 0.108976% on H5 and 0.079907% on H6, below the fixed 1% per-Hamiltonian criterion. H1–H4 training and H5–H6 validation are now exposed.

Post-freeze comparison shows that the selected support matches the supplied manuscript's first-q symmetric two-band source support, with source coefficients `(1,-1,-1)`. This supports feature identification only within the prescribed 12-column library; it is not unrestricted tensor discovery or a novelty claim.

## Independent audit points

The selected coefficients and H1–H6 relative errors were independently reconstructed from the returned sufficient statistics. The pooled design is rank 12 with scaled condition number about 199.4. Correlations within energy-weight families are high (maximum Pearson magnitude about 0.9755), so full rank is not a claim of basis-independent uniqueness.

The report records exactly six N=256 eigensolves (H1–H6), 31 fixed LASSO problems, seven distinct nonempty support refits, no repairs, and zero H7/H8 evaluations. The reserved manifest and call audit show H7/H8 did not enter solver, geometry, feature, source-diagnostic, cache, or fitting paths in T005.

The numerical geometry checks all pass their predeclared 0.75% relative-L2 gate; the largest listed derivative-feature discrepancy is approximately 0.218% for `Dx(gxy)` on H2. The analytical source expression agrees with the independent Kubo labels to floating-point precision, while the selected numerical-feature model retains sub-0.15% errors on the exposed H1–H6 cases.

## Resource state

T005 charged 5.1703462 s of numerical/test/control subprocess time, bringing the retained project total to 95.0737432 s. AI usage remains unavailable. This balance does not authorize further work by itself.

## Boundary

H7 and H8 remain untouched final-test Hamiltonians. Their numerical outcomes may be used once for the frozen T005 selected model. No fitting, support reselection, coefficient adjustment, library change, neural training, q^2 calculation, or post-test tuning is permitted in the next test task.
