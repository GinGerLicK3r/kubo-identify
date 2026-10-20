# Source-blind geometric grammar for quadratic Hall tensor

This file fixes a **broad test grammar**, not the paper's answer. Its purpose is to expose linear dependencies and tensor-symmetry restrictions *before* assigning any spectral coefficient function.

All tensors have indices `a;b,c` in 2D, with `b,c` symmetric. Lower-band quantum geometry is computed from the isolated lower-band projector; no raw nonlinear Kubo evaluator is imported.

### Primitives

- \(g_{ij}=\tfrac12\operatorname{Re}\operatorname{Tr}[(\partial_iP_-)(\partial_jP_-)]\) (symmetric).
- \(\Omega_{ij}=i\operatorname{Tr}P_-[\partial_iP_-,\partial_jP_-]\) (antisymmetric; sign convention **must** match `geometry.projectors`).
- \(\partial_l g_{ij},\ \partial_l\Omega_{ij}\): periodic derivatives of gauge-invariant scalar components.
- \(v_i^{n}=\partial_iE_n,\ h_{ij}^{n}=\partial_i\partial_jE_n\) for \(n=\pm\). These are kinematic dressings or nongeometric controls, not externally supplied unknown energy coefficient functions.
- \(\delta_{ij}\) and summed spatial indices \(l\). No Levi-Civita tensor is necessary for this first library; report that this may limit completeness.

For nondegenerate bands, the **generic** energy Hessian can be computed from the Hamiltonian jets (not from a source-response answer):

\[
h^n_{ij}=\langle n|\partial_{ij}H|n\rangle
+2\operatorname{Re}\sum_{m\ne n}
\frac{\langle n|\partial_iH|m\rangle\langle m|\partial_jH|n\rangle}{E_n-E_m}.
\]

Check this against centered differences of the diagonal band velocities on predetermined exposed model points. A 2D eigenvalue Hessian is generally **not** simply \(\langle n|H_{ij}|n\rangle\); it also contains the virtual interband term shown above.

### Predetermined tensor templates (generate all indices then project)

For any `a,b,c`, generate **exactly** these templates, then symmetrize `b,c` and apply `project_quadratic_tensor(...).hall`:

| ID | Tensor \(T^{a;bc}\) | Group |
|---|---|---|
| G1 | \(\partial_a g_{bc}\) | metric derivative |
| G2 | \((\partial_b g_{ac}+\partial_c g_{ab})/2\) | metric derivative |
| G3 | \(\delta_{bc}\sum_l\partial_l g_{al}\) | metric derivative |
| G4[n] | \(v_a^n g_{bc}\) | metric × velocity |
| G5[n] | \((v_b^n g_{ac}+v_c^n g_{ab})/2\) | metric × velocity |
| G6[n] | \(\delta_{bc}\sum_l v_l^n g_{al}\) | metric × velocity |
| O1 | \((\partial_b\Omega_{ac}+\partial_c\Omega_{ab})/2\) | curvature derivative |
| O2 | \(\delta_{bc}\sum_l\partial_l\Omega_{al}\) | curvature derivative |
| O3[n] | \((v_b^n\Omega_{ac}+v_c^n\Omega_{ab})/2\) | curvature × velocity |
| O4[n] | \(\delta_{bc}\sum_l v_l^n\Omega_{al}\) | curvature × velocity |
| D1[n] | \(v_a^n h_{bc}^n\) | nongeometric dispersion control |
| D2[n] | \((v_b^nh_{ac}^n+v_c^nh_{ab}^n)/2\) | nongeometric dispersion control |

The count is 3 + 6 + 2 + 4 + 4 = **19 canonical named templates**. The `G1..G3,O1..O2` geometry is lower-band only; velocities/hessians carry the indicated band label. `D1,D2` ensure the audit does not assume that every local Hall-projected contribution must already be expressible using geometry. They are controls, not a claimed full physical basis.

### Rules and necessary cautions

1. Apply the Hall projector to each full `d×d×d` tensor *before* taking its `y;xx` component. Do not treat any transverse component as automatically Hall.
2. Compute one original scalar column per template. Do not add arbitrary \(1/\Delta\), \(f'\), \(\Gamma\), or other source-dependent energy weights. Coefficients remain unspecified functions for future work.
3. Enforce tensor symmetries and identify columns that vanish **identically under Hall projection**; do not force a solver to identify zeros.
4. Verify the two-band identities \(g^+=g^-\), \(\Omega^+=-\Omega^-\) and \(\det g=\Omega_{xy}^2/4\). Recognize that band-resolved copies of geometry are redundant unless multiplied by separately identifiable spectral/velocity structures.
5. Record exact signed duplicate columns, near-collinearity, and relations inferred numerically. Numerical null vectors alone are *not analytical proofs* of identities.
6. The list is *intentionally not claimed complete*. A failure to represent the final nonlinear Hall response would be a scientific outcome rather than permission to inject the published structures.
7. Retain the full tensor and a canonical rank-reduced representation; return the map between them. QR pivots are computational basis choices, not physics selection.

### Source blindness

Local may read the T001/T002 raw microscopic Kubo source, the tensor-projector definition, and standard projector geometry, but **not** the paper's final decomposed Hall conductivity, named metric-dipole sectors, their coefficients, or any online answer-key comparison. The primitive family is input hypothesis, not a discovered answer.
