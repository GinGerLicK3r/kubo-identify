# Four permitted geometric families — explicit boundaries

The user-provided geometric primitive families are

\[
  g_{ij},\quad \Omega_{ij},\quad \partial_{k_l}g_{ij},\quad \partial_{k_l}\Omega_{ij}.
\]

For 2D momentum, a rank-one isolated band, and fixed index conventions, the exhaustive independent component catalog is:

| Family | Components | Count |
|---|---|---:|
| Metric | `g_xx,g_xy,g_yy` | 3 |
| Curvature | `Omega_xy` | 1 |
| Metric derivative | `d_x_g_xx,d_x_g_xy,d_x_g_yy,d_y_g_xx,d_y_g_xy,d_y_g_yy` | 6 |
| Curvature derivative | `d_x_Omega_xy,d_y_Omega_xy` | 2 |

The raw catalog has 12 primitives; the **scalar channel set is not automatically 12**. It must be constructed through symmetry/tensor-index contractions compatible with the axial output `M_z` and symmetric field pair `(E_x,E_x)`.

Do **not** include a symbol named `Christoffel` as an input channel. The symbolic algorithm should be free to discover linear combinations of metric derivatives. Do not give the coefficients or contraction from the published final result.

Band velocities, energy gradients, Fermi occupations and derivatives, relaxation time, field polarization and the Levi-Civita tensor are **kinematic/kinetic prefactors**, not additional quantum-geometric primitives. They are allowed only if defined and computed independently of the desired geometric decomposition. The grammar must record whether they are (i) fixed known scalar prefactors derived from the source equations or (ii) raw spectral/kinetic variables to be learned, so the final interpretation does not conceal prior knowledge.

Curvature convention (consistent with existing project code):

\[
 g^{(n)}_{ij}=\tfrac12\operatorname{Re}\operatorname{tr}(\partial_i P_n\partial_jP_n),\qquad
 \Omega^{(n)}_{ij}=i\operatorname{tr}(P_n[\partial_iP_n,\partial_jP_n]).
\]

Everything in the geometry backend must be computed from projectors and Hamiltonian derivatives, not from the magnetization label. Random local eigenvector phases leave all primitives unchanged.

Important constraints:

- A smooth nondegenerate **two-band** system satisfies exact geometric identities. The 12 catalog entries and their products are not automatically independent.
- Symmetry or BZ periodicity may force some columns or integrated responses to vanish.
- Integration by parts can trade a first derivative of a geometric quantity against derivatives of a kinetic prefactor. Such formulas may differ pointwise but define the same integrated magnetization. Fix a pointwise representation before tomography; record BZ-equivalence separately.
- If feature rank is deficient, report an identifiable quotient/basis and nonuniqueness; never claim all channel functions were uniquely measured.
- If the specified four primitive families cannot represent the source-defined pointwise label, report `LIBRARY_INCOMPLETE` rather than importing orbital-moment polarizability or a source-final answer as an illicit fifth channel.

Do not fit purely integrated `M_z` if the scientific goal is to identify a unique local integrand. Use band/k-resolved labels where the forward construction legitimately defines them, and separately test integrated-response equivalence.
