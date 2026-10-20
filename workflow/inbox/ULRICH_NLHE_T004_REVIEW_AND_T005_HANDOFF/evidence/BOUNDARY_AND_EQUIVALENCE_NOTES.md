# Boundary assumptions and equivalence classes

**A. Pointwise algebra.** The eight relations in canonical_basis_mapping.json
hold after the accepted Hall projector, before integration. For a symmetric
rank-two tensor S, T_abc=w_a S_bc and U_abc=(w_b S_ac+w_c S_ab)/2 obey
T+2U fully symmetric, hence P_H U=-P_H T/2. The same index argument applies
to derivatives of the symmetric metric. This proves the G2/G5/D2 relations.
In two dimensions the antisymmetry of Omega leaves one independent component;
direct evaluation of the y;xx and x;yy Hall components gives O2=(2/3)O1,
and O4[n]=(2/3)O3[n]. Input-index symmetry and vanishing fully symmetric part
fix the other components. These are tensor-index identities; numerical SVD
alone would not prove them. Full tensor residuals and independent synthetic
primitive tests are retained. Factors do not imply the original raw tensors
were proportional before Hall projection.

**B. Integrated equivalence.** Use the smooth, periodic, noncrossing full BZ
with endpoint-excluded centered periodic differences, and F=Delta or d0.
The six fields are V_l=delta_la F g_bc (family 0),
(delta_lb F g_ac+delta_lc F g_ab)/2 (family 1), and
(delta_lb F Omega_ac+delta_lc F Omega_ab)/2 (family 2).
For F=Delta their expanded, Hall-projected divergences are respectively
Delta G1+G4[+]-G4[-], Delta G2+G5[+]-G5[-],
and Delta O1+O3[+]-O3[-]. For F=d0 replace Delta by d0 and each
band difference by half the band sum. In the continuum their BZ integrals
vanish. At finite mesh the direct divergence has zero arithmetic mean to
roundoff, while the separately expanded product rule has measured truncation.
Family 1 is -1/2 family 0 after Hall projection, also a category-A relation.
These concrete representatives are fixed in advance; no pointwise column
was discarded using its small integral. Local polynomial jets are not periodic
models and supply no BZ identity.

Only constant multiples of these integrated identities are asserted. An
unknown energy-dependent C cannot be moved outside a divergence: differentiating
C introduces additional terms. T=0 occupation steps are not smooth prefactors;
Fermi-surface/distribution contributions are outside this calculation.

**C. Numerical dependence.** RMS-scaled signed differences, SVD and QR are
numerical diagnostics, with no centering and threshold 1e-10. Generic outputs
label near proportional pairs NUMERICALLY_NEAR_DEPENDENT; only pairs separately
proved in category A are upgraded to identities. Small singular values or
small BZ means alone are not identities, unique physical term selections, or
evidence that the Kubo response lies in this span.
