# Source contract — frozen attachment and equation mapping

Source: Phu Nguyen and Vladyslav Kozii, *Quantum Geometry Description of
Conductivity in an Inhomogenous Electric Field*, user-supplied 12-page manuscript.
File: source/Non_uniform_Hall_conductivity_and_hydrodynamics.pdf
SHA-256: `a73c7222c0b8c1c33162d97ba730330aefc56e3f1730c34b470434f653831dbb`

Page numbers below are 1-based PDF pages and match the printed page numbers.
The key formulas on pages 2, 3, 5 and 6 were rendered for source inspection.
The online preparation derives a proposed check; it has not performed a new
numerical physics experiment.

| Location | Use in this branch |
|---|---|
| Page 1, Eq. (1) and objective | Linear response in E; the note omits the symmetric diamagnetic contribution. |
| Page 2, Eqs. (3)–(4) | F_ij is the ordered current matrix-element product, currents at k+q/2. |
| Page 3, Table I | g_ij=(1/2)Tr[P_i P_j], Omega_ij=i Tr[P[P_i,P_j]]. |
| Pages 4–5, text before Eq. (12) | A static-expansion term was removed as a full derivative. We do not restore or reinterpret it implicitly. |
| Page 5, Eq. (12) | The specific reduced static interband kernel used for independent labels. |
| Page 5, first-order part of Eq. (13) and Eq. (14) | Printed geometric q^1 coefficient to test, in the symmetric off-diagonal channel. |
| Page 5, Eq. (15) | Zeroth-order curvature sign; no q^1 antisymmetric term. Quadratic terms are not used. |
| Page 6, Eqs. (16)–(17) | Midpoint/conserved-current change starts at q^2 in the note. No such correction is added here. |
| Page 6, Section 1.4 | Intraband section is undeveloped in the supplied version; we do not reconstruct it. |
| Pages 10–11, Section 4 | Numerical examples are three-band. They do not specify the two-band pilot below. |

## Source statements versus proposed additions

SOURCE: the general two-band definitions above and the printed first-order
geometric formula. Its numerical correctness is to be checked, not presumed.

DERIVED HERE: differentiation of Eq. (12) before geometric reorganization;
q/index parity; the identity shown in ANALYTIC_NOTES.md; the scalar-control gap
bounds and elementary spot predictions.

PROPOSED HERE: the periodic two-band realization with m=3 and scalar tilts;
mu=0 insulating filling, grids, q steps, random-gauge seed, algorithms, numerical
thresholds, resource limits, future coefficient fit, and return requirements.
These are not attributed to the paper's numerical section.

NOT CLAIMED: a complete static symmetric conductivity, a new Hall law, recovery
of a multiband formula, a published correction to the draft, or generalization.

If an implementation contradicts the source comparison or the derivation, save
the discrepancy and stop for scientific review. Do not tune signs, prefactors,
routing, coefficients, or added terms until the numerical result matches.
