# Microscopic-source and blind-answer boundary

The external paper benchmark is the 2026 *Quantum Christoffel Nonlinear Magnetization* result. The **local** task may know the benchmark's topic and generic microscopic construction but must not be given the authors' final geometric equation or coefficients.

## Allowed starting information

- A smooth, nondegenerate two-band Bloch Hamiltonian and its momentum derivatives.
- Electron charge, Bloch-state wave packet, centered orbital magnetic-moment **operator** and uniformly applied electric field.
- The semiclassical equation of motion for wave-packet momentum and a stationary Boltzmann equation with specified relaxation-time collision approximation.
- Magnetization defined as the band-and-momentum integral of field-corrected orbital moment times nonequilibrium occupation, **subject to the source's approximation**.
- An operator-level, gauge-consistent derivation of the field-induced wave-packet correction and center. All equations used must be logged and must not already be the final geometric magnetization decomposition.

Paper title/DOI are bibliographic metadata and do not authorize copying its later transformed formulas. Full source reading is permitted only to establish the microscopic construction; any supplemental material must be logged and verified, not inferred to exist in this packet.

## Not allowed in the raw-label backend

- The published Christoffel tensor, metric derivatives, curvature-derivative coefficients, or final band-geometric magnetization kernel.
- Any imported `qgeom.geometry` feature evaluation to construct `y_raw`.
- Fitted LASSO/spline/rational formula from any earlier benchmark.
- An assumed equivalence between a finite-`q` Kubo magnetization limit and a stationary relaxation-time semiclassical limit.
- Treating the field-corrected magnetic moment as the uncorrected one, or neglecting a wave-packet center shift without an explicit valid source approximation.

## Source completeness warning

The main paper's introductory magnetization equation alone **does not give enough operator-level information** to program the corrected orbital magnetic moment. The full semiclassical field-correction definition and order bookkeeping are prerequisites; otherwise stop `BLOCKED_MICROSCOPIC_MOMENT` or `BLOCKED_ORDER_COMPLETENESS`.

A later 2026 microscopic wave-packet treatment emphasizes that different prescriptions for nonlinear orbital magnetization can disagree because of the first-order field correction to the orbital moment. Therefore provenance and source-prescribed preparation matter. This benchmark validates a **specified** semiclassical approximation; it does not assert that all published constructions define the same complete physical observable.

## Post-freeze checking

Only the online scientific review may compare frozen learned structures/coefficient functions with the publication's final geometric formula. The code must preserve the original frozen result, including failures, and never rewrite it based on answer-key comparison.
