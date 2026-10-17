# Permitted source-equation mapping

Source identified by supplied handoff: Johannes Mitscherling, Physical Review B
102, 165151 (2020), DOI 10.1103/PhysRevB.102.165151. The external paper was not
opened. Only supplied SOURCE_BOUNDARY.md and TASK_MITS_DC_T001.md were used.

- Eq. (82), xx matrix trace: `qgeom.kubo.symmetric_dc_integrand` accumulates
  pi times the energy quadrature of -f-prime times tr[A vx A vx]. No H
  diagonalization or geometric/band decomposition occurs in this backend.
- Permitted resolvents: `qgeom.kubo.green_functions` directly inverts each
  full complex 2-by-2 matrix. Tests compare the inverse with NumPy inversion
  and check its residual. Both retarded and advanced signs are evaluated.
- A=-(GR-GA)/(2 pi i): `qgeom.kubo.spectral_matrix`.
- vx=partial_x H: `qgeom.mits_dc_model.matrices`; zero intracell displacement.
- Supplied Fermi derivative: evaluated separately in label and primitive paths.
- Eq. (58), permitted scalar Lorentzians: `qgeom.spectral.lorentzian` and
  `primitive_integrals`, with no matrix-label dependency.
- Projector metric: centered periodic differences in `qgeom.dc_features`,
  reusing the existing projector/difference infrastructure. Conventional
  g_ij=Re Tr[(partial_i P)(partial_j P)]/2. Analytical metric is diagnostic only.

No final band/geometric conductivity formula around Eqs. (63)-(71), known
coefficient, source-based subtraction, or post-freeze answer-key comparison
was inspected or implemented. The online advisor's review remains separate.
