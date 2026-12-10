# Finite-sample quantum orbital rectification

QGEOM_BASELINE_NLOM_T001 calibrates the total orbital moment of two finite open
embedded lattices at zero temperature, in the clean, off-resonant regime, under an adiabatically
continued occupied projector. It does not resume the blocked semiclassical QCNM
construction. The source is straight-bond Peierls magnetic coupling and a uniform
length-gauge electric drive, with charge -1 and hbar=1. Spin and atomic moments
are excluded explicitly.

The raw representation is `finite_sample_total`. Site indices are not Bloch
momenta. No geometry functions, coefficient fits, tomography, machine learning,
symbolic search, bulk limit or published geometric answer enter these labels.
An area-normalized finite sample value is still not a bulk theorem.

The generic additions are embedded-lattice assembly, the magnetic source,
second-order fixed-occupation density response, and an independent finite-sideband
Floquet reference. Existing pointwise APIs, linear Liouvillian zero-frequency
guard, raw response modules and discovery algorithms retain their semantics.

Full signs, source derivatives, zero-output preparation and independent Fourier
conventions are in the task's CONSTRUCTION_DERIVATION.md and CONTACT_TERM_AUDIT.md.
All 24 prescribed perturbative cases precede a prediction freeze. Only the fixed
36 finite-field Floquet solves may follow it. Results and executed commands are
in workflow/outbox/QGEOM_BASELINE_NLOM_T001. Completion authorizes no next task
or remote publication.
