# Ulrich nonlinear Hall — T003 BZ convergence handoff

The earlier T002 Hall projector is accepted **pointwise**, but the integrated Hall response changed sign between N12 and N20. This task checks the *same* physics on refined momentum meshes without fitting any geometric formula.

- **Models:** previously exposed U1/U2 at four already-fixed chemical potentials.
- **Primary resolutions:** N32, N48, N64, N96, N128.
- **Aliasing control:** shifted N96 periodic mesh.
- **Target:** `Hall[y;xx]=2/3*(sigma[y;xx]-sigma[x;xy])`.
- **Outcome:** quantitative per-case convergence or an explicit inconclusive result; no tuning to force success.
- **Allowed numerical time:** 125 s in this task; project ceiling remains 900 s (last accepted 714.865776 s).

The geometry-discovery step remains separate and only becomes eligible after the numerical review of T003.
