# Implementation note — why this task matters

The package should not equate "lowest validation error on one grid" with "continuum physical formula."

When a finite-difference feature has error

\[
X_h = X + h^2 E + O(h^4),
\]

a regression can use an otherwise unnecessary correlated feature to cancel `E`. That produces a coefficient that improves finite-grid prediction but is not part of the continuum identity.

MITS_DC_T002 removes the dominant suspected error source without changing the Kubo labels: compute quantum geometry from `dH/dk` and spectral projectors rather than finite differences in k.

The reusable package policy should therefore become:

```text
1. raw Kubo label backend is independent;
2. use analytic/autodiff dH/dk when available;
3. build projector derivatives spectrally for nondegenerate bands;
4. keep finite-difference projectors as fallback/convergence diagnostics;
5. record feature backend in formula provenance;
6. do not call a term physical if it appears only for one numerical backend.
```

A future general continuum-selection extension can fit coefficients across multiple resolutions,

\[
\beta_\alpha(h)=\beta_{\alpha,0}+c_\alpha h^p+\cdots,
\]

and select sparsity on the extrapolated `beta_{alpha,0}` rather than on a single-grid coefficient. That is intentionally **not** part of T002 unless the spectral-backend diagnostic fails and a new task is authorized.
