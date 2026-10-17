# MITS_DC_T002: spectral-projector geometry

Status: READY_FOR_REVIEW. The user authorized this geometry intervention only.
The [return report](../workflow/outbox/MITS_DC_T002/report.md) and
[review ZIP](../workflow/outbox/MITS_DC_T002_return.zip) contain the full evidence.

The general finite-dimensional implementation computes an isolated band
projector derivative from the eigensystem and supplied Hermitian dH/dk:

```text
d_i P_n = sum_{m != n} (P_m K_i P_n + P_n K_i P_m)/(E_n-E_m)
g_ij = Re Tr[(d_i P_n)(d_j P_n)]/2
```

It supports batch axes and arbitrary band dimension. It rejects nonfinite
inputs, invalid shapes, non-Hermitian derivatives and insufficient separation
of the requested band. Degenerate bands need a different subspace treatment;
this API does not silently regularize denominators. A separate implementation
uses interband matrix elements to check the metric without constructing dP.
Four-band algebraic fixtures verify arbitrary-band indices and projector
derivatives against finite perturbations; they are not new response models.

For the two-band DC feature API:

```python
bands = band_geometry(H, vx, vy, metric_backend="spectral_projector")
fd_bands = band_geometry(H, vx, vy, h, metric_backend="projector_fd")
```

The default now prefers spectral geometry, with vx/vy required to be the
Hamiltonian derivatives. The historical T001 executor explicitly requests
projector_fd to retain its old behavior. The raw Kubo backend, primitive
integrals, candidate library and all regression routines are unchanged.
General geometry is in geometry.py; the particular DC candidate structures
remain two-band. The d-hat metric is used only as an independent diagnostic.

All 36 raw label blocks were reused with matching hashes; none was recomputed.
All Hamiltonians, N64, GL160, conditions, 18 columns and selection settings
remain fixed. The new metric agrees with both spectral constructions, random
U(1) gauges and the analytical diagnostic to less than 9.60e-16 relative L2.
The six nonmetric columns agree exactly with their stored T001 values.

The forced old-support D1 coefficient is 0.0 in floating point, giving r_D1=0.
The two intraband coefficients change by 0.00489% and 0.00374%, and D2 changes
by 0.18214%. Selected validation aggregate relative error falls from
6.4550e-4 to 9.1530e-15. This meets category A: strong evidence for
finite-difference compensation, not a proof of a continuum identity.

The unchanged LASSO path yields a five-term selected support:

```text
Ipp_vpx2, Imm_vmx2, Ipm_D2_gxx, Ipm_D3_gxx, Ipm_D2_gyy
```

The last two fitted coefficients are approximately 9.39e-14 and 8.53e-14.
They are not pruned. The path never proposed the three-term support of the
large coefficients, so this task does not claim automatic exact support
recovery. The full library remains ill-conditioned (scaled condition 32876.7).
Neither parameter tuning nor a new candidate-support trial was performed.

The executor initially assigned category B by adding an unrequested
"new support size <= old support size" requirement. A reporting-only correction
applies the ticket's actual rule, with the original result and executed code
preserved. No coefficients, thresholds, selected support, or frozen hashes
changed; no numerical rerun was used for that correction.

M5/M6 were evaluated only after the T002 freeze, using their existing labels.
Their role is previously_exposed_diagnostic: aggregate relative error is
1.1786e-14. They provide no fresh generalization evidence.

All four stages passed: 24 executed test checks plus 8 stage-specific skips,
and 324 recorded numerical checks. The full OLS/Ridge/LASSO/refit result was
reproduced exactly once from cached data as a prescribed test. Task usage is
8.977694300 seconds; cumulative project usage is 402.231275700/600 seconds.
No source constants or final source formula were consulted. Stop for review.
