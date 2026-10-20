# Ulrich fixed-spectrum response span — T005

**ULRICH_NLHE_T005 v1.0: RESPONSE_SPAN_SUPPORTED.** The fixed canonical 11-channel
library passes calibration, disjoint calibration-subset stability, x;yy tensor
transfer, and response-withheld y;xx/x;yy prediction at all three fixed spectra.
Worst response-withheld relative L2 error: 2.10947490666e-12
(limit 1e-8). This is local representation evidence at T=0, mu=0, Gamma=.18,
not an exact formula or a learned spectral function.

The primary cached-feature Richardson combination was prescribed before labels.
Both unextrapolated diagnostic backends fail the calibration accuracy target;
those failures and the full coefficient sequences remain in the return.
All 192 geometries were already exposed; validation withheld responses only.
All 192 responses are now exposed. No post-validation refit occurred.

Seven unique tests passed after one workspace-fixture repair. The original
temporary-directory PermissionError and STOP remain preserved. Successful tests
were reused. Counts: 1152 production scalar components, 54 eigenbasis checks,
27 coefficient solves, two extra synthetic raw checks, zero new geometry grids.
Task use 3.514459399914/60 seconds; cumulative 781.776960200148/900.

T004 remains UNDERDETERMINED_BASIS with scoped audit acceptance; T003 remains
INCONCLUSIVE_INTEGRATED_SIGNAL. Normalization and finite-T limits persist.
See the [full return](../workflow/outbox/ULRICH_NLHE_T005_return.zip) for exact
coefficients, errors, source/diff, freezes, failures, commands and accounting.
Stop for online review. No spectral learning, next task or push is authorized.
