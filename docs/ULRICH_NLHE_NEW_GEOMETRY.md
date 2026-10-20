# ULRICH_NLHE_T009: new geometry transfer

The unchanged frozen candidate passed all 132 prescribed response blocks:
12 local blocks, 24 periodic full-grid blocks and 96 quadrant checks. These
cover 96 fresh local jets and the two new periodic families UG9_A and UG9_B,
on shifted 32×32 and 64×64 grids at each of three center offsets.

The largest relative L2 error was 1.7015532590731375e-10, below the unchanged
1e-8 limit. Aggregate relative L2 was 1.8981124086375367e-11 over the 61,632
distinct target predictions. All required family/target signals were
non-negligible. The independent raw path evaluated exactly 184,896 scalar
tensor components in 42 vectorized calls.

New model adapters implement the prescribed quadratic jets and normalized
Fourier textures, including analytic first and second derivatives. Existing
spectral-projector geometry, canonical tensor grammar, frozen coefficient
evaluator, Kubo backend and Hall projector are reused unchanged. The two
periodic families share spectra and differ in eigenstate geometry. All
predictions were frozen before their raw response calls.

The first local batch initially failed because the inference adapter passed
two leading axes to an evaluator that expects flat coordinate arrays. The
single permitted repair flattens and restores those axes. Its regression
control passed; the saved geometry was reused. No raw call had occurred.
The original error, code, STOP, plan and consumed time remain preserved.

The completed checks support numerical transfer to these new geometries at
T=0, mu=0 and Gamma=0.18 within the original spectral domain, under the
provisional S8 unit-integral convention. They do not prove an arbitrary
two-band identity, exact coefficients, variable Gamma/T transfer, resolved
normalization, or a converged integrated material response.

The fine-versus-primary sensitivity reached block RMS
7.819894467520183e-07; it is reported separately and did not change the
Richardson primary prediction or its gates. Equal-grid means and mesh changes
are secondary diagnostics, not an integration convergence certificate.

See [the report](../workflow/outbox/ULRICH_NLHE_T009/report.md),
[executed commands](../workflow/outbox/ULRICH_NLHE_T009/EXECUTED_COMMANDS.md)
and [the packet](../workflow/outbox/ULRICH_NLHE_T009_return.zip).
Task calculation/test use was 29.037372200051323 / 180 seconds, including the
failed attempt and repair control. Cumulative use is 919.1256719002105 / 1200
seconds under the additive budget amendment. No push was performed.

All new test geometries are now exposed. The task is closed for review.
