# Numerical integration method and interpretation

## Why U1/U2 N12→N20 sign changes do not settle the response

A zero-temperature Green-function **integrand with finite broadening** is a smooth but potentially sharply varying function of momentum. If \(\mu\) lies near a band, the response can concentrate in narrow regions. Coarse meshes can sample positive and negative lobes differently. The Hall projector subtracts two potentially sizable raw terms, making cancellation especially sensitive.

The integration rule for the periodic 2D BZ is simply the normalized rectangle trapezoid:

\[
I_N=\frac1{N^2}\sum_{j,l=0}^{N-1}h(k_j,k_l),\quad k_j=-\pi+2\pi j/N.
\]

For a smooth periodic function its convergence can be fast once the k-grid resolves the features, but the preceding `N12,N20` sequence is far too coarse to establish this. A half-cell shift probes aliasing and dependence on the sampling origin without changing the physics.

## Cancellation versus nonzero signal

If \(|I_N|\ll\sqrt{\operatorname{mean}h^2}\), a relative error measured against the integrated mean alone may be unstable. Conversely, a small absolute error relative to the **pointwise** RMS does not establish that the sign or magnitude of the integrated Hall coefficient is resolved. The ticket reports these as separate judgments and always preserves the absolute values.

Do not call a change in sign a new physical phenomenon unless convergence is established. Preserve all sign changes in the output table.

## What this does and does not accomplish

Successful T003 results would justify using the T=0 Hall-projected Kubo **BZ means** for this fixed U1/U2 calibration regime, under the accepted provisional S8 spectral normalization. It would not solve finite-T quadrature, establish the clean \(\Gamma\to0\) limit, prove a unique pointwise geometric formula, or settle the paper's overall physical vertex convention.

Later structural discovery should work pointwise first and explicitly quotient/track integration-by-parts redundancies when comparing to a source expression written only at integrated level.
