# Why this is the next step

T004 established an 11-coordinate representation of the supplied 19 candidate tensors. It did not determine response coefficients.

There are two distinct questions:

1. Do independent columns distinguish their coefficients? T004 addressed this at fixed spectra.
2. Does the raw response lie in their linear span with coefficients depending only on the frozen spectra? T005 tests this.

The proposed form at anchor s is `y_h(s)=sum_a beta_a(s) Phi_ha(s)`, with h indexing different local Hamiltonian jets. The raw label must be computed without using Phi or beta. Beta is constant over jets at one anchor, not freely adjustable per jet.

The 19-to-11 map uses pointwise tensor identities. It does not use the paper's response answer. For example, if Phi_2=-Phi_1/2, only beta_1-beta_2/2 is identifiable. Keep that combination instead of asking a learner to invent a unique split.

Do not quotient periodic total derivatives in a pointwise fit. A periodic integral equivalence may relate two different local representatives, and its weighted form requires derivatives of the spectral coefficients.

## No new differentiation problem

T004 saved Phi_h and Phi_h/2. For an analytic local quadratic Hamiltonian with nonzero gap near the sampled center, centered scalar differences have Phi_h=Phi_0+a h^2+b h^4+... . The primary Phi_R=(4 Phi_h/2-Phi_h)/3 cancels a h^2 without using any response data. Numerical cancellation may limit the benefit; report it. Two steps do not empirically demonstrate the predicted order on their own.

This prevents a leading finite-difference discrepancy from being mistaken immediately for missing physics. It does not justify declaring tiny fitted coefficients exactly zero, nor does it replace an eventual analytical check.

## What a pass would mean

The existing geometric channels can represent the fixed raw Hall kernel to the declared tolerance on the tested local probes, with repeatable coefficients and cross-component transfer. It would justify a later separately designed spectral coefficient-sampling task.

It would not establish a formula for arbitrary energies, scattering rates, temperatures, band count, or global momentum integrals. Only three spectral anchors and one Gamma are tested.
