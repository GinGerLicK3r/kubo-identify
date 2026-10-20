# Scope, information boundary and why this is the next experiment

## What is supplied

The microscopic-response definition, candidate geometric/dispersion tensors, and numerical coefficient table are supplied. The table was independently determined from new Kubo responses at each spectrum; no final energy dependence was inserted into those labels.

The symbolic learner gets 96 fit rows and 32 exposed development rows, variable names, constant physical settings and an abstract arithmetic/rational grammar. It is asked to reconstruct C_a separately, not jointly re-fit the whole response.

## What is not supplied

No named physical mechanism, predicted numerator, denominator, pole factor, energy weight, relation between coefficient channels, or desired constant is supplied. The source answer remains outside this local task. No LASSO over a list of paper-shaped functions is authorized.

The allowed rational family itself is an assumption. At fixed finite broadening and T=0, a finite-dimensional resolvent is rational in its matrix entries and energy arguments. That motivates a bounded rational search, but does not preselect the final expression or guarantee a representation within the chosen degree limits.

## Exactness versus numerical recovery

Even the 1e-12 pointwise response-span residual does not prove the learned continuum coefficients are exact. The primary geometric features are extrapolated finite differences. Search targets include half-bank stability information; derivative diagnostics remain visible.

A compact fitted ratio with floating-point constants is a candidate. Replacing a constant by a simple fraction is another candidate requiring a new error check. None is an exact physical identity until independent algebra establishes that equality under the stated assumptions.

## Exposure policy

All measured T006 responses are now exposed development evidence. The 32 uncomputed spectra are not to be opened in T007. A successful candidate collection and its source/constant changes are frozen first, then reviewed online, before a later prospective test is authorized.

These future spectra still share the known local geometry bank; they test new spectral values, not unseen arbitrary geometry. A distinct geometry-family test is a later question.

## Domain issue the generic package must handle

The input domain need not be an axis-aligned box. Here it is defined by bounds on center and positive gap. Testing invalid degenerate/reversed spectra in a bounding box would introduce artificial pole failures. Let domain metadata and numeric probes carry this information generically; do not special-case a paper name.

## When to stop

A low development error is not a held-out success; a no-solution result within the bounds is not a disproof. Preserve an incomplete search if time, degree, conditioning, numerical noise or sample redundancy prevents a defensible candidate. Do not silently widen the budget or call approximate constants exact.
