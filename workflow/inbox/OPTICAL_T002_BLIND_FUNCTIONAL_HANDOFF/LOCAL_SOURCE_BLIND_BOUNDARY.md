# Optical T002 — information barrier

This file is part of the **local** packet. It intentionally contains no external paper title, final geometric optical formula, or exact answer coefficient.

## Authorized local information

- The microscopic ordered-pair optical Kubo formula already accepted in T001.
- Original band energies, current matrices, occupations, driving frequency and fixed retarded regulator.
- Original six projector/velocity structural channels.
- T001 measured calibration tables (historical exposed data; may support diagnostics, never considered fresh holdout).
- Generic mathematical methods: overdetermined least squares, B-splines, coordinate charts, smoothness regularization, sign-aware transforms, deterministic split/freeze.

## Forbidden as fitted-function information

- published optical geometric result or optical sum-rule formula;
- direct Lorentzian/rational/inverse-gap functions handed to the coefficient learner;
- hand-entered geometric-answer coefficients;
- using the expected active channel(s) to prune before training-only activity measurement;
- source-formula comparison before model and final tests have frozen;
- adjusting response prefactors or tensor projections to get aesthetically simple coefficients;
- fitting on reserved spectral-final or periodic-final data.

One scientific nuance: `Delta`, `omega` and their difference can appear **inside the numerical coordinate chart** because the raw Kubo denominator has a known transition-energy pole. That is not a hypothesized formula for `C`; the learner still estimates an arbitrary smooth function on the chart. Save this chart explicitly in the result as a modeling assumption so no stronger 'completely assumption-free' claim is made.

## Independent path invariant

```text
H, Jx, Jy, f, omega, eta
   -> raw optical Kubo tensor
   -> two real target labels

H, dH/dk, eigenprojectors
   -> geometric/structural features

Both paths meet only in the generic discovery/tomography layer.
```

The final source comparison remains the **online advisor's job after freeze**. Local returns the numerical functions and evidence, not the paper's claimed formula.
