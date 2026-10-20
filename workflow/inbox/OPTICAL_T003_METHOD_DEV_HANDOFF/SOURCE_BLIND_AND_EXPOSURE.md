# Blind-source boundary and exposure ledger

## This packet contains NO published optical answer

The local learner may use the existing microscopic Kubo source code, its input coordinates, and the measured coefficient values obtained from source-independent tomography. It must not inspect a paper's final geometric expression or the online-only algebraic reduction of the optical kernel.

Not allowed as a training feature or direct candidate:

- analytically derived Lorentzian optical weights;
- terms chosen to reproduce a known source denominator;
- pre-selected physical poles or inverse energy gaps;
- the online post-failure exact coefficient evaluator;
- any formula fitted directly to already exposed final results.

Permitted generic numerical functions:

- polynomial basis for a rational numerator;
- a **positive Bernstein denominator** whose coefficients are learned from data;
- positive-weight Shepard interpolation;
- identity or training-eligible fixed-sign log output;
- the old source-side coordinate chart, which was already frozen before T002R.

These priors are still model assumptions and must be documented. Their use is not a guarantee of objective symbolic discovery.

## Exposure table

| Data | Current status | T003 use |
|---|---|---|
| T002R pooled TRAIN, 736 spectra | EXPOSED TRAIN | Allowed for fitting |
| T002R VALIDATION, 128 spectra | EXPOSED DEVELOPMENT | Allowed **only for method comparison**, not a fresh success claim |
| Old T002 spectral-final, 96 spectra | Previously exposed historical | Not used to rank or design T003 |
| T002R reserved SPECTRAL_FINAL, 96 spectra | UNEXPOSED | Forbidden to read labels/structures or evaluate |
| T002R independent 16-jet bank, 24 reserved spectra | UNEXPOSED | Forbidden |
| OPT_F1 and OPT_F2 periodic final models | UNEXPOSED | Forbidden to evaluate |

**An exposure gate must fail closed.** It is not enough for the script simply to omit a final-test function call; tests should verify that the development-run data-loader only opens the two explicitly allowlisted NPZ datasets and the read-only baseline specifications.

## What a development success means

If the new Hall learner achieves <0.8% **maximum** response error on the exposed-development table, it has only met a **method-development target**. It cannot be labeled a new blind held-out test. A follow-up needs a freshly preregistered validation split, and then the existing reserved tests should be opened in order.

Do not promote a spline/rational model to `continuum_validated` or `analytically_verified` merely because a fit works on exposed data.
