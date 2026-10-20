# Construction source boundary and answer quarantine

**Purpose:** reproduce the authors' microscopic construction while keeping the final geometric identity unavailable to the local coefficient learner.

### Allowed source information

- Main Eq. (1) and the prose specifying wave-packet moment + Boltzmann occupation.
- Supplement SI.A magnetic wave-packet/operator details **S1–S20**.
- Supplement SI.B **S28** as a mixed-moment construction, only after checking what variables and approximations it actually contains.
- Supplement SII **S35–S42** as the RTA treatment.
- Standard operator identities required to implement these accurately (with separate attribution).

### Not allowed to construct raw labels or candidate reductions

- Main final nonlinear magnetization and Christoffel equations **(2), (3), (6), (7), (8)**.
- Supplement's already-reorganized geometric final expressions or their contractions (e.g. SI.A **S21–S27** if they encode target geometry, and SIII onward).
- Using `g`, `Omega`, `d_g`, `d_Omega`, a named Christoffel, or a published magnetoelectric tensor as a computational shortcut for `m1`.
- Comparisons with the paper's final coefficients before a scientific freeze.
- Asserting source blindness: the team has historically encountered the paper's result. The defensible claim is **answer-independent raw label code** and post-freeze comparison.

### If an intermediate source equation contains target geometry

Record `SOURCE_ASSISTED_EXPOSURE` with exact equation and the smallest unavoidable formula span. Do not silently write it into the raw label function. Prefer deriving the needed operator identity directly. If it is impossible to compute the target without the already-reorganized geometry, stop `BLOCKED_MICROSCOPIC_MOMENT` and explain.

### No hidden comparison

The online advisor will later compare frozen candidates against the final Christoffel expression. No final-answer text is included in this package.
