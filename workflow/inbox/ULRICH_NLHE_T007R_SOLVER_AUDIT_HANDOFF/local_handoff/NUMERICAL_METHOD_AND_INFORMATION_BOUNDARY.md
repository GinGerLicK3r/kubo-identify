# Numerical-method reference and source boundary

Permitted numerical source (not a physics answer):
Jeffrey M. Hokanson, *Multivariate Rational Approximation Using a Stabilized Sanathanan-Koerner Iteration*, arXiv:2009.10803v1 (2020).
https://arxiv.org/abs/2009.10803
https://arxiv.org/pdf/2009.10803

Sections 1-2 motivate weighted orthogonal polynomial bases for rational fitting. The proposal is a method comparison, not a claim that this algorithm is a guaranteed solver or that it explains T007. In particular, the method may cycle and its fixed points need not minimize the true rational least-squares objective globally.

Read Algorithm 1.1 and the basis/evaluation definitions together. Verify dimensionally consistent recurrence accumulation in both reorthogonalization passes and use stored parent indices for off-sample evaluation. Unit tests, not copying printed lines, establish that the basis spans the specified polynomial space.

Do not consult Ulrich's final geometric decomposition, source-aware physical coefficient formulas, or source-specific poles. The permitted physics input remains the measured T006 table only. Each nonzero coefficient is processed independently. A numerical-method citation supplies an algorithmic hypothesis, not the energy function to be recovered.
