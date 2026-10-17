# Online review note — not an execution input

When `MITS_DC_T001_return.zip` comes back, review in this order:

1. Confirm Eq. (82) was implemented as a direct matrix trace and the label code does not import geometry/basis code.
2. Confirm train/validation/final-test chronology and freeze hash.
3. Check energy quadrature and projector finite-difference convergence before interpreting ML error.
4. Check learned support and coefficients without changing them.
5. Only then compare to Mitscherling's final formulas (paper Eqs. 63, 64, 67, 69, 70).
6. In the package's standard metric convention, carefully track the paper's `C_xx` normalization relative to the conventional quantum metric before judging coefficients.
7. Do not turn agreement into a proof; state recovery only within the fixed candidate library and tested model family.
