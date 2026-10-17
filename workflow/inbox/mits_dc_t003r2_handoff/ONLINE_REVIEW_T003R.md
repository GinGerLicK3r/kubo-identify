# ONLINE_REVIEW_T003R

## Decision

`MITS_DC_T003R` is scientifically useful but did **not** pass the frozen validation gate.

Measured validation relative L2 errors:

\[
C_+ : 1.07281657\%,
\qquad
C_- : 0.61253935\%,
\qquad
C_g : 0.91756040\%.
\]

Only \(C_+\) misses the predeclared 1% limit, by about 0.073 percentage points.

The coefficient tomography itself is exceptionally clean:

- 178 measured spectral points;
- 1,424 raw matrix-Kubo jet labels;
- rank 3 at every point;
- maximum condition number 1.98145;
- maximum Kubo reconstruction relative L2 \(8.36\times10^{-16}\);
- maximum independent-subset coefficient discrepancy \(1.74\times10^{-15}\).

Therefore the failure is in the smooth functional parameterization/selection, not in coefficient identifiability or the Kubo backend.

No coefficient-function freeze was written. The 19 reserved spectral-final coefficient points were not measured, and M7/M8 were not evaluated. They remain valid reserved tests.

Archive SHA-256:

`b560c825ffc0ed2b04e4d4a40f24966e8e759c0089bee8032736f38edd6705e2`

All 94 files covered by the return manifest were independently hash-checked with zero mismatches.

## Important post-failure diagnostic from the measured tomography table

This diagnostic uses only already-measured train/validation coefficients and does not use Mitscherling's final formula.

For \(C_+\), points sharing the same \(\xi_+\) but different \(\xi_-\) agree to machine precision:

\[
\max_{\xi_+\ {\rm fixed}}
\left(\max C_+-\min C_+\right)
=
3.11\times10^{-15}.
\]

For \(C_-\), points sharing the same \(\xi_-\) but different \(\xi_+\) agree to machine precision:

\[
\max_{\xi_-\ {\rm fixed}}
\left(\max C_- - \min C_-\right)
=
4.00\times10^{-15}.
\]

By contrast \(C_g\) varies substantially with either coordinate.

A post-failure spline diagnostic on the same exposed train/validation table gives:

- univariate \(C_+(\xi_+)\): validation relative L2 about \(0.0225\%\) at zero penalty, or \(0.138\%\) with a small stabilizing penalty;
- univariate \(C_-(\xi_-)\): validation relative L2 about \(0.0285\%\);
- full two-dimensional \(C_g(\xi_+,\xi_-)\): the already-recorded best error \(0.918\%\).

Thus the Kubo-derived coefficient table itself strongly indicates different spectral dependency dimensions for different channels.

This motivates a generic **spectral dependency selection** layer rather than forcing every coefficient to be a full 2D spline.

## Interpretation

This is not hand-inserting the source answer.

The method asks the measured coefficient data whether each \(C_a\) depends on:

- neither spectral coordinate;
- only \(\xi_+\);
- only \(\xi_-\);
- both \((\xi_+,\xi_-)\).

The actual functional form within the selected coordinates remains a generic spline.

This is a natural extension of sparse structure selection from physical channels to spectral-variable dependence.
