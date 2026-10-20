# Raw starting equation and spectral normalization audit

## Verified source

Y. Ulrich, J. Mitscherling, L. Classen, A. P. Schnyder,
*Quantum geometric origin of the intrinsic nonlinear Hall effect*,
Physical Review B 113, L201107 (2026), DOI `10.1103/4z8z-4kch`.

**Allowed reading:** article Eq. (1)-(2) and immediate definitions; supplemental S1 (microscopic Keldysh Green-function formula), and supplemental Eq. (S8) (spectral-density definition) solely to reconcile normalization. Do **not** read or use article Eq. (4) / Table I or the remainder of the supplement's geometric decomposition.

Article: https://doi.org/10.1103/4z8z-4kch
Original PDF: https://arxiv.org/pdf/2506.17386

## Permitted microscopic equation

In units `e=hbar=1`, per momentum before BZ integration:

\[
Y_{a;bc}(k)=-\int d\epsilon\,f'(\epsilon)\,\mathrm{Re}\,\mathrm{tr}\left[\mathcal A H_a \partial_\epsilon G^R
\left(H_b G^R H_c+\tfrac12 H_{bc}+(b\leftrightarrow c)\right)\right],
\]

with `GR=[(eps+mu+iGamma)I-H]^{-1}` and matrix derivatives `H_a`, `H_bc` in a *fixed orbital basis*. The ordinary BZ integral is `average_k Y` on a uniform periodic 2D grid when the BZ measure is `(d^2k)/(2pi)^2`.

For `a=y,b=c=x` the bracket is `2 H_x GR H_x + H_xx`.

At `T=0`, `-f'(eps)=delta(eps)`. This is an **energy integration simplification**, not a small-Gamma or large-lifetime expansion. Keep Gamma strictly positive.

## Discrepancy noticed in the source typography

The displayed main text and supplemental S1 describe the spectral matrix as `-pi Im GR`.
But the supplement's Eq. (S8) gives the conventional unit-normalized Lorentzian

\[
A_n(\epsilon)=\frac{\Gamma}{\pi[(\epsilon-E_n)^2+\Gamma^2]},\qquad
\int_{-\infty}^\infty A_n(\epsilon)\,d\epsilon=1,
\]

which corresponds to

\[
\mathcal A=-(G^R-G^A)/(2\pi i)=-(\mathrm{Im}\,G^R)/\pi,
\]

**not** `-pi Im GR`: the two definitions differ by a factor of `pi^2`.

We do not silently assert the typographic reason. For this pilot the **provisional primary convention** is the normalized Lorentzian from S8, with a separately recorded diagnostic showing the factor-of-`pi^2` difference to the literal main-text rendering. If other verified source material implies a different convention for the prefactor, record it and return `BLOCKED_SOURCE_NORMALIZATION` rather than forcing agreement by post-fit scaling.

The normalization audit is not disclosure of the paper's geometric formula; it is a necessary specification of the microscopic label.

## Important scope restrictions

- Constant nonzero imaginary self energy `Gamma`, not a full disorder calculation.
- DC limit is part of the stated source formula; do not reinvent it by naive `omega -> omega+iGamma` substitution.
- `sigma^{a;bc}` is symmetric in `b,c`, and its second-order electric-field convention must remain fixed.
- For numerical labels, `T=0` may be used for controlled calibration; `T>0` is a separate quadrature implementation of the same source expression.
- The source's lifetime expansion is **asymptotic** and need not match the exact finite-Gamma integrand pointwise at each Gamma. No such comparison belongs in T001.
- Integration by parts can change pointwise representations; any later geometric formula must be compared with an aligned convention or as a BZ-integrated identity.
