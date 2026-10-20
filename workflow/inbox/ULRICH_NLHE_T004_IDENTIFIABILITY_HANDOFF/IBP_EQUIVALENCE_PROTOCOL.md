# Integration-by-parts equivalence is NOT pointwise identity

Let \(\mathcal P_H\) be the accepted nonlinear Hall tensor projector. On the periodic 2D Brillouin zone, for a sufficiently smooth periodic rank-four tensor \(V_l^{a;bc}\),

\[
\int_{\rm BZ}[dk]\,\mathcal P_H\!\left[\partial_lV_l^{a;bc}\right]=0.
\]

The pointwise divergence is usually nonzero. This is the potential ambiguity when comparing a **local Kubo representative** with an **integrated geometric expression**.

## Predeclared smooth vector-field classes

For either \(F(\mathbf k)=\Delta(\mathbf k)\) or \(F(\mathbf k)=d_0(\mathbf k)=(E_++E_-)/2\), define:

1. \(V_l^{a;bc}=\delta_{la}\,F\,g_{bc}\).
2. \(V_l^{a;bc}=\frac12(\delta_{lb}F g_{ac}+\delta_{lc}F g_{ab})\).
3. \(V_l^{a;bc}=\frac12(\delta_{lb}F\Omega_{ac}+\delta_{lc}F\Omega_{ab})\).

This is **six** frozen vector fields. For each, apply \(\partial_l\), then the same Hall projector, then extract `y;xx`.

In continuum calculus, for example:

\[
\partial_a(Fg_{bc})=F\partial_ag_{bc}+(\partial_aF)g_{bc}.
\]

And \(\partial_a\Delta=v_a^+-v_a^-\), \(\partial_a d_0=(v_a^++v_a^-)/2\).

These identities may imply **integrated** relationships between template groups such as metric derivatives and velocity–metric products, but they do not impose their **pointwise equality**.

## Numerical protocol

Use a centered periodic difference \(D_l\) with endpoint excluded. On a full uniform periodic mesh \(\operatorname{mean}D_lV_l=0\) to floating-point precision (up to sum-roundoff) for each projected component. Report `mean`, `RMS`, `maxabs`, and the ratio of mean to RMS.

Compute the *expanded product-rule* version separately, from \(D_l g\), \(D_l\Omega\) and analytically evaluated \(\partial_l F\). The discrete centered operator does **not** obey the continuum Leibniz rule exactly: therefore \(D_l(FG)\) and \((D_l F)G+F(D_lG)\) differ by finite-grid error. Record the discrepancy at N64 and N96 and its scaling; do not force equality by algebraic reassignment of stored arrays.

Require:
- direct periodic-divergence BZ mean \(\le \max(10^{-12},10^{-10}\,\mathrm{RMS})\) for each mesh and field;
- nonzero local divergence reported for at least one nontrivial field (otherwise it does not demonstrate an ambiguity);
- expanded-product deviations reported, decreasing with mesh refinement when resolved. If they do not decrease, classify `INCONCLUSIVE_PRODUCT_RULE` rather than redefining the derivative.

**Do not** use \(f_0(E_n)=\Theta(\mu-E_n)\) as a smooth prefactor at T=0. Its distributional derivative includes the Fermi surface. The six fields above avoid that complication and have no hidden source-dependent energy weights.

## Equivalence-class statement

For a fixed specified smooth periodic vector field, \(Y\) and \(Y+\partial_lV_l\) are representatives of the *same integrated response*. This statement does not allow deleting arbitrary pointwise columns or redistributing **unknown spectral coefficient functions** without differentiating those functions. Write that distinction in the result.

For each tested relation, label the evidence:
- `POINTWISE_IDENTITY`, with an independent algebraic or high-accuracy numerical check;
- `INTEGRATED_DIVERGENCE_EQUIVALENCE`, including domain and smoothness assumptions;
- `NUMERICALLY_NEAR_DEPENDENT`, where no proof exists.

Do not call a small signed BZ integral a total-derivative identity unless a concrete V field has been exhibited and checked.
