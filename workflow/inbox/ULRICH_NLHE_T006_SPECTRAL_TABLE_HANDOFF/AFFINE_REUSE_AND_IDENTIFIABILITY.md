# Reusing geometry while independently varying the spectrum

## Derived transformation, not a response formula

Let a base local Hamiltonian be smooth and nondegenerate near k=0:

\[
H_b(k)=H_{b,0}+k_iJ_i+\tfrac12 k_i k_jH_{ij}.
\]

Choose scalar constants c and lambda>0, and define

\[
H'(k)=cI+\lambda[H_b(k)-c_0I].
\]

Applying H' to a base eigenvector gives

\[
H'|u_n\rangle=[c+\lambda(E_n-c_0)]|u_n\rangle.
\]

Consequently P'_n=P_n at every k, not just the center. A positive lambda preserves band ordering. All projector-derived metric, curvature and k derivatives are unchanged. Meanwhile

\[
E'_n=c+\lambda(E_n-c_0),\quad v'_n=\lambda v_n,\quad h'_n=\lambda h_n.
\]

The homogeneous powers in the task follow immediately from the definitions of each candidate tensor. Hall projection is linear and commutes with these scalar rescalings. Centering around c0=-0.25 gives exactly the requested energies from the first T004 bank, whose gap is 3.5.

This changes the Kubo resolvents and therefore generally changes every unknown coefficient. No coefficient rescaling law is assumed or supplied; new raw labels must be evaluated and the coefficients measured independently.

## Why the same bank remains identifiable

If X_b is the canonical feature matrix of the base bank and p_a is a candidate's homogeneous degree, then

\[
X'=X_b\,\operatorname{diag}(\lambda^{p_a}).
\]

The diagonal matrix is nonsingular. Therefore rank is unchanged. The column RMS scales by the same positive factor, so own-RMS-normalized conditioning is also unchanged in exact arithmetic. This prevents an accidental loss of rank when scanning energy values.

This proof concerns the hypothesis matrix, not completeness of its span for new Kubo responses. Each new spectrum still has to pass independent raw-response closure and the second-component/withheld-probe controls.

## Cached finite-step geometry and its limits

The same positive affine transformation leaves exact projectors unchanged at neighboring k. Therefore the same finite-difference stencil produces the same geometric numbers in exact arithmetic. Small floating-point eigensolver differences can remain. The task checks this with independently rediagonalized transformed probe examples before reusing the cached tensors.

Richardson combination cancels the leading h^2 error for a smooth centered stencil. This is a numerical approximation, not an exact spectral derivative or a rigorous remainder bound. Retain h and h/2 diagnostics and report residuals accordingly.

## What this design does not test

The rescaled bank explores new spectral conditions at fixed geometric families. It does not establish arbitrary geometry-family transfer. It does not learn Gamma or temperature dependence. The future 32-point spectral holdout is distinct from a fresh-geometry holdout; neither can substitute for the other.

No per-spectrum response coefficient, geometric answer, resonant denominator, or rational formula is specified in this note.
