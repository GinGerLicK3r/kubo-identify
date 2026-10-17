# SOURCE_BOUNDARY — Mitscherling DC benchmark

This file intentionally contains only the source information permitted **before fitting**.

Source:
Johannes Mitscherling, *Longitudinal and anomalous Hall conductivity of a general two-band model*, Phys. Rev. B 102, 165151 (2020), DOI 10.1103/PhysRevB.102.165151.

## Permitted equations

### Matrix-basis symmetric DC conductivity — Eq. (82), specialized to xx

\[
\sigma^{xx,s}=-\pi\,\mathrm{Tr}_{\epsilon,\mathbf k}
\left[f'(\epsilon)A(\epsilon,\mathbf k)v_x(\mathbf k)A(\epsilon,\mathbf k)v_x(\mathbf k)\right].
\]

Use its momentum-resolved integrand as the supervised label.

### Spectral matrix

\[
A=-\frac{G^R-G^A}{2\pi i},
\qquad
G^{R/A}=\left[(\epsilon+\mu\pm i\Gamma)I-H\right]^{-1}.
\]

### Band spectral function — Eq. (58), feature primitive only

\[
A_n(\epsilon,\mathbf k)=
\frac{\Gamma/\pi}
{(\epsilon+\mu-E_n(\mathbf k))^2+\Gamma^2}.
\]

## Source facts allowed for motivation, not implementation shortcuts

The paper states that:

- the conductivity can be separated into intra- and interband channels;
- the symmetric interband channel is present at finite Γ and is related to the quantum metric;
- the antisymmetric interband channel is related to Berry curvature.

These statements motivate the candidate library but do not authorize use of the paper's final weighting formulas.

## Forbidden source material before return

Do not inspect or use the final explicit band/geometric formulas around Eqs. (63)–(71) during this task. Do not use any final source coefficient as a fit target or implementation test.

The online advisor will perform the answer-key comparison after the frozen return is received.
