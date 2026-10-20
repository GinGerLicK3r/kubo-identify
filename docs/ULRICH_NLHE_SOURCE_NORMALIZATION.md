# ULRICH_NLHE_KUBO_T001: source-normalization gate

G0 decision: PASS_PROVISIONAL_UNIT_INTEGRAL, before scientific implementation.
This is an explicitly chosen source convention, not a claimed publisher erratum.

## Verified source and restricted access

Ulrich et al., DOI 10.1103/4z8z-4kch, arXiv:2506.17386.
Official source downloaded from https://arxiv.org/src/2506.17386 and the PDF
from https://arxiv.org/pdf/2506.17386. The archive's top-level file is
main_arxiv_v2.tex. Archive SHA256:
094b8551cab92dd03ba6f7cd492d987a18c20dd92dc6538555918ec47b8fcfd3.
TeX SHA256:
6886e41dc48e87330f87dda4f76356f3bbdc31a45311a5bb024165380198ee86.
PDF SHA256:
5717ef1084725b6f76acd87e3ec66c869b09d9451ace6a27517dc85e672b871e.

Opened formula spans: main Eq. (1), main Eq. (2) (TeX label
eq:KeldyshResultMain), supplemental S1 (suppeq:KeldyshResultMain), and only
the spectral-density definition S8. S8 was visually verified in a restricted
crop of PDF page 11, coordinates (35,548,575,599) points. No main Eq. (4),
Table I, or geometric formula was opened or used. A TeX label-name inventory
and neighboring prose after the two raw equations were encountered; the latter
mentions geometric terminology and a comparison to other literature, but no
geometric formula or coefficient was read. This exposure is logged, not hidden.
The entire downloaded paper is quarantined outside the production source.

## Microscopic equation and sign

The actual Eq. (2) and S1 agree on the ordered expression

\[
 -{e^3\over\hbar}\int [dk]\,d\epsilon\, f'(\epsilon)
 \operatorname{Re}\operatorname{tr}\{A H_a\partial_\epsilon G^R
 [H_bG^RH_c+\tfrac12 H_{bc}+(b\leftrightarrow c)]\}.
\]

G^R=[(epsilon+mu+i Gamma)I-H]^-1, Gamma>0. Differentiating the inverse gives
partial_epsilon G^R=-G^R G^R. For b=c=x, exchange makes the bracket
2 H_x G^R H_x+H_xx. At T=0, f'=-delta(epsilon), so the label is the real trace
at epsilon=0, with no additional overall minus sign beyond the derivative -GR^2.
The source's second-order tensor convention is kept; no extra factorial is added.

## Competing spectral definitions

The main/S1 following definitions print A=-pi Im G^R. S8 instead explicitly gives

\[
 A_n(\epsilon)=-{G_n^R-G_n^A\over2\pi i}
   ={\Gamma\over\pi[\Gamma^2+(\epsilon-E_n)^2]}.
\]

Integrating the scalar expression with y=(epsilon-E_n)/Gamma gives
pi^-1 integral dy/(1+y^2)=1. Thus the operator version is
A=-(GR-GA)/(2 pi i)=-Im(GR)/pi, with Im understood as the Hermitian
anti-Hermitian part, not elementwise imaginary entries of an off-diagonal matrix.
The literal printed main convention is pi^2 times this unit-integral matrix.

This handoff explicitly authorizes unit_integral as its provisional primary
convention. The original -e^3/hbar raw prefactor is preserved. No other allowed
source span inspected here provides a compensating pi^-2 factor or resolves
the inconsistent typography. Accordingly the implemented labels are conditional
on the documented S8 convention; they are not asserted to reproduce the literal
main-text spectral definition. A numerical diagnostic will separately report
the pi^2 scaling, rather than fitting a rescaling to a response answer.

## Scope of the gate

This verifies an input normalization and the starting operator expression, not
an independent Keldysh derivation, a disorder-complete response, a lifetime
expansion or the withheld geometric answer. Numerical covariance and independent
resolvent checks will test the implementation only. If an incompatible extra
prefactor is later verified, this normalization must be reviewed before reuse.
