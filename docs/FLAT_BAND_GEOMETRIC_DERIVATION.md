# Exact geometric reduction of flat-band third- and fifth-harmonic current

This derivation starts from the response equation and obtains the geometric
terms by differential identities and periodic integration by parts. It does not
fit spectral coefficients. The invariant names are chosen from geometric
identities, and their sufficiency for this response is established by exact
reduction; automatic discovery of every possible invariant is not claimed.
The resulting formulas were previously exposed by the bounded numerical pilot;
this is an analytical derivation of that candidate, not a blind rediscovery.

**Verification status, 2026-10-24:** independently executed exact symbolic
verification passed all 20 checks in task `QGEOM_FLAT_E5_ALGEBRA_20261024`.
The implementation in `src/qgeom/discovery/curve_algebra.py` uses formal
derivative variables and exact rational functions over
\(\mathbb Q(i)(r)\), where \(r=\omega/\Delta\). It verifies all five source
recurrences, five Pauli/projector geometric identities, a division-free chirality
identity, and exact integration-by-parts certificates for E3 and E5. Seven
posterior comparisons also agree with the previously exposed coefficients.
The defining certificate is `local current - geometric combination = dF/dk`;
both exact residuals are zero. This verification uses no response samples or
numerical fit. Saved evidence is
`workflow/work/QGEOM_FLAT_E5_ALGEBRA_20261024/proof-01/metrics.json`.
The accounted proof command took 2.919945 seconds. Existing numerical evidence
remains in `FLAT_BAND_HARMONIC_DISCOVERY.md` and its return packet. No claim of
publication priority is made here.

## Scope and conventions

Consider a smooth periodic one-dimensional two-band Hamiltonian

\[
H(k)=\frac{\Delta}{2}\,\mathbf n(k)\cdot\boldsymbol\sigma,
\qquad |\mathbf n(k)|=1,\qquad \Delta>0.
\]

The gap is constant, the lower band is filled, and the upper band is empty.
There is no disorder, relaxation, interaction, or finite-temperature population
derivative. The physical orbital embedding is fixed. A spatially uniform vector
potential enters through the full Peierls substitution \(H(k+A(t))\), with
\(E(t)=-\dot A(t)\) and current \(J=-\partial_kH(k+A)\). Units are
\(e=\hbar=1\), with the electron/current sign fixed by this definition.

Write the positive-frequency field as \(E_+e^{-i\omega t}\). The quantity
\(\sigma^{(j)}\) below is the coefficient of
\(E_+^j e^{-ij\omega t}\) in the leading highest-harmonic current; no factorial
is included. These are not mixed-frequency Kerr or DC coefficients. We work in
the clean off-resonant regime \(0<5\omega<\Delta\). The bracket
\(\langle f\rangle\) denotes the normalized periodic Brillouin-zone integral.

The occupied projector and the geometric scalars are

\[
P=\frac{I-\mathbf n\cdot\boldsymbol\sigma}{2},\quad
g=\frac12\operatorname{Tr}(P'^2),\quad
Q=\frac12\operatorname{Tr}(P''^2),\quad
R=\frac12\operatorname{Tr}(P'''^2),\quad
C=\operatorname{Im}\operatorname{Tr}(P'P''P''').
\]

Primes mean derivatives with respect to the fixed physical momentum coordinate.
The sign of \(C\) here belongs to the occupied projector convention above.
Define \(D_j=\Delta^2-j^2\omega^2\).

## Removing explicit Peierls contacts without dropping them

Let \(\rho(k,t)\) obey the original velocity-gauge equation

\[
\partial_t\rho(k,t)=-i[H(k+A(t)),\rho(k,t)].
\]

Introduce \(q=k+A(t)\) and \(S(q,t)=\rho(q-A(t),t)\). The chain rule gives

\[
\partial_tS(q,t)=-i[H(q),S(q,t)]+E(t)\partial_qS(q,t).
\]

The filled-band integrated current is exactly

\[
\langle J(t)\rangle=-\left\langle
\operatorname{Tr}\big(H'(q)S(q,t)\big)\right\rangle_q.
\]

The shift of a full periodic integration domain is legitimate, and its Jacobian
is one. Thus the contact terms from expanding \(H(k+A)\) and \(H'(k+A)\) have
been reorganized by an exact change of variables; none have been omitted. This
equivalence concerns the integrated current. The integrands at fixed original
\(k\) are related by the shift and are not claimed to agree term by term.

Expanding the coefficient of each highest harmonic gives

\[
(j\omega-\operatorname{ad}_H)\rho_j=i\partial_k\rho_{j-1},
\qquad \rho_0=P.
\tag{1}
\]

For \(j>0\), \(\operatorname{Tr}\rho_j=0\). Set
\(\rho_j=\mathbf s_j\cdot\boldsymbol\sigma/2\) and \(\mathbf s_0=-\mathbf n\).
Pauli multiplication converts (1) into

\[
(j\omega I-i\Delta\,\mathbf n\times)\mathbf s_j
=i\partial_k\mathbf s_{j-1}.
\tag{2}
\]

The longitudinal eigenspace of this operator has eigenvalue \(j\omega\),
while its transverse inverse produces \(D_j\). These spectral factors are
derived from the Liouvillian, not inferred from response samples.

There is also a direct algebraic reason why the energy factors need not be
guessed. For a two-band Hamiltonian, the commutator superoperator
\(\mathcal L=\operatorname{ad}_H\) satisfies
\[
\mathcal L^3=\Delta^2\mathcal L,
\qquad
(z-\mathcal L)^{-1}
=\frac{I}{z}+\frac{z\mathcal L+\mathcal L^2}{z(z^2-\Delta^2)}.
\]
Multiplying the second expression by \(z-\mathcal L\) leaves
\(I-\mathcal L/z+(z^2\mathcal L-\mathcal L^3)/[z(z^2-\Delta^2)]=I\).
Thus the spectral denominator follows from a finite algebraic identity.
This holds pointwise for a dispersive gap as well, but then momentum
derivatives also act on \(\Delta(k)\); the flat-band integrated formula below
cannot simply be reused unchanged.

## Moving-frame recurrence

Where \(v=|\mathbf n'|>0\), take the oriented frame

\[
\mathbf t=\mathbf n'/v,\qquad \mathbf b=\mathbf n\times\mathbf t,
\qquad
\mathbf n'=v\mathbf t,\quad
\mathbf t'=-v\mathbf n+u\mathbf b,\quad
\mathbf b'=-u\mathbf t.
\tag{3}
\]

Here \(u=v\kappa_g\), where \(\kappa_g\) is the signed geodesic curvature of
the curve on the unit Bloch sphere. Expand
\(\mathbf s_j=a_j\mathbf n+\beta_j\mathbf t+\gamma_j\mathbf b\).
For a given order define derivative components

\[
\mathcal L_j=a_j'-v\beta_j,\qquad
\mathcal T_j=\beta_j'+va_j-u\gamma_j,\qquad
\mathcal B_j=\gamma_j'+u\beta_j.
\]

Equation (2) has the exact solution

\[
a_j=\frac{i\mathcal L_{j-1}}{j\omega},\qquad
\beta_j=\frac{-ij\omega\mathcal T_{j-1}-\Delta\mathcal B_{j-1}}{D_j},
\qquad
\gamma_j=\frac{\Delta\mathcal T_{j-1}-ij\omega\mathcal B_{j-1}}{D_j},
\tag{4}
\]

starting from \((a_0,\beta_0,\gamma_0)=(-1,0,0)\). The current is

\[
\sigma^{(j)}=-\frac{\Delta}{2}\langle v\beta_j\rangle.
\tag{5}
\]

The frame is only an intermediate local construction. The final formulas use
polynomial projector derivatives. To include stationary points \(v=0\),
approximate the smooth periodic curve in a sufficiently high derivative norm
by regular curves (immersions), apply the integrated identity to each regular
curve, and take the limit. The projector expressions and the off-resonant
source response are continuous in those jets. This argument does not require
the moving-frame boundary primitive itself to remain regular at a stationary
point, and avoids assuming that a possibly singular primitive has no jump.

## First and third orders

The first recurrence yields

\[
a_1=0,\qquad \beta_1=\frac{i\omega v}{D_1},\qquad
\gamma_1=-\frac{\Delta v}{D_1},
\qquad
\sigma^{(1)}=-\frac{2i\Delta\omega}{D_1}\langle g\rangle.
\]

For the next order,

\[
a_2=\frac{v^2}{2D_1},\qquad
\beta_2=\frac{(\Delta^2+2\omega^2)v'-3i\Delta\omega uv}{D_1D_2},
\qquad
\gamma_2=\frac{3i\Delta\omega v'+(\Delta^2+2\omega^2)uv}{D_1D_2}.
\]

For compact third-order expressions define

\[
X=\Delta^2,\quad W=\omega^2,\quad
L=v''-u^2v,\quad M=u'v+2uv',\quad K_3=D_1D_2D_3.
\]

Then

\[
a_3=\frac{D_3[-2i\omega vv'-\Delta uv^2]}{K_3},
\]
\[
\beta_3=\frac{-6i\omega(X+W)L-\Delta(X+11W)M
-\tfrac32i\omega D_2v^3}{K_3},
\]
\[
\gamma_3=\frac{\Delta(X+11W)L-6i\omega(X+W)M
+\tfrac12\Delta D_2v^3}{K_3}.
\tag{6}
\]

The real part of the third-order integrated current vanishes because
\(vM=(uv^2)'\). For its imaginary part use
\(\langle vv''\rangle=-\langle(v')^2\rangle\) and

\[
g=\frac{v^2}{4},\qquad
4Q=v^4+(v')^2+u^2v^2.
\tag{7}
\]

This gives the exact geometric decomposition

\[
\boxed{\displaystyle
\sigma^{(3)}=\frac{12i\Delta\omega}{D_1D_2D_3}
\left[5\Delta^2\langle g^2\rangle
-(\Delta^2+\omega^2)\langle Q\rangle\right].}
\tag{8}
\]

## Fifth order: two recurrence steps followed by integration by parts

It is unnecessary to print every fourth- and fifth-order density component.
Apply (4) twice to (5), moving derivatives from the fourth-order components onto
their prefactors by periodic integration by parts. Put

\[
A=X+20W,\qquad B=9\Delta\omega,\qquad
C_4=\frac54D_4,\qquad F=-\frac32X+60W.
\]

The resulting identity is

\[
\begin{aligned}
\sigma^{(5)}=-\frac{\Delta}{2D_4D_5}\Big\langle&
(Fvv'+iBuv^2)a_3\\
&+(-AL-iBM-C_4v^3)\beta_3
+(iBL-AM)\gamma_3\Big\rangle.
\end{aligned}
\tag{9}
\]

For a direct check of the first integration step, before substituting order four
the integrand is

\[
\sigma^{(5)}=-\frac{\Delta}{2D_5}
\left\langle
(5i\omega v'-\Delta uv)\beta_4
+(\Delta v'+5i\omega uv)\gamma_4
-5i\omega v^2a_4
\right\rangle .
\]

Substitution of (4) for order four and a second integration by parts produces
(9). This provides a short auditable route from the source recurrence to E5.

Let \(N\) be \(K_3\) times the integrand inside the bracket of (9), so that
\(\sigma^{(5)}=-\Delta\langle N\rangle/(2D_1D_2D_3D_4D_5)\). Substituting
(6), define \(Z=X^2+15XW+8W^2\). Before the final geometric reduction,

\[
\begin{aligned}
\frac{\operatorname{Im}N}{\omega}={}&
15Z(L^2+M^2)
+\frac32(9X^2-71XW-160W^2)v^3L\\
&+\frac{15}{8}D_2D_4v^6
+3(X-40W)D_3v^2(v')^2-9XD_3u^2v^4.
\end{aligned}
\tag{10}
\]

The real part is

\[
\operatorname{Re}N=
\frac{3\Delta}{2}(X-28W)D_3uv^3v'
+\frac{3\Delta}{4}(X^2-37XW-168W^2)Mv^3.
\tag{11}
\]

All required geometric and integration-by-parts identities are

\[
4R=9v^2(v')^2+(L-v^3)^2+M^2,
\qquad g'=\frac12vv',
\]
\[
\langle v^3L\rangle=-3\langle v^2(v')^2\rangle
-\langle u^2v^4\rangle,
\qquad
\langle Mv^3\rangle=-2\langle uv^3v'\rangle,
\]
\[
v^2(v')^2+u^2v^4=16gQ-v^6,
\qquad v^6=64g^3,\qquad v^2(v')^2=4(g')^2,
\]
\[
C=-\frac14\mathbf n'\cdot(\mathbf n''\times\mathbf n''')
=\frac{uv^3v'-u'v^4}{4},
\qquad \langle C\rangle=\frac54\langle uv^3v'\rangle.
\tag{12}
\]

They follow from (3), the Pauli trace identity
\(\operatorname{Tr}[(\mathbf a\cdot\sigma)(\mathbf b\cdot\sigma)
(\mathbf c\cdot\sigma)]=2i\mathbf a\cdot(\mathbf b\times\mathbf c)\), and
periodicity. In particular the sign in the chirality formula uses all three
minus signs from derivatives of the occupied projector.

Equations (10)--(12) yield

\[
\begin{aligned}
\frac{\operatorname{Im}\langle N\rangle}{\omega}=60\Big[
42X^2\langle g^3\rangle
-14X(X+5W)\langle gQ\rangle
-14X(X+14W)\langle(g')^2\rangle
+Z\langle R\rangle\Big],
\end{aligned}
\]
\[
\operatorname{Re}\langle N\rangle
=630\Delta W^2\langle uv^3v'\rangle
=504\Delta W^2\langle C\rangle.
\]

Therefore the exact fifth-harmonic decomposition is

\[
\boxed{\begin{aligned}
\sigma^{(5)}={}&-
\frac{30i\Delta\omega}{D_1D_2D_3D_4D_5}
\Big[
42\Delta^4\langle g^3\rangle
-14\Delta^2(\Delta^2+5\omega^2)\langle gQ\rangle\\
&\hspace{20mm}
-14\Delta^2(\Delta^2+14\omega^2)\langle(g')^2\rangle
+(\Delta^4+15\Delta^2\omega^2+8\omega^4)\langle R\rangle
\Big]\\
&-\frac{252\Delta^2\omega^4}{D_1D_2D_3D_4D_5}\langle C\rangle.
\end{aligned}}
\tag{13}
\]

## Geometric meaning of the extra fifth-order structures

Equation (7) can be written

\[
Q=\frac{v^4(1+\kappa_g^2)+(v')^2}{4}.
\]

The metric measures the squared speed along the Bloch-sphere curve, and
\((g')^2\) measures its variation with the physical momentum coordinate. The
chirality has the particularly simple pointwise form

\[
\boxed{\displaystyle
C=-\frac{v^5}{4}\partial_k\kappa_g
=-\frac{v^6}{4}\partial_s\kappa_g,}
\tag{14}
\]

where \(s\) is arc length. It measures variation of signed geodesic curvature,
not merely nonzero curvature. Circular helices have constant speed and constant
geodesic curvature, so both new contributions vanish for them. More generally,
constant speed forces the integrated chirality to vanish, even though its local
density can be nonzero. Equations (13)--(14) explain why a helix-only experiment
cannot identify the full general-texture formula.

These statements concern geometry in the fixed physical momentum coordinate.
A reparameterization of a Bloch-sphere curve need not represent the same
Hamiltonian response, because it changes how the electric field transports
states in momentum space.

## How this generates a geometric basis instead of guessing one

The recurrence adds one momentum derivative per field order, and the current
adds one more. Consequently E3 and E5 produce differential expressions of total
derivative weights four and six. Pauli multiplication reduces every two-band
matrix word to scalar products and scalar triple products. Equivalent projector
relations follow by differentiating \(P^2=P\); in the vector representation they
follow by differentiating \(\mathbf n^2=1\). Periodic integration then identifies
expressions that differ by a total derivative.

In this calculation, those identities reduce the actual E3 expression to
\(\langle g^2\rangle,\langle Q\rangle\), and the actual E5 expression to
\(\langle g^3\rangle,\langle gQ\rangle,\langle(g')^2\rangle,
\langle R\rangle,\langle C\rangle\). The reduction derives the required response
structures and their spectral coefficients from the source equation. It is not
a claim that a general automated classification of arbitrary-order invariants
has been implemented, nor a claim that the same small basis suffices for
dispersive bands, multiple spatial directions, or other observables.

The current symbolic implementation generates the moving-frame response
polynomial and reduces it modulo all total derivatives of the preceding
weight. At weight six it considers 65 formal monomials and 36 independent
total-derivative relations. The five named geometric structures have rank
five in the quotient and exactly span this response. The full formal quotient
has dimension 29, so this is not a claim that every polynomial in arbitrary
frame functions has only five invariants. Saved certificates verify equality
before integration up to the displayed boundary term.

A broader implementation can enumerate projector derivative words for other
responses before carrying out the same reductions. Machine learning can then
test transfer, identify redundant structures, or compress unknown scalar
functions; it need not guess the geometric content of this flat-band example.
