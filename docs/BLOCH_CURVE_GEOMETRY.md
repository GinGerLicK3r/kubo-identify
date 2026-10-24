# Geometry first: decomposing a two-band optical response

This note derives geometric building blocks from the map from momentum to an
occupied state. The purpose is to generate and reduce the response dictionary
using differential geometry and algebra, before asking a regression to determine
spectral coefficients. It does not infer geometry from a literature search or
claim that numerical agreement proves an identity.

The setting is the existing one-dimensional flat two-band model

\[
H(k)=\frac{\Delta}{2}\mathbf n(k)\cdot\boldsymbol\sigma,
\qquad |\mathbf n|=1,\qquad
P(k)=\frac{I-\mathbf n(k)\cdot\boldsymbol\sigma}{2}.
\]

The prime denotes a derivative with respect to the physical crystal momentum
\(k\). The occupied projector defines a curve on the Bloch sphere. Its shape,
and the speed with which momentum traverses it, provide a geometric description
of the Hamiltonian eigenstates. The energy gap is a separate spectral variable.

## 1. Start from a curve, not a list of guessed functions

On a segment where \(v=|\mathbf n'|>0\), introduce the orthonormal frame

\[
\mathbf t=\frac{\mathbf n'}{v},\qquad
\mathbf b=\mathbf n\times\mathbf t.
\]

Here \(v\) is the speed of the Bloch-sphere curve. Its signed geodesic curvature
\(\kappa\), measured on the **unit** Bloch sphere, is defined by

\[
\boxed{
\mathbf n'=v\mathbf t,\qquad
\mathbf t'=-v\mathbf n+v\kappa\mathbf b,\qquad
\mathbf b'=-v\kappa\mathbf t.}
\]

The radial term in \(\mathbf t'\) is forced by the sphere. The term proportional
to \(\kappa\) measures how the curve bends away from a great circle. It is not
determined by the speed. The quantum metric uses a sphere metric scaled by
\(1/4\); the convention above keeps \(\kappa\) explicitly tied to the unit
Bloch sphere to avoid a curvature-normalization ambiguity.

Differentiate these three equations rather than inventing higher geometric
features:

\[
\boxed{\mathbf n''=-v^2\mathbf n+v'\mathbf t+v^2\kappa\mathbf b,}
\]

\[
\boxed{\mathbf n'''=-3vv'\mathbf n+
\left[v''-v^3(1+\kappa^2)\right]\mathbf t+
\left[3vv'\kappa+v^2\kappa'\right]\mathbf b.}
\]

These expressions separate radial curvature, variation of speed, and bending
within the sphere. They follow solely from \(|\mathbf n|^2=1\), orthogonality
of the frame, and differentiation.

## 2. The projector invariants acquire a geometric meaning

The Pauli identities

\[
\operatorname{Tr}[(\mathbf a\cdot\sigma)(\mathbf b\cdot\sigma)]
=2\mathbf a\cdot\mathbf b,
\]

\[
\operatorname{Tr}[(\mathbf a\cdot\sigma)(\mathbf b\cdot\sigma)
(\mathbf c\cdot\sigma)]
=2i\mathbf a\cdot(\mathbf b\times\mathbf c)
\]

convert the projector definitions into ordinary curve invariants:

\[
g=\tfrac12\operatorname{Tr}(P'^2)=\frac{v^2}{4},\qquad
g'=\operatorname{Tr}(P'P'')=\frac{vv'}2,
\]

\[
\boxed{Q=\tfrac12\operatorname{Tr}(P''^2)
=\frac{v'^2+v^4(1+\kappa^2)}4,}
\]

\[
\boxed{
R=\tfrac12\operatorname{Tr}(P'''^2)
=\frac{9v^2v'^2+[v''-v^3(1+\kappa^2)]^2+
[3vv'\kappa+v^2\kappa']^2}{4}.}
\]

In particular,

\[
\boxed{Q=4g^2+\frac{g'^2}{4g}+4g^2\kappa^2\quad (g>0).}
\]

The first contribution is forced by the curvature of the Bloch sphere. The
second is determined by variation of the metric. The third contains the
geodesic bending of the curve, which the one-dimensional metric does not fix.
Thus two textures can share the energy spectrum and the local metric while
having different \(Q\), \(R\), and optical responses. Equality of local metric
does not assert equality of Berry holonomy or of all geometric data.

At stationary points of the curve, \(v=0\), this moving frame can be undefined.
The polynomial projector expressions for \(g,Q,R\) remain regular. They are
the appropriate implementation and the global definitions; the divided
expressions explain their meaning on regular segments.

## 3. Chirality reduces to a metric-gradient coupling

For the occupied-band convention above,

\[
\chi=\operatorname{ImTr}(P'P''P''')
=-\frac14\mathbf n'\cdot(\mathbf n''\times\mathbf n''').
\]

Using the frame components, the scalar triple product is \(v^5\kappa'\).
Therefore

\[
\boxed{\chi=-\frac14v^5\kappa'.}
\]

For a smooth periodic curve with \(v>0\), integration by parts gives

\[
\boxed{\langle\chi\rangle=\frac54\langle v^4v'\kappa\rangle,}
\qquad
\langle f\rangle=\frac{1}{2\pi}\int_{-\pi}^{\pi}f(k)\,dk.
\]

Constant speed makes this integrated term vanish, even when \(\kappa\) varies.
A nonzero contribution requires a correlation between variation of the speed
and signed bending. This explains why a constant-speed helix cannot identify
this response sector.

A version without division by speed is better for general curves. Define

\[
T=\mathbf n\cdot(\mathbf n'\times\mathbf n'')=v^3\kappa.
\]

Differentiating and using the unit-vector constraints gives

\[
\boxed{\chi=-gT'+\frac32g'T,
\qquad \langle\chi\rangle=\frac52\langle g'T\rangle.}
\]

Both sides are polynomial in \(\mathbf n\) and its derivatives, so the
identity also applies at points with \(g=0\). Equivalently, define

\[
\tau=\operatorname{ImTr}(PP'P'')=-\frac T4.
\]

Then

\[
\boxed{\chi=4g\tau'-6g'\tau,
\qquad \langle\chi\rangle=-10\langle g'\tau\rangle.}
\]

The fifth-order chirality feature can therefore be replaced by a
metric-gradient times signed bending-density feature after integration. They
are two representations of the same integrated quantity, not two independent
columns for a regression.

## 4. Connection coefficients are not the missing curvature

The induced one-dimensional metric is \(g(k)\,dk^2\). Its Levi-Civita
connection coefficient is

\[
\Gamma^k_{kk}=\frac{g'}{2g}=\frac{v'}v.
\]

This coefficient removes the apparent tangential acceleration caused by
nonuniform traversal speed. Projecting into the tangent plane of the sphere
and subtracting this connection gives

\[
\boxed{\mathbf n''+v^2\mathbf n-\Gamma^k_{kk}\mathbf n'
=v^2\kappa\mathbf b.}
\]

The right-hand side is the normal bending of the curve **within** the sphere.
It is the geometric information missing from the induced metric and its
connection. A one-dimensional Riemannian manifold has no intrinsic Riemann
curvature, but its embedding as a curve can still bend. Confusing the
Christoffel coefficient with \(\kappa\) would erase precisely this distinction.

One may use arc length to simplify a geometric proof. One cannot silently
replace physical momentum by arc length in the optical calculation:
\(H(k+A)\) fixes how the external field traverses the curve. A nonlinear
reparameterization changes that coupling unless all associated operators are
transformed too. Speed variation is therefore physical information in this
fixed-coupling problem.

The occupied-eigenvector phase leaves \(P\) and these expressions unchanged.
A constant orbital unitary is also harmless. A momentum-dependent change of
orbital basis requires transforming the position/current connection; plain
derivatives of a transformed \(P\) alone do not implement that change.
Complex conjugation reflects the Bloch sphere and flips the signed quantities
\(\kappa,T,\tau,\chi\), while preserving the norm-based quantities.

## 5. An immediate reinterpretation of the third harmonic

The saved numerical pilot found a candidate third-harmonic bracket
\(5\langle g^2\rangle-(1+r^2)\langle Q\rangle\), where
\(r=\omega/\Delta\). Geometry rewrites its integrand exactly as

\[
\boxed{
5g^2-(1+r^2)Q
=\frac{v^4}{16}\left[1-4r^2-4(1+r^2)\kappa^2\right]
-\frac{1+r^2}{4}v'^2.}
\]

This separates a constant-speed great-circle contribution, a bending
contribution, and a nonuniform-speed contribution. It explains why a
metric-power-only ansatz can fail, without interpreting every extra fitted
column as an unrelated correction.

This identity proves the equivalence of the geometric representations. It
does not prove the response's spectral prefactor or the coefficients in the
saved candidate; those require reduction of the microscopic response itself.
That separate calculation has now been performed with exact certificates in
[the E3/E5 algebraic derivation](FLAT_BAND_GEOMETRIC_DERIVATION.md).

## 6. How to generate a dictionary before fitting

The useful sequence is geometry, algebraic reduction, and then coefficient
determination:

1. Write the microscopic response as traces of projectors and their
   derivatives, retaining its spectral resolvents separately.
2. Use \(P^2=P\), its differentiated identities, and Pauli multiplication to
   express the two-band traces as dot products and scalar triple products of
   \(\mathbf n\) and its derivatives.
3. Use derivatives of \(\mathbf n\cdot\mathbf n=1\) and the moving frame to
   remove dependent structures. Organize the remaining terms by derivative
   weight and reflection parity.
4. For a BZ-integrated target, quotient by periodic total derivatives. For
   example, \(\langle\mathbf n'\cdot\mathbf n'''\rangle
   =-\langle|\mathbf n''|^2\rangle\),
   \(\langle g g''\rangle=-\langle(g')^2\rangle\), and the chirality identity
   above remove redundant features.
5. Determine the spectral coefficients by reducing the microscopic response
   algebraically. Regression can check the resulting identity or determine
   still-unknown coefficients within a basis whose geometric meaning and
   independence have already been analyzed.

At derivative weight four, the familiar integrated candidates are
\(\langle g^2\rangle\) and \(\langle Q\rangle\). At weight six, the saved
pilot used \(\langle g^3\rangle,\langle gQ\rangle,
\langle(g')^2\rangle,\langle R\rangle\) and the odd quantity
\(\langle\chi\rangle\). The equations in this note explain their content and
some exact reductions; a claim of complete or minimal spanning sets still
requires enumerating and reducing all structures allowed in the microscopic
response. Finite-sample fit accuracy alone cannot provide that proof.

No numerical calculation or fitting is needed for the identities in this
note. The earlier pilot's evidence and its reported limitations are preserved
in [the saved discovery report](FLAT_BAND_HARMONIC_DISCOVERY.md).
