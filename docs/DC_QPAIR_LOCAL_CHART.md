# Local chart expansion of the regulated two-field kernel

Conventions follow the finite-q orbital calculation in scripts/run_dc_kubo_qpair.py (unit positive charge and hbar, straight-bond vertex, scalar potentials, co-located orbitals, isolated bands, fixed eta). This is a generating sum in the local dipole chart, not an independently verified minimal invariant basis. For q1=s u and q2=t v put Q=s u+t v. Keep polynomials in s,t of total degree at most four. All quantities below are evaluated at the same base momentum k.

For local band blocks B, use the paper's rule
\[
 (D_i B)^{ab}=\nabla_i B^{ab}-i\sum_{c\ne a}e_i^{ac}B^{cb}
                    +i\sum_{c\ne b}B^{ac}e_i^{cb}.
\]
In a local band frame the diagonal projector seed for band b is the numerical matrix with entry one at (b,b). Call this seed I_b. The energy seed is H0=diag(epsilon). Apply D recursively, with the product rule. Scalar energy shifts use ordinary derivatives. Define
\[
 T_p(B)=\sum_{m=0}^4 (p^iD_i)^mB/m!,\qquad
 V_a(Q)=\sum_{m=0}^4 (Q^iD_i)^mD_a H_0/(m+1)! .
\]
The last factorial integrates the Peierls current along the straight segment. These two formulas follow by Taylor expansion in a fixed orbital frame followed by insertion of complete local band bases. They retain moving-endpoint terms of every differentiated edge.

For each p=s u and p=t v, and each ordered band triple alpha,beta,gamma, set E=epsilon^alpha(k+Q), M=epsilon^beta(k+p), C=epsilon^gamma(k). Expand scalar energies and f(E), f(M) to degree four. Set
\[
 W=\frac{1}{2i\eta-E+C}\left(\frac{f(C)-f(M)}{i\eta-M+C}
                           -\frac{f(M)-f(E)}{i\eta-E+M}\right).
\]
For each (m,n)=(2,0),(1,1),(0,2), the local conductivity coefficient after projection along the chosen field directions is
\[
 -\int_{BZ}\frac{d^dk}{(2\pi)^d}\sum_{p,\alpha,\beta,\gamma}
 \sum_{r,l}
 [s^{m+1}t^{n+1}]\,
 W\, V_a(Q)^{\gamma r}\, T_Q(I_\alpha)^{rl}\,T_p(I_\beta)^{l\gamma}.
\]
Coefficient extraction is ordinary finite polynomial convolution. For each scalar reciprocal use 1/(d+x)=sum_{j=0}^4 (-x)^j/d^{j+1}, with x the positive-degree part. The output is a closed product of dipoles and projected derivatives multiplied by energy and occupation jets. No finite-displacement overlap is required. The extra power in each field variable and the overall minus sign convert two scalar potentials to longitudinal electric fields. This routing specifies a pointwise integrand; another routing can differ by total momentum derivatives.

## Example of a named chart contribution

Take alpha=gamma=nu, beta=mu different from nu, p=s u. In this paragraph E,M,C and W refer to precisely these bands. The two inner overlaps first become nonzero at order st. Their product is -st times the ordered return e_v^(nu mu) e_u^(mu nu). The closing vertex at zero displacement is v_a^nu. If u=v=x this return is the band-resolved metric g_xx^(nu mu). The part where both remaining derivatives land on the scalar W contributes +v_a^nu g_xx^(nu mu) times [s^2]W, [st]W or [t^2]W, respectively. Add the exchanged ordering separately. Derivatives on the vertex or the return add other chart terms.

For example, the f''(epsilon^mu) term of [s^2]W in this ordering gives
\[
 - v_a^\nu g_{xx}^{\nu\mu}\,
 \frac{ f''(\epsilon^\mu)(v_x^\mu)^2}{2(2i\eta)}
 \left(\frac{1}{i\eta-\epsilon^\mu+\epsilon^\nu}
       +\frac{1}{i\eta-\epsilon^\nu+\epsilon^\mu}\right)
 =
 \frac{v_a^\nu (v_x^\mu)^2 f''(\epsilon^\mu)}
 {2[(\epsilon^\mu-\epsilon^\nu)^2+\eta^2]}g_{xx}^{\nu\mu}.
\]
This is one routed term in C20 before combining band sectors and integration-by-parts identities. Its exchange is in C02. It has no counterpart from differentiating the same intermediate occupation twice in C11 because that occupation depends only on s in this ordering. The complete mixed sector has additional terms. This example is neither a fitted final term nor a claim that it survives regrouping.
