# Reading the three sector tables

Each CSV lists all noncancelled *formal product-rule words* in one fixed expansion of the regulated longitudinal scalar-input kernel. It is not a list of independent or regression-selected invariants. It retains band selectors and words that vanish under additional identities. Directions u,v contract the two inputs; a is the measured current direction. The two input orderings are already included. The CSV coefficients include the minus sign converting scalar potentials to electric fields.

For each row multiply its rational coefficient, its phase, its scalar energy weight (below), and its ordered geometric word. Sum the row over alpha,beta,gamma and over all intermediate band indices, close on gamma, then integrate over the Brillouin zone. Bars separate matrix factors in left-to-right order. An edge e_u connects its right band to its left band and excludes equal endpoints. The diagonal eps contributes the local energy of that band. [alpha] and [beta] constrain the band at that position. D_uv e_a means the ordered projected derivative nabla_u nabla_v e_a, outermost derivative on the left. D_uv eps is an ordinary energy derivative. Thus a two-edge return with identical x directions is the resolved quantum metric; a directed three-edge cycle is the ordered dipole triangle of the draft. The tables leave such identities available for further canonicalization.

## Scalar multiplier of every row

Let C=epsilon_gamma(k), E=epsilon_alpha(k+s u+t v), M=epsilon_beta(k+p), where p=s u if first_input=u and p=t v otherwise. The weight for indices (i,j) is the normalized Taylor coefficient [s^i t^j] of
[
\frac{1}{2i\eta-E+C}
\left(\frac{f(C)-f(M)}{i\eta-M+C}-\frac{f(M)-f(E)}{i\eta-E+M}\right).
]
Here i in i eta is the imaginary unit. An explicit finite scalar rule avoids differentiating a Kubo kernel. Let E0,M0 denote the local energies and put x=E-E0 and z=M-M0. For the first fraction sum
[
\frac{x^l z^m}{(2i\eta-E_0+C)^{l+1}(i\eta-M_0+C)^{m+1}}
\left[f(C)-\sum_{n=0}^4 f^{(n)}(M_0) z^n/n!\right].
]
Subtract the sum
[
\frac{x^l(x-z)^m}{(2i\eta-E_0+C)^{l+1}(i\eta-E_0+M_0)^{m+1}}
\sum_{n=0}^4 [f^{(n)}(M_0)z^n-f^{(n)}(E_0)x^n]/n!.
]
Both sums use l,m>=0, l+m<=4. In x use local energy jets (s d_u+t d_v)^r epsilon_alpha/r! for r=1,...,4. In z use the corresponding (p dot grad)^r epsilon_beta/r!. Multiply polynomials and take the monomial specified by the row.

The full list is specific to fixed eta, isolated bands and the straight-line current vertex. Covariant derivatives on individual dipoles are ordered. Changing their order without curvature commutators can change row counts.
