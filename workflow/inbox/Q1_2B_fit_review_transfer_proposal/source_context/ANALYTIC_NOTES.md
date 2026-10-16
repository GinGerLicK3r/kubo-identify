# Analytical preparation — two-band static interband kernel to first order in q

**Status:** source transcription plus derivations; no new numerical experiment.
The labels below use e=hbar=1. There is no Lorentzian broadening parameter in this
static reduced-kernel calculation. The frequency expansion needed to reach the
kernel has already been specified by the manuscript's Eq. (12).

## 1. Fixed local representation

Let P=|u_V(k)><u_V(k)| and Q=|u_C(k)><u_C(k)|=I-P.
Let J_i(k)=partial_i H(k), Delta=epsilon_C-epsilon_V>0, and q=q_x xhat.

[Source, Eqs. (3)–(4)]

F_ij(k,q) = <u_V(k)|J_i(k+q/2)|u_C(k+q)>
            <u_C(k+q)|J_j(k+q/2)|u_V(k)>.

Equivalently F_ij=Tr[P(k) J_i(k+q/2) Q(k+q) J_j(k+q/2)].
This trace identity is an independent contraction check of the amplitude product.

[Definition adopting the local summand in source Eq. (12)]

G_ij(k,q) = F_ij(k,q)/(epsilon_V(k)-epsilon_C(k+q))^2,
K_ij(k,q) = -i [G_ij(k,q)-G_ji(k,-q)].

The lower-band momentum is anchored at k. Do NOT center the whole kernel at
k +/- q/2 or shift its integration variable: that changes a pointwise target.
Only the current operator sits at the midpoint in this representation.

K_A=(K_xy-K_yx)/2; K_S=(K_xy+K_yx)/2.

[Derived exactly from the definitions]

K_ji(k,-q)=-K_ij(k,q), so K_A is even and K_S is odd in q.
For real q and Hermitian currents, G_ji=conj(G_ij). Accordingly K_A is real and
K_S is imaginary. In particular K_S(0)=0 and K_A'(0)=0.
Retain complex values numerically so these properties can be tested.

Define the real coefficient Y=K_S'(0)/i; then K_S(q)=i q Y+O(q^3) for a smooth,
gapped model. This coefficient is NOT divided by a frequency or by q twice.
The general truncation keeps K_ij=K_ij(0)+q K_ij'(0)+O(q^2).

## 2. Direct Kubo derivative: reference path without metric input

Everything in this subsection is obtained by differentiating the preceding
amplitude/denominator expression. It does not evaluate or read g, Omega, or the
proposed coefficient combination.

At q=0, band perturbation theory gives

Q_x^eig = (P J_x Q + Q J_x P)/Delta,
epsilon_C,x = <u_C|J_x|u_C>.

The derivative of the upper projector here follows from the eigenvalue equation;
it is not the finite-difference projector derivative used to construct features.
The left P(k) stays fixed under this q derivative.

With J_i,x=partial_x partial_i H:

F'_ij = Tr[P ( (1/2) J_i,x Q J_j
              + J_i Q_x^eig J_j
              + (1/2) J_i Q J_j,x )],

G'_ij = F'_ij/Delta^2 - 2 epsilon_C,x F_ij(0)/Delta^3,
K'_ij(0) = -i (G'_ij+G'_ji),
Y_K = -(G'_xy+G'_yx).

The minus sign in the denominator derivative matters: epsilon_V-epsilon_C=-Delta.
Numerically retain Im(Y_K) before reporting Re(Y_K).

A separate finite-q check is

Y_delta = [K_S(+delta)-K_S(-delta)]/(2 i delta).

As delta decreases, Y_delta should converge to Y_K. Evaluate the two ordered
amplitude products at the actual shifted momenta; never create their values from
Y_K or from the geometric formula. Do not subtract q=0 Hall values and discard
large components before forming the exact symmetric combination.

## 3. Reorganization into geometry: an analytical check

Introduce S_i=partial_i epsilon_V+partial_i epsilon_C. In source units this is
hbar*(v_i^V+v_i^C). The manuscript's valence-band convention is

Qgeom_ij=Tr[P P_i P_j]=g_ij-i Omega_ij/2.

Differentiating the eigenvalue equation and using completeness gives

F_ij(0)=Delta^2 Qgeom_ij,
K_A(0)=-Omega_xy.

For clarity, in a locally parallel band gauge define b_i=<u_V|J_i|u_C>.
Let a_i=partial_i epsilon_V and c_i=partial_i epsilon_C.
Then

partial_x b_i = <u_V|J_i,x|u_C> + (a_i-c_i)b_x/Delta,

F'_ij = (1/2) partial_x F_ij(0)
        + [S_i b_x b_j* + S_j b_i b_x*]/(2 Delta).

Although this calculation uses a local gauge, the final products and identity
are gauge invariant. Taking the real part and differentiating the denominator:

Re(G'_ij) = (1/2) partial_x g_ij - (S_x/Delta)g_ij
            + [S_i g_xj+S_j g_ix]/(2 Delta).

Thus the q^1 coefficient for a general index pair is

K'_ij(0)/i = -partial_x g_ij
             + [2 S_x g_ij - S_i g_xj - S_j g_ix]/Delta.

For i=x, j=y:

[Derived; agrees with the printed source Eq. (14) under the fixed conventions]

Y = (S_x/Delta)g_xy - (S_y/Delta)g_xx - partial_x g_xy.

Define Phi1=(S_x/Delta)g_xy,
       Phi2=(S_y/Delta)g_xx,
       Phi3=partial_x g_xy.

The source comparison is Y_src=Phi1-Phi2-Phi3.
A LATER fit would use Y_hat=A Phi1+B Phi2+C Phi3, without fixing A,B,C.
This algebra motivates the comparison; it does not substitute for a numerical
implementation test or constitute a measured coefficient recovery.

## 4. Proposed periodic realization and controls

H_(a,b)(k)=(a sin(kx)+b sin(ky))I
          +sin(kx)sigma_x+sin(ky)sigma_y
          +(3+cos(kx)+cos(ky))sigma_z.

C0: (a,b)=(0,0); CX: (1/4,0); CY: (0,1/4).

This is a proposed realization in the paper's general two-band class, not one
of its three-band numerical models. The traceless part is the old B1 model; its
accepted implementation may be reused without changing the old experiments.

Here d0=a sin(kx)+b sin(ky), d=(sin(kx),sin(ky),3+cos(kx)+cos(ky)), r=|d|,
epsilon_V=d0-r, epsilon_C=d0+r, Delta=2r.
Since d_z>=1, r>=1. For the three controls |d0|<=1/4, so

Delta>=2, epsilon_V<=-3/4, epsilon_C>=3/4,
|epsilon_V(k)-epsilon_C(k+q)|>=3/2 for real q.

These are analytical lower bounds, not measured minima. Record actual minima.
The chemical potential mu=0 lies in a global gap; f_V=1 and f_C=0 everywhere.

J_x=a cos(kx)I+cos(kx)sigma_x-sin(kx)sigma_z,
J_y=b cos(ky)I+cos(ky)sigma_y-sin(ky)sigma_z,
J_x,x=-a sin(kx)I-sin(kx)sigma_x-cos(kx)sigma_z,
J_y,x=0.

S_x=2a cos(kx), S_y=2b cos(ky). The scalar term changes energies and diagonal
velocities but not Delta, P, Q, or any geometric quantity.

C0 isolates the derivative feature: Y0=-Phi3.
CX changes only Phi1 relative to C0: YX-Y0=Phi1_X.
CY changes only Phi2 relative to C0: YY-Y0=-Phi2_Y.

Stacking these controls makes the three-column library full rank in exact
arithmetic if Phi3_C0, Phi1_CX and Phi2_CY are each nonzero as grid vectors.
Proof: a zero linear combination on C0 first forces C=0; CX then forces A=0;
CY forces B=0. Verify the nonzero norms rather than assuming the grid samples
capture them. These are calibration controls, NOT held-out Hamiltonians.

## 5. Numerical geometry path and its separate diagnostic

On each N x N grid k_j=-pi+2*pi*j/N, h=2*pi/N, form P from numerical eigenvectors.
Set D_i P by second-order periodic centered differences. Define

g_xx_FD=(1/2)Tr[(D_x P)(D_x P)],
g_xy_FD=(1/2)Tr[(D_x P)(D_y P)],
Omega_FD=i Tr[P((D_x P)(D_y P)-(D_y P)(D_x P))],
dgxy_dx_FD=D_x(g_xy_FD).

The last derivative acts on the sampled scalar metric; it is not a derivative
of eigenvectors. It is not zeroed because its mean telescopes. Matrix products
in all traces are genuine matrix products, not elementwise squares.

Features: X_FD=(S_x*g_xy_FD/Delta, S_y*g_xx_FD/Delta, dgxy_dx_FD).
Do not replace these by the following analytic diagnostic.

For independent diagnostic geometry, use n=d/r with analytic d derivatives:

r_i=(d dot d_i)/r,
r_ij=(d_i dot d_j + d dot d_ij - r_i*r_j)/r,
n_i=d_i/r - d*r_i/r^2,
n_ij=d_ij/r - (d_i*r_j+d_j*r_i+d*r_ij)/r^2 + 2*d*r_i*r_j/r^3.

g_xx_diag=(1/4)n_x dot n_x,
g_xy_diag=(1/4)n_x dot n_y,
partial_x g_xy_diag=(1/4)(n_xx dot n_y+n_x dot n_xy),
Omega_diag=(1/2)n dot (n_x cross n_y).

For this d, d_x=(cos x,0,-sin x), d_y=(0,cos y,-sin y),
d_xx=(-sin x,0,-cos x), d_xy=0. Scalar tilts must not appear in these diagnostic
geometric expressions. They enter only S_i in the spectral factors.

For smooth gapped projectors, both the projector metric and its further centered
derivative have leading O(h^2) error. This is an asymptotic prediction, not a
promise that any chosen grid meets a numerical threshold. Numerical feature
error must be kept separate from q-differentiation error and later fitting error.

## 6. Two exact spot checks (derived, not measured)

All proposed grids include these momenta.

- CY at (kx,ky)=(0,0): Delta=10, g_xx=1/100, g_xy=0,
  partial_x g_xy=0, S_y=1/2, so Y=-1/2000.
  All three controls have Omega_xy=1/50 and K_A(0)=-1/50 here.
- C0 at (kx,ky)=(0,pi/2): partial_x g_xy=5/1156,
  so Y=-5/1156. This is a nonzero derivative-only control.

Use these to detect sign/index mistakes. They are not imposed labels.

## 7. Interpretation limits

The imaginary factor i q in K_S is retained; a real-space Fourier response can
have such a coefficient. We are not claiming dissipation from that factor alone.
The kernel in Eq. (12) is the selected local representation and is paramagnetic
and interband. The paper omits symmetric diamagnetic terms; the calculation does
not complete that physical response. No new physical term or law is claimed.
A successful three-constant fit recovers coefficients within a supplied basis;
it does not discover that basis or prove unrestricted uniqueness.
