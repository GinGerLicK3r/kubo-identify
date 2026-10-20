# Construction checked before production labels

Source: the user-forwarded MICROSCOPIC_CONSTRUCTION.md, not a geometric answer
from a paper. q=-1, hbar=1, pointlike spinless orbitals, fixed straight paths.

For a path r_b+t(r_a-r_b), the symmetric-gauge line integral is
B(x_b y_a-y_b x_a)/2. Thus -dH_ab/dB is
i q (x_a y_b-y_a x_b) H_ab/2. Antisymmetry of the real area factor and
Hermiticity of H imply Hermiticity of m. Since v_i=i[H,X_i], direct expansion
of q({X,v_y}-{Y,v_x})/4 gives this same matrix, including intracell bonds.
The two implementations share H and positions but neither uses the other's m.

With H(t)=H+E0(V+ exp(-i wt)+V- exp(+i wt)), i d_t produces +s w on
the s Fourier component. Coefficient matching gives
(s w-ad_H) rho_s=[V_s,P]. Here V+=(Dx+i h Dy)/2, Dx=-qX,
Dy=-qY; for linear x use Dx/2. The real drive is twice the real part of
V+ exp(-i wt); there is no extra factorial in the density coefficients.

At second order, matching the constant Fourier component gives
-[H,rho20]=[V+,rho-]+[V-,rho+]=S0. Matching rho(t)^2=rho(t) gives
P rho20+rho20 P+K0=rho20, K0=rho+rho-+rho-rho+.
Sandwiching with P and Q fixes P rho20 P=-P K0 P and Q rho20 Q=Q K0 Q.
The remaining cross blocks satisfy -[H,rho20]_cross=S0_cross.
In the eigenbasis these are -S0_mn/(E_m-E_n), only for unequal occupation.
Equal-occupation degeneracies do not require division by zero.

The primary implementation uses the existing nonzero-frequency Liouvillian.
If the full resolvent has a same-occupation resonance, it uses the orbital-space
cross-sector projector C(Z)=PZQ+QZP. The invertible operator on full matrix
space is w C-C ad_H C+(I-C); its RHS is C(S). The complement is pinned to zero,
not damped. At zero output this same projected matrix solve fixes cross blocks;
idempotency supplies both diagonal blocks. The independent Lehmann route
instead divides individual eigenbasis entries and never consumes primary rho.
Full residuals, including same-occupation blocks, are tested without imposing
symmetry on the computed result. The old zero-frequency solver guard is intact.

Preparation is fixed occupied-subspace adiabatic continuation of the T=0 gapped
projector, not a thermal or dissipative state. The response is
kappa=Tr(m rho20), Mbar(E0)-M0=E0^2 kappa+O(E0^4).
The trace includes all occupied particles; area Lx*Ly is separately reported.

For Floquet u(t)=sum_m u_m exp(-im wt), -i d_t u_m=-m w u_m.
Consequently (H-i d_t)_mn=(H-m w I)delta_mn+E0 V+ delta_(m,n+1)
+E0 V- delta_(m,n-1). This fixes both diagonal and offdiagonal signs before
labels. Track a single central replica per initial state/subspace by central
overlaps; occupy initial P continuations, never quasienergy signs. In a degenerate
initial group use its projector and singular values, not individual band labels.
The period average is sum_m Tr(m u_m u_m^dagger) over occupied continuations.
It receives H, drive, moment, filling and amplitude only, no perturbative answer.

Even-in-field differences use both signs, divided by 2 E0^2. The two Richardson
estimates (4R(A/2)-R(A))/3 and (4R(A/4)-R(A/2))/3 remove the leading A^2
error in R. Both cutoffs and all amplitudes remain; no value is selected for
agreement. The perturbative prediction file must be frozen first.

An origin shift gives m'=m-q(ax vy-ay vx)/2. V changes by a scalar identity,
so its commutator source and density are unchanged. Independently checking
qTr(v_i rho20)=0 makes the DC total moment origin invariant. Constant basis
rotations transform every operator and projector. Neither is a full bulk
electromagnetic Ward-identity test. For the real source H*=H and m*=-m;
linear nulls and helicity reversal are tested consequences, not enforced outputs.
