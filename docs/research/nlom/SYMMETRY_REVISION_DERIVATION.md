# T001R: source symmetry and the fixed signed control

This re-derivation uses only the specified finite real-space source and its
fixed-occupation preparation. It is not a supplied geometric response formula.
The online residual values are hypotheses to check against the saved arrays;
they are not substituted for the local audit. The old T001 outcome and STOP
remain INCONCLUSIVE_ZERO_SIGNAL.

For y-outer, x-inner cell order, let R map (x,y) to (Lx-1-x,Ly-1-y), leaving
the orbital label alone. Put J=[[0,1],[-1,0]], U=R tensor J and C=UK. U is real
orthogonal. For a real traceless 2x2 matrix T, direct multiplication gives
J T J^T=-T^T. The symmetric cell matrix therefore changes sign. Reflection
reverses every directed intercell bond and exchanges T with T^T. Together these
operations give U H0* U^dagger=-H0, including the open boundaries.

The two orbital positions are opposite. Their exchange by J and reflection of
the centered cell coordinates give C X C^-1=-X and C Y C^-1=-Y. Consequently,
for a real electric waveform, C H0(t) C^-1=-H0(t), for both linear and circular
driving. This is an antiunitary spectral symmetry, beyond ordinary spinless
time reversal. It is not a claim that all time-reversal-symmetric materials
have zero circular response.

Antiunitarity changes i to -i. Using v_i=i[H0,X_i] gives C v_i C^-1=-v_i.
Thus the full straight-bond moment q({X,v_y}-{Y,v_x})/4 is C-even and traceless.
At half filling with a gap, C P0 C^-1=I-P0. Applying C to i dot(rho)=[H,rho]
changes both i and H signs, so the transformed density obeys the same equation
with complementary initial occupation. Uniqueness of unitary evolution, or
the same adiabatic continuation, implies C rho(t) C^-1=I-rho(t). Since
Tr(m rho) is real for Hermitian operators, complex conjugating its trace then
transforming both factors gives M*=Tr[m(I-rho)]=-M. Hence M=0. At order two
and zero harmonic, C rho20 C^-1=-rho20 gives the same cancellation even when
rho20 itself is nonzero. This statement assumes the source, embedding, filling
and preparation above; it does not cover a dissipative, thermal or bulk state.

For T_i(s)=T_i(0)+s t_i I/2 with t_x=.22, t_y=-.13, reflection leaves the real
scalar hopping even. Accordingly C H_s(t) C^-1=-H_-s(t), not -H_s(t).
Derive the velocity relation with the same antiunitary signs: C v_i,s C^-1
=-v_i,-s. The position oddness then gives C m_s C^-1=m_-s, provided EVERY
added scalar bond enters the magnetic derivative. Reusing the old moment
matrix would violate this source identity and define a different observable.

The paired spectra obey E_-s=-E_s, so their occupied-empty gaps coincide.
Their projectors satisfy C P_s C^-1=I-P_-s. At a common real waveform and
frequency, the evolution argument now gives C rho_s C^-1=I-rho_-s, and hence
kappa_s*=-kappa_-s. The physical-reality gate independently tests Im(kappa)=0;
the signed response gate therefore tests kappa_++kappa_-=0. No magnitude is
imposed. Real hopping still supplies the original linear-null/helicity controls.

The onsite spectral distance is sqrt(m^2+t0^2). Bounding the norm of all
traceless nearest-neighbor bonds by the sum of their coefficient magnitudes,
and the new scalar bonds by .22+.13, leaves a distance >.4835 from zero and
a gap >.967. This source-only bound is independent of the response. Actual
rank and gap are still checked. Frequencies use the +s gap for each size after
the paired-gap equality check; no frequency depends on response amplitudes.

The two prescribed signs and sizes give 48 cases. The nonzero gate is judged
on Re(kappa) for BOTH circular helicities at +s, 2x2, omega/g=.27. No other
case can authorize the reference. Only an explicit new-task prediction freeze
with true nonvacuity and Floquet authorization flags opens the 36-solve schedule.
The earlier false-authorization freeze is permanently ineligible.

The unchanged density, source, harmonic and Floquet conventions are derived
in CONSTRUCTION_DERIVATION.md and CONTACT_TERM_AUDIT.md. Only the model adapter,
task orchestration and guards are extended. No old response is regenerated,
and no geometry function, coefficient fitting or bulk interpretation enters.
