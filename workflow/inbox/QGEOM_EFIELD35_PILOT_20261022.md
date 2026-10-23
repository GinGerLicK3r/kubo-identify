# QGEOM_EFIELD35_PILOT_20261022 v1.0

User authorization: "lets do electric field order, go high order"; clarified
"Third- and fifth-harmonic optical current (recommended)". This supersedes prior
closed-task no-next-task wording for this new bounded pilot only.

Milestone: implement and validate clean leading third-/fifth-harmonic optical
current of explicit complete periodic two-band Peierls models. This is the
microscopic label/calibration prerequisite for subsequent geometry discovery.

Define H_A=H(k+A), j_A=-partial_k H_A, A=a exp(-iwt)+a* exp(iwt), E+=i w a.
Use natural units |e|=hbar=lattice spacing=1, spin one, T=0 lower-band filling,
fixed co-located internal components and adiabatic periodic preparation.
For H_r=partial_k^r H/r!, rho_0=P_occ:
(n w-ad_H0)rho_n=sum_{r=1}^n [H_r,rho_{n-r}].
J_n=-sum_{r=0}^n Tr[(partial_k^(r+1)H/r!)rho_{n-r}], sigma_n=J_n/(i w)^n.
Use n=1..5 and derivatives through six; no factorial is inserted afterward.

Config freezes exact three models, frequencies .22/.31, anchors .37/-.83,
BZ grids 32/64, finite amplitudes .06/.04/.02, Floquet truncations 7/128 and
9/192, all gates before execution. Use orbital Liouvillian, independent
entrywise and direct finite-field Floquet routes. Check density trace/purity,
equations, constant unitary covariance, energy origin, contact terms, inversion,
static filled-band current, spectral gaps and nonzero third/fifth signals.
Save actual errors and all failed attempts; stop on a failed required check.
One diagnosed implementation repair is allowed; never adjust frozen gates.

Reuse all historical results without replay. No existing attempt of this new
response pilot was found. No LASSO/neural training, general dataset generation,
DC transport, disorder extension, mixed-frequency susceptibility or q expansion.

Task cap 60 seconds, command cap 25 seconds, CPU two threads and one numerical
worker; within remaining 63.260260799799655 of unchanged 1200-second project
ceiling. Read-only/code-writing agents do not run numerical commands. All
scientific/test execution uses the accounted existing runner. No dependency
installation. Keep previous source and closed scientific states unchanged.

Return report, machine-readable metrics, raw arrays, scientific code, tests,
actual reproduction commands, versions/config/hashes, state and cumulative
ledger, and a plot only with the already installed dependency. Close this pilot
for review; no automatic next task, publication or push.
