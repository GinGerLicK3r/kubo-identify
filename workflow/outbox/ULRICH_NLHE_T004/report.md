# ULRICH_NLHE_T004 v1.0 — Pointwise identifiability and BZ equivalence audit

**Outcome: UNDERDETERMINED_BASIS.** The prescribed 19 Hall-projected channels
have rank **11**, consistently across all four periodic geometries, two
equal-model combinations, three fixed-spectrum anchors, both half-banks and
both local finite-difference steps. Eight tensor-algebra identities account
for the redundancy. The original 19 coefficient channels cannot be uniquely
separated. The reduced span is structurally plausible on these probes; whether
it represents the Kubo response is **untested**. No coefficient was fitted.

Five focused tests and all 311 pipeline checks passed. This is completion of
the bounded necessary-condition audit, not formula recovery or authorization
for another task. T003 remains **INCONCLUSIVE_INTEGRATED_SIGNAL**.

## Frozen scope and implementation

The handoff and live state were read first. No earlier T004 attempt existed.
All 367 T003 manifest entries and the eight N64/unshifted-N96 raw caches were
verified before reuse. U1 at mu=-2.90/-3.35 and U2 at mu=-3.05/-3.50 retain
T=0, Gamma=.18, q=0 and e=hbar=kB=1. The raw Kubo evaluator, accepted tensor
projector and prior models were unchanged. A runtime guard recorded zero raw
response calls in every scientific subprocess. Geometry was computed once
per model/grid and reused across chemical potentials.

The exact 19-template grammar, source/config hashes, four shared k anchors,
derivative checks, rank policy, all 192 jets and six IBP fields were frozen
before candidate arrays or ranks. T004_GRAMMAR_FREEZE.json file SHA256:
`0972125770beab064d4e70a0092e8cca860cdc28d0dee196127418e3b3b38aed`.
Full formulas/order are in the freeze and source grammar. All candidates are
constructed as full tensors, symmetrized in their input indices, Hall projected,
and only then reduced to y;xx. The metric and curvature use the lower band;
both bands supply independent velocities and Hellmann–Feynman Hessians.

New generic modules provide band-jet geometry, structural SVD/QR diagnostics
and periodic differences/divergences. The benchmark adapter owns the grammar,
fixed inputs and audit. Numerical projector derivatives use existing spectral
projector code; geometric derivatives finite-difference gauge-invariant scalar
arrays, never eigenvectors. The Hessian includes the virtual interband term
2 Re(V_nm^i V_mn^j)/(E_n-E_m). No source-derived spectral factor, occupation,
published final coefficient or response-driven feature selection entered the
library. Focused tests cover the HF term, g/Omega normalization, rank/null maps,
independent synthetic tensor identities, periodic derivatives and import boundaries.

## Geometry and derivative quality

All arrays were finite. Minimum sampled gap was 2.88,
above 1. Maximum normalized phase-gauge residual was 8.15980522e-16;
constant-orbital covariance 4.7153097e-15; independent
interband metric 1.44686229e-15; and
det(g)-Omega_xy^2/4 7.52628735e-16.
All meet 1e-10. The determinant scale is per-point trace(g)^2, floor 1e-24;
absolute errors are retained in geometry_backend_checks.csv, including near
zeros. Both-band metric equality and curvature opposition passed.

Four common anchors were (0.17,-0.29), (0.83,0.42), (-1.07,1.21), (2.13,-0.71).
Higher-resolution FD references use steps 1e-4 and 5e-5 for g/Omega;
velocity derivatives are checked against the independent HF Hessian.
The prospective reference-agreement gate was RMS <=1e-9 OR relative RMS <=1e-6;
refinement requires nonincreasing RMS error with 1e-10 roundoff allowance.
Actual tensor values, references and errors are saved, not only pass flags.

| Model / primitive | Error at 2pi/64 | Error at 2pi/96 | Error at pi/96 | Refinement ratios |
|---|---|---|---|---|
| U1 / metric | 3.90724158e-05 | 1.74273343e-05 | 4.36609276e-06 | 2.24202, 3.99152 |
| U1 / curvature | 1.45286467e-05 | 6.46987673e-06 | 1.61949707e-06 | 2.24558, 3.99499 |
| U1 / velocities | 0.000710083656 | 0.000315779081 | 7.89727017e-05 | 2.24867, 3.99859 |
| U2 / metric | 2.75198145e-05 | 1.22303109e-05 | 3.05745909e-06 | 2.25013, 4.00016 |
| U2 / curvature | 4.50717363e-05 | 2.00414055e-05 | 5.01176151e-06 | 2.24893, 3.99887 |
| U2 / velocities | 0.000431766249 | 0.000191956501 | 4.79982104e-05 | 2.24929, 3.99924 |

Local-jet step .001 to .0005 changes have relative L2 values
1.05794664278e-6 (dmetric), 7.44757889737e-7 (dcurvature), and
1.61106862077e-7 (candidate columns); ranks remain unchanged. Finite differences
are not claimed exact and these probes are not a global convergence theorem.

## Periodic-grid and fixed-spectrum ranks

RMS scaling uses each design without centering; singular-value threshold is
sigma_j/sigma_1 >1e-10. Raw singular spectra, scaled spectra, RMS values,
zero/duplicate lists, null vectors, QR pivots and original-to-basis maps are
saved in the rank CSVs and structural_nullspace.json. No zero columns occur.
Equal-model combinations give the two models equal weight; repeated mu does
not create an extra geometric realization.

| Design | N | Rank / columns | Retained scaled condition |
|---|---|---|---|
| U1 | 64 | 11/19 | 14.8232157 |
| U1 | 96 | 11/19 | 14.8400534 |
| U2 | 64 | 11/19 | 21.7589612 |
| U2 | 96 | 11/19 | 21.7495141 |
| equal_U1_U2 | 64 | 11/19 | 9.60731477 |
| equal_U1_U2 | 96 | 11/19 | 9.59414337 |

Local jets use H0=diag(xi_minus,xi_plus); Pauli coefficients I,x,y,z for Jx/Jy
are iid normal scaled .5, and Hxx/Hxy/Hyy scaled .35, with Hxy=Hyx. Seed
20261019, PCG64, 64 jets at each of three anchors, zero rejections. All exact
coefficients and draw order were frozen. Each bank is split into the first
and last 32 probes without tuning. Local spectral gaps were checked at the
derivative sample points. No Kubo label was generated for any local jet.

| Anchor | FD step | Full rank / condition | First-half rank / condition | Second-half rank / condition |
|---|---|---|---|---|
| (-2.0, 1.5) | 0.001 | 11 / 5.66318671 | 11 / 5.52943048 | 11 / 9.28025823 |
| (-0.4, 2.5) | 0.001 | 11 / 6.12075274 | 11 / 7.88311131 | 11 / 9.91914822 |
| (-3.0, 0.2) | 0.001 | 11 / 5.79027186 | 11 / 7.78553546 | 11 / 5.67362508 |
| (-2.0, 1.5) | 0.0005 | 11 / 5.66318721 | 11 / 5.52942979 | 11 / 9.28025614 |
| (-0.4, 2.5) | 0.0005 | 11 / 6.12075516 | 11 / 7.88311138 | 11 / 9.91916147 |
| (-3.0, 0.2) | 0.0005 | 11 / 5.79027147 | 11 / 7.78553548 | 11 / 5.67362564 |

All 12 full-bank QR bases retain rank 11 on the corresponding halves, with
retained scaled conditions 4.21900459–8.57477099, below the warning threshold
100. Maximum dependency-null-projector distance versus U1 N96 is
9.87218369e-14. QR names can differ among
exactly equivalent columns; their dependency spans agree. QR is a coordinate
choice, not physical term selection. Periodic-grid rank alone would not prove
fixed-energy identifiability; the separate fixed-spectrum probes address that
necessary condition within this limited grammar.

## Algebraic reduced representative

All relations here refer to Hall-projected tensors:

- G2 = -G1/2.
- G5[-] = -G4[-]/2 and G5[+] = -G4[+]/2.
- O2 = (2/3) O1.
- O4[-] = (2/3) O3[-] and O4[+] = (2/3) O3[+].
- D2[-] = -D1[-]/2 and D2[+] = -D1[+]/2.

One canonical 11-channel representative is
`G1, G3, G4[-], G4[+], G6[-], G6[+], O1, O3[-], O3[+], D1[-], D1[+]`.
canonical_basis_mapping.json gives the exact map from all 19 originals.
Only combinations such as c_G1-c_G2/2 or c_O1+(2/3)c_O2 could be identified,
not the individual original coefficients. The relations follow from index
algebra independently of the SVD, as explained in BOUNDARY_AND_EQUIVALENCE_NOTES.md.
All 32 full-tensor grid identity checks passed; maximum absolute residual
2.22044605e-16, maximum normalized
residual 2.38791584e-15.
The eight relations impose rank at most 11 generally; observed rank 11 is
evidence of no additional dependency on these probes, not universal sufficiency.

## Integrated IBP equivalence and response diagnostics

Six fields use F=Delta or d0 times delta_la g_bc, sym(delta_lb g_ac), or
sym(delta_lb Omega_ac). Their full Hall-projected direct divergences and
independently expanded product forms are saved. All 192 component-mean checks
meet max(1e-12,1e-10*RMS); largest absolute BZ mean is
1.73472348e-18, while the largest pointwise divergence
is 1.10494335. Components vanishing by Hall
symmetry have roundoff-sized RMS, so their mean/RMS ratios can be about .0173;
they pass the explicit absolute floor, not an artificially favorable relative
claim. Nontrivial components have maximum mean/RMS 7.68331112e-17.

| Model / F / family | Product error N64 | Product error N96 | Ratio |
|---|---|---|---|
| U1 / gap / 0 | 6.92649581e-05 | 3.09197498e-05 | 2.24015261 |
| U1 / gap / 1 | 3.4632479e-05 | 1.54598749e-05 | 2.24015261 |
| U1 / gap / 2 | 0.000301099541 | 0.000134415725 | 2.24006187 |
| U1 / band_center / 0 | 1.08745927e-05 | 4.85517604e-06 | 2.23979369 |
| U1 / band_center / 1 | 5.43729633e-06 | 2.42758802e-06 | 2.23979369 |
| U1 / band_center / 2 | 5.60254433e-05 | 2.50027888e-05 | 2.24076777 |
| U2 / gap / 0 | 0.000187823187 | 8.39756667e-05 | 2.23663823 |
| U2 / gap / 1 | 9.39115934e-05 | 4.19878333e-05 | 2.23663823 |
| U2 / gap / 2 | 0.000759316305 | 0.000340001944 | 2.23327048 |
| U2 / band_center / 0 | 2.57215055e-05 | 1.15078112e-05 | 2.23513448 |
| U2 / band_center / 1 | 1.28607528e-05 | 5.75390558e-06 | 2.23513448 |
| U2 / band_center / 2 | 0.000107758621 | 4.82192724e-05 | 2.23476248 |

Every product-rule discrepancy improves with refinement. The error ratios
2.23327–2.24077 are consistent with the centered-difference truncation expected
from a 96/64 refinement, without asserting exact finite-mesh Leibniz rules.
Category A pointwise identities, category B periodic integrated equivalences,
and category C unproved numerical near-collinearity remain separate. No
pointwise column was removed using an integrated identity. Unknown spectral
coefficient multiples require derivatives of those coefficients; discontinuous
T=0 occupation factors require separate distribution/boundary terms.

The eight cached responses satisfy hall=(2/3)*(yxx-xxy) with zero recorded
projection error. All are finite, nonzero and sign-changing:

| Case | N | L2 norm | RMS | BZ mean | Cancellation index |
|---|---|---|---|---|---|
| U1, mu=-2.9 | 64 | 85.72150942 | 1.339398585 | -0.004714789999 | 92.21492325 |
| U1, mu=-2.9 | 96 | 128.5948798 | 1.339529998 | -0.004714244377 | 92.3152393 |
| U1, mu=-3.35 | 64 | 151.6348618 | 2.369294715 | -0.003815745824 | 172.8871638 |
| U1, mu=-3.35 | 96 | 227.4459104 | 2.369228233 | -0.003793509459 | 173.9168357 |
| U2, mu=-3.05 | 64 | 158.7902246 | 2.481097259 | 2.06774592e-05 | 31287.44234 |
| U2, mu=-3.05 | 96 | 238.2257175 | 2.48151789 | 3.052601827e-05 | 21190.51722 |
| U2, mu=-3.5 | 64 | 115.6512212 | 1.807050331 | 0.003014308484 | 206.2755932 |
| U2, mu=-3.5 | 96 | 173.4918925 | 1.807207214 | 0.003010997269 | 206.6429551 |

These label checks are diagnostic only. Small signed means do not reject a
locally nonzero response or prove it is a total derivative. No regression,
coefficient tomography, neural training, symbolic search or source-answer
comparison was performed. Library response coverage remains untested.

## Limits, preservation and accounting

The grammar is a predetermined necessary-condition hypothesis, not a complete
classification of all possible nonlinear Hall structures (no added Levi-Civita
families). The provisional S8 unit-integral spectral normalization still has
the unresolved main-text/S1 pi^2 discrepancy. T001's finite-T quadrature failure
remains in the record; no finite-T repair occurred. T003's original integrated
signal decision and every previous per-task record are unchanged.

All 4561 prior output files and
172 prior qgeom files are hash-preserved;
all 183 original frozen execution paths and the subsequently frozen
batch driver match their hashes. All old ledger bytes remain an unchanged
prefix and every STARTED event has a terminal record. There were zero failed
scientific commands, numerical repairs or scientific-setting changes. After
the first two successful commands, remaining stages were prospectively grouped
to reduce repeated startup cost; EXECUTION_BATCH_FREEZE.json preserves that
one execution adjustment. No successful computation was repeated.

Task use: **56.976270799991/70 seconds** across four commands, maximum
20.477671100001/25 seconds per command.
Project cumulative use: **778.262500800234/900 seconds**, remaining
**121.737499199766 seconds**. CPU only, two threads, one worker. Python 3.13.1,
NumPy 2.2.2, SciPy 1.15.3 were already available. No installation, subagent,
GPU, paid API, commit or push occurred. Standard-library packaging and static
inspection do not run numerical science and are outside that subprocess ledger.
The unused task allowance is not permission for another calculation.

The packet includes full candidate/primitive/IBP arrays, all diagnostics, exact
executed source, task-only diff, original handoff, tests/logs, actual reproduction
commands, seeds/config/hashes, Git state, exposure registry and final state/ledger.
The live accounted runner closes T004 after this decision. No automatic replay
or budget reset is authorized. SHA256 and ZIP CRC are verified after assembly.

## One proposed next task — not executed

Seek separate review and authorization for a bounded **11-span fixed-spectrum
tomography feasibility test**: freeze this reduced representative and an
independent train/validation response-probe split before generating any new
raw labels, then test response-span residuals and coefficient stability. Its
purpose would be to test the presently unknown response coverage; no function
learning, source-answer identity or extension of T004 is implied. No next task
is started or authorized by this return.
