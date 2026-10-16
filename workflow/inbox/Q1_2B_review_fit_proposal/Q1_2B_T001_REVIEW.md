# Q1_2B_T001 — Online review of pointwise static first-order data

Review date: 2026-10-15. Task version: 1.0.

**Decision: ACCEPT CHECKPOINT — Q1_2B stage 1, reference and numerical-feature
validation on the prescribed controls.** No fitted coefficient has been measured.
The new Q1_2B_T002 task is proposed only; Wen forwarding it authorizes its limited
fitting work. Acceptance by itself does not execute it.

## 1. Source and scope

Source: Phu Nguyen and Vladyslav Kozii, *Quantum Geometry Description of
Conductivity in an Inhomogenous Electric Field*, supplied 12-page draft,
SHA-256 a73c7222c0b8c1c33162d97ba730330aefc56e3f1730c34b470434f653831dbb.
Equations (3)–(4) define midpoint currents; Eq. (12), PDF p.5, defines the selected
reduced static interband representation. Eq. (14), same page, is the symmetric
first-order comparison. The page was visually checked in this review.

The nontrivial target is Y_K=(1/i) partial_qx K_S(k,q)|0 in units e=hbar=a=1,
K_S=(K_xy+K_yx)/2. The fixed source comparison is

    Y_source = (Sx/Delta) gxy - (Sy/Delta) gxx - partial_x gxy,
    S_i = partial_i epsilon_V + partial_i epsilon_C.

The expected coefficient vector (1,-1,-1) has only been inserted in a fixed
DIAGNOSTIC comparison, not estimated by fitting. Eq. (12) has already selected a
local representation after a discarded integrated full-derivative sector. This
is not a reconstruction of every unreduced microscopic term.

The zero-order Hall control is K_A(0)=-Omega. Its first-order coefficient
vanishes from the parity built into this chosen kernel; that control detects
implementation errors, not an independently discovered universal absence of
q-linear Hall effects in all physical systems. The source omits symmetric
contact/diamagnetic contributions, so this is not certification of a completed
physical symmetric conductivity. The old absorption results remain separate.

## 2. What ran, and what this review did

The return records one intentional accounted control timeout and one science
batch. It covers C0, CX, CY at N=32,64,128, with q=0,+/-0.02,+/-0.01,+/-0.005.
There are 9 model/grid blocks, 63 model/grid/q configurations, and 64,512 base
momentum rows. The 63 eigh calls each operate on a complete array of 2x2 matrices;
they are not merely 63 individual k-point eigenproblems. Tests share the same
batch. The log records 8 passing test methods and 2,207 passing checks (including
administrative, integrity, and storage checks, not 2,207 independent experiments).
No new fit, neural run, repair, or duplicated science batch is recorded.

This online audit read the source/configuration/code/plan/report/state/ledger,
recalculated residuals directly from all nine delivered pointwise NPZs, checked
the numerical derivative-feature construction, and reconstructed the direct
Kubo derivative from 12 small saved matrix witnesses. It did NOT import/run the
user's scientific modules, solve Hamiltonians, generate new research arrays,
fit coefficients, rerun a local test suite, or execute the Windows runner.

## 3. Numerical evidence

For nonzero reference b, R(a,b)=||a-b||_2/||b||_2 over the complete momentum grid.
Absolute RMS, maximum absolute errors, and reference norms are preserved in the
recalculated tables. There is no division by a pointwise zero of the kernel.

Errors in the source combination formed from numerical features, in percent:

| Case | N32 | N64 | N128 |
|---|---:|---:|---:|
| C0 | 14.593088 | 3.978419 | 1.017734 |
| CX | 14.570872 | 3.972282 | 1.016159 |
| CY | 13.981770 | 3.808750 | 0.974133 |

All required finest-grid feature errors are below 2%; all decrease on refinement.
At N128, gxx error is 0.335490%, gxy 0.199729%, the derivative partial_x gxy
1.017734%, and curvature 0.325302% (the geometry is common to these controls).
The coarse derivative errors were retained. They are not ML training losses.

The greatest relative difference between direct Y_K and the separate analytic
source comparison is 7.337698121440717e-16. The greatest finite-q derivative
error at delta_q=.005 is 0.0036974631%, well below the 0.05% gate. The q errors
and reported convergence orders reproduce from Y_delta. Distinct q-step and
projector-grid errors were not conflated. The analytic label is much more
accurate than the numerical geometry, but no analytic geometry replaced the
numerical feature columns.

All 12 stored-matrix witness reconstructions reproduce the saved Y_K in this
audit, including CY(0,0)=-1/2000 and C0(0,pi/2)=-5/1156. These reconstructions
use supplied eigenpairs and matrices, not a new eigensolve.

The three nontrivial control-column RMS values at N128 are:
C0/Phi3=0.0185282831805756; CX/Phi1=0.00107253035277902;
CY/Phi2=0.00617143449694743. They exceed the prescribed 1e-8 gate. This supports
performing the planned coefficient fit; no numerical SVD or fit was done online.
The complete conditioning assessment belongs to T002.

Recorded direct-gap, filling-distance and shifted-denominator minima are 2,
0.984315357863 and 1.995400240031 respectively. The audit checked their coverage
and thresholds; not all raw eigenpairs were available to recompute them.

## 4. Independence of the scientific paths

q1_kernel.py directly constructs H,Jx,Jy,Hxx,Hxy, diagonalizes H, and contracts
ordered eigenvector amplitudes. Its upper-projector derivative is computed from
P,Jx,Q and the numerical gap. The denominator derivative includes the negative
2 epsilon_C,x F/Delta^3 term, and the occupied state remains anchored at k. The
finite-q control evaluates actual shifted eigenstates with currents at k+q/2;
there is no snapping, interpolation, or construction of finite-q values from
Y_K. This module imports no metric or geometric diagnostic.

q1_geometry.py uses centered periodic derivatives of occupied projectors, matrix
products inside traces, and a further derivative of the numerical scalar gxy.
Spectral factors are obtained independently from diagonal current elements. The
orchestrator checks imaginary residuals before forming the real feature columns.
q1_diagnostic.py uses the analytic normalized-d expressions separately. The
numerical data reproduce their recorded combinations and derivative construction.

The relative source consistency and the six isolated scalar-control differences
were independently recalculated from saved arrays. The local random-gauge and
full-grid projector checks were inspected in code and logs; they were not all
recomputed online because their raw eigenvector arrays were not delivered.

## 5. Provenance and reproducibility boundary

All 69 manifested payload files match hashes/sizes; the manifest excludes itself.
All 11 executed-code entries, 17 frozen inputs, and 189 pointwise array-field
hashes match. All 14 incoming restart files match the original online restart ZIP.
The 13 old scientific hashes match the earlier CP4 archive and the old-file
manifest; the two old scientific modules included in this snapshot also match
their actual contents. The return reports 794 unchanged old files, but those
files are not all present here for independent verification. Hash agreement
establishes file correspondence, not physical validity.

All nine base raw eigenpair/F/G caches remain local. The 54 shifted raw blocks
were streamed and not retained; the return explicitly records path=null and
in-memory hashes. No missing raw cache is represented as a stored file. Future
independent reconstruction of all finite-q amplitudes would require new
permission; it has not occurred in this review. Saved Y_delta and pointwise
fitting arrays are complete and sufficient for T002.

The report references an external packaging-validation sidecar not included in
the ZIP. This review independently checks the received archive size (7,598,744
bytes, below 10 MiB). Whole-project final storage is only reported locally;
pre-seal storage is below the declared limit. This administrative omission does
not invalidate the numerical evidence.

## 6. Resource/state record

The previous ledger is an exact byte prefix of the new one and matches the CP4
ledger. All 14 historical command IDs have STARTED and terminal pairs. Task time
is 9.158144800 s (8.152869800 science, 1.005275000 control); project total is
78.985890300 s. Remaining project allowance is 521.014109700 s, not permission
to spend it without a ticket. Peak memory is reported as 104,173,568 bytes;
2 GiB is advisory. AI interaction usage/cost remain unavailable. The Windows
containment code and records were inspected, not independently executed.

Returned state version 13 keeps this branch pending online review while
preserving historical accepted absorption checkpoints and exposed-test history.
This acceptance record is additive; the online review did not modify the live
local repository, state, budgets, or arrays.

## 7. Interpretation and next action

Stage 1 now supports the selected local Kubo kernel and the numerical geometry
on these three calibration cases. It has not learned A,B,C yet. Agreement of the
analytic source combination with Y_K is validation of a known expression, not
coefficient recovery or a new physical law. The approximately 1% finest-grid
feature discrepancy is a numerical limitation to account for in a later fit.

Propose Q1_2B_T002: fit three unconstrained coefficients from immutable saved
Phi_FD and Y_K only; retain N128 as the predeclared primary resolution, use N32
and N64 fits as resolution diagnostics, and perform three predeclared drop-one
ablations at N128. Six fits, no new physics, no analytic-feature fitting, no
neural network. All controls remain calibration data. Source comparisons and
fixed-coefficient analytic-feature checks occur only after a fit freeze. Stage 3
new-case testing remains unissued and unauthorized.

**Final decision: ACCEPT CHECKPOINT — Q1_2B stage 1 only.**
