# Q1_2B_T002 — Online scientific review

Review date: 2026-10-15
Decision: **ACCEPT CHECKPOINT — Q1_2B stage 2, coefficient recovery on the prescribed calibration arrays.**

The numerical fit supports the manuscript's (1,-1,-1) combination within the
fixed three-feature basis, with a largest primary coefficient error of 0.00771504
and worst individual calibration relative L2 error 0.00670574. Both predeclared
scientific pilot targets pass. Transfer to a new geometry remains untested.

## 1. Source, observable, and scope

The source is Phu Nguyen and Vladyslav Kozii, *Quantum Geometry Description of
Conductivity in an Inhomogenous Electric Field*, supplied manuscript, PDF p.5,
Eqs. (12) and (14); current/metric definitions are on pp.2–3. Eq. (12) is the
specified reduced static interband paramagnetic kernel with occupied momentum
anchored at k and midpoint currents. The manuscript has already removed an
integrated full derivative before this representation and omits the symmetric
diamagnetic contribution. This review does not reinstate either omission or
claim a complete physical symmetric conductivity.

In units e=hbar=a_lattice=1, the target is the coefficient Y_K of i q_x in
K_S=(K_xy+K_yx)/2. Let Delta=epsilon_C-epsilon_V and
S_i=partial_i epsilon_V+partial_i epsilon_C. The fixed feature library is

    Phi1=(Sx/Delta)*gxy_FD;
    Phi2=(Sy/Delta)*gxx_FD;
    Phi3=Dx(gxy_FD).

The source predicts Y=Phi1-Phi2-Phi3 in the continuum. This is the symmetric
first-q channel, not a nonzero first-q antisymmetric Hall response. The prior
scope amendment, static kernel, and units are unchanged.

## 2. What actually ran and was independently checked

The local return records six unique NumPy least-squares calls: FULL_N128,
FULL_N64, FULL_N32, and the three N128 drop-one-feature fits. Three extra raw
singular-value diagnostics were recorded, with no new Hamiltonian/geometry/
external-q evaluations, neural runs, additional fits, or scientific repair.
Eight local test methods and 415 evaluator checks passed. All three controls
C0,CX,CY were used as calibration data, with no random split of momentum points
or unseen-Hamiltonian claim.

The online arithmetic audit read the immutable T001 arrays and supplied frozen
coefficients; it DID NOT run a fit, solve a Hamiltonian, execute the delivered
scientific modules/tests, or rerun the Windows control runner. It:

- verified all 71 manifested payload files, 7 executed code hashes, and 19 files
  in the incoming review against the actual previously issued handoff archive;
- verified the nine input NPZ files and all 189 shape/dtype/field hashes directly
  against the actual T001 archive;
- reconstructed every one of the 17 saved prediction vectors (420,864 values)
  with zero maximum absolute mismatch to the supplied predictions;
- recalculated all 57 evaluation records and all three drop-one loss changes;
- verified the supplied six least-squares solutions by coefficient restoration,
  full rank and stationarity, without computing new coefficients;
- confirmed the immutable primary role, freeze-before-diagnostics ordering,
  before/after ledger prefix, complete command pairs and cumulative usage.

The implementation uses only Phi_FD and checked real(Y_K) for fitting. It checks
imaginary residuals before real extraction; evaluation uses the original complex
Y_K. It applies per-grid column RMS scaling with no centering or target scaling,
uses lstsq(rcond=1e-12), restores coefficients to original units, and has no
intercept, sign constraint, source initialization, or analytic-feature fit.
The source vector and analytical features are used only in post-freeze diagnostic
arithmetic. Hashing all NPZ fields beforehand is integrity checking, not feature
use in the fit. The protocol is not claimed to be blind to the source paper.

## 3. The recovered coefficients and errors

Primary fitted model, kept at original precision in FIT_FREEZE.json:

    Y_hat = 1.0020463772245827 Phi1
            -1.0036633666786445 Phi2
            -1.0077150395439753 Phi3.

| grid / fit | A | B | C | worst case R | pooled R |
|---|---:|---:|---:|---:|---:|
| N32, diagnostic | 1.03370464259 | -1.05839327019 | -1.11879990532 | 10.067181% | 9.893858% |
| N64, diagnostic | 1.00823592812 | -1.01464160237 | -1.03061787343 | 2.647299% | 2.601578% |
| N128, PRIMARY | 1.00204637722 | -1.00366336668 | -1.00771503954 | 0.670574% | 0.658984% |

Here R=||prediction-Y_K||_2/||Y_K||_2 is over all momentum points for one case;
pooled R uses the stacked arrays. The objective is the mean of pointwise squared
residuals, not squared error of the BZ-integrated response. The pooled N128 MSE
is 1.5711712564462054e-8 in the prescribed units. Absolute RMS/max errors and
label norms are retained in recalculated_errors.csv. None of these ratios is a
relative-error bound at every point, particularly near a zero of Y_K.

The maximum deviation from the source coefficient vector is 0.00771503954
(0.771504% of its unit-magnitude entry), below the predeclared 0.05 target. The
three primary case errors are C0 0.670574%, CX 0.669525%, CY 0.638530%, all below
the predeclared 2% target. No target was loosened and no grid was selected after
viewing these values: N128 was primary in the issued task.

The stacked full design is rank three. The raw N128 condition number is 29.9217.
For these specially constructed controls, RMS-normalized columns are orthogonal
to numerical accuracy: ||Z^T Z/M-I||_infinity is <=1.12e-14 across the six fits,
consistent with the recorded scaled condition numbers near 1. This verifies that
the present coefficient estimate is not undermined by a rank-deficient library.
It does not establish conditioning for a different set of models or features.
Maximum independently recalculated stationarity is 5.54e-16; restoration is
1.44e-16. Both satisfy the 1e-10 thresholds.

## 4. Drop-one-feature comparisons

| omitted feature | pooled N128 R | most informative affected control |
|---|---:|---|
| Phi1 | 3.328016% | CX: 5.785281% |
| Phi2 | 18.812363% | CY: 31.492694% |
| Phi3 | 98.162558% | C0: 100.000000% |

The surviving coefficients were refitted in each of these predeclared reduced
models. Even after that adjustment, each omission raises the loss. C0 has zero
spectral-velocity features, so omitting Phi3 removes its whole modeled signal.
That is direct evidence that the local derivative term cannot be discarded for
this pointwise target just because its periodic integral vanishes.

These observations support usefulness of all three supplied terms for these
controls. The full model contains the reduced models, so an optimum training-loss
increase is not by itself a discovery claim. It does not prove that no other
geometric basis could represent the same kernel or identify a new physical law.

## 5. Discretization and what has not yet been established

The coefficients move toward the source values as N increases. The derivative
coefficient has the largest observed offset. This is consistent with the T001
finding that the extra FD derivative is the dominant numerical feature error.
For N128 C0, using the fitted C on numerical features gives 0.670574% error,
whereas using the same C on analytic features gives 0.771504%. The unfitted
source expression on analytic features remains at numerical precision. These
post-freeze diagnostics show why calibration performance should not be confused
with continuum-exact coefficients.

An explanatory algebraic identity (not a new fit) is useful. If beta_* denotes
the source coefficients and y=X_N beta_*+e_N, then an unconstrained OLS optimum
satisfies

    X_N^T X_N (beta_hat_N-beta_*) = X_N^T e_N.

Thus a coefficient offset can absorb the part of the numerical feature mismatch
that projects onto the feature columns. This is an interpretation supported by
refinement and diagnostic results, not a continuum extrapolation. No rounding
to exact integers or source-coefficient replacement is justified.

All 64,512 base input points across resolutions represent one band geometry
with three scalar-tilt controls, NOT 64,512 independent Hamiltonians. The current
result is a well-controlled calibration recovery. It is not fresh-geometry
prediction, general nonlinear symbolic search, topological-regime transfer,
complete dc conductivity, or neural coefficient recovery.

## 6. Resources, provenance boundary and state

Returned archive SHA-256:
edaddacca7ea86d4b4aead809e3340e5309c1509f548c4063a554ed57e277f2d
Archive bytes: 2,495,854. Member CRC and all delivery hashes checked.
Fit-freeze SHA-256:
1c0a0ba0a4f07bb5892c70d42520bb15c8e09055520c16a8153b82df24ff9fd8

The prior ledger is preserved as an exact prefix; all 16 historical commands
have matching STARTED/terminal records. T002 consumes 2.595395700 s, consisting
of 1.591344100 s science/tests and 1.004051600 s control. The cumulative retained
total is 81.581286000 s. These are numerical/control subprocess times, not total
workflow duration or AI usage. Peak worker memory is recorded as 59,437,056 bytes;
the 2 GiB memory target is advisory. AI usage/cost remains unavailable.

The 949 unchanged live-file assertion and final live storage headroom are local
records, not independent inspection of the user's computer. The final delivery
sidecar lives outside the ZIP and was not supplied; this review verified the
actual attached ZIP rather than claiming to read that sidecar. Event timestamps,
hashes and code support the delivered chronology, not absence of unrecorded
activity outside the packet.

Returned state version 15 retains accepted old absorption checkpoints and their
exposed-test history; Q1_2B stage 1 is accepted and stage 2 awaits online review.
This record supplies the scoped stage-2 decision but does not edit live state.

## 7. One next task, only when forwarded

Q1_2B_T003 proposes a frozen-model transfer check with three predetermined cases:
one old-geometry combined-tilt control and two new geometries, one also including
a mixed scalar dispersion. Use N64/N128, primary N128, unchanged coefficients,
and numerical-quality controls. No fitting or neural extension is authorized.
All model choices and criteria are frozen before outcome access. See the task
for exact cases, independent paths, 60 s aggregate limit and stop conditions.
This is a small transfer test, not a broad random generalization study.

**Decision: ACCEPT CHECKPOINT — Q1_2B stage 2 on the prescribed calibration data.**
Acceptance alone authorizes no computation. Forwarding HANDOFF.txt authorizes
only Q1_2B_T003, subject to current live state and remaining budgets.
