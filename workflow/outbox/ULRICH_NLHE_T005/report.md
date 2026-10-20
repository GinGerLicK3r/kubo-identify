# ULRICH_NLHE_T005 v1.0 — Fixed-spectrum response-span return

**Scientific outcome: RESPONSE_SPAN_SUPPORTED.** At all three prescribed spectra,
the fixed canonical 11-coordinate representation passes the primary calibration,
calibration-subset stability, x;yy tensor transfer and response-withheld prediction
gates. Maximum response-withheld relative L2 error is
**2.10947490666e-12**, below 1e-8.
This supports local representation closure on these probes at Gamma=.18 and T=0.
It is not an exact formula, an energy-function discovery, a general spectral
extrapolation result, or a complete published nonlinear Hall conductivity.

## Inputs, review and preserved scope

The user forwarded the T004 review/T005 handoff and requested implementation.
Preflight found no previous T005 attempt and verified all required T004 data,
the entire 297-file T004 payload manifest, and required live source identities.
The T004 online acceptance is recorded additively as acceptance of its audit.
Its local UNDERDETERMINED_BASIS status and T003's INCONCLUSIVE_INTEGRATED_SIGNAL
status remain unchanged. All earlier per-task records and output bytes survive.

Exactly the existing 192 local jets and both cached full Hall-candidate tensors
were used. Spectra, in order: (-2,1.5), (-.4,2.5), (-3,.2), relative to mu=0.
Gamma=.18, T=0, q=0, e=hbar=kB=1 and provisional S8 unit-integral normalization
are unchanged. The original T004 19-to-11 map is algebraic canonicalization,
not response-based pruning. All 38 backend/column reconstruction checks passed.
The canonical order is `G1, G3, G4[-], G4[+], G6[-], G6[+], O1, O3[-], O3[+], D1[-], D1[+]`.

No new jet, geometry grid, neighboring-momentum evaluation, BZ integration,
temperature/frequency sweep or new spectral anchor was introduced. The raw
Green-function evaluator, tensor projector, geometry implementations and generic
tomography solver are unchanged. No published final geometric coefficients,
dipole decomposition, coefficient sign/support constraint or answer lookup was used.

## Frozen experiment and independent raw labels

T005_DESIGN_FREEZE.json was persisted before any production label. Per anchor,
indices 0..31 calibrate coefficients; 0..15 and 16..31 are the disjoint stability
subsets; 32..63 are geometry-exposed, response-withheld validation. The latter
are not untouched geometry-family tests. The input SHA256 identities, exact
indices, canonical map, feature policy, thresholds and resource limits are saved.
Design file SHA256: `79876314dd6270a96da4417e0da340cf980dc345c6c987e88e57ad15a7826bf4`.

Only H0,J,Hessian enter the raw path. It directly calls the accepted
NonlinearDCGreenFunction.evaluate at epsilon=0, mu=0 and Gamma=.18, retaining
the ordered matrix products, both source permutations and Hessian contact.
For each stage, the six independent components x;xx, x;xy, x;yy, y;xx, y;xy,
y;yy are assembled into the full input-symmetric tensor and passed through the
unchanged generic projector. No geometry or fitted coefficients enters that
evaluation. Every production/eigenbasis call is logged before execution.

At fixed calibration indices 0,15,31, all six components were compared with the
existing independent eigenbasis scalar-index-sum diagnostic: 54 comparisons,
maximum relative L2 1.27021421448e-15,
maximum absolute difference 1.33226762955e-15.
All pass relative <=1e-10 OR absolute <=1e-12. Full tensor input exchange,
projection reconstruction, Ohmic full symmetry, Hall idempotence, complementary
projection and cubic-power checks passed in both stages; maximum normalized
residual 1.42705014633e-16. The copied mixed
input slots enforce assembly symmetry; the two independent synthetic raw input
exchange calls also passed. No independent raw call is hidden in that copying.

## Primary features, scaling and coefficient fits

The predeclared primary backend is Richardson-from-T004:
Phi_R=(4 Phi_0.0005-Phi_0.001)/3, applied to full cached tensors before component
selection. Smooth central differences motivate cancellation of the leading h^2
term and estimated O(h^4) truncation. These two steps alone do not empirically
prove fourth-order convergence or exact geometry; cancellation and roundoff
warnings are explicit in feature_resolution_policy.json.

For each anchor, d is the column RMS of the 32 primary y;xx calibration rows;
b is their raw target RMS. There is no centering. Z=Phi/d and t=y/b enter the
existing tomograph_coefficients engine. Physical beta=b*theta/d. The same d,b
are used for both unextrapolated diagnostic backends and every later prediction.
All calibration signals exceed 1e-10; the smallest b is
0.00878246645624. Maximum scaling roundtrip
relative error is 1.30972036463e-16, below 1e-12.

Exactly 27 small least-squares solves were executed: three spectra times three
backends times full/first-half/second-half calibration fits. There is no full-64
fit, no validation-label use in a solve, no regularization or support selection,
and no second coefficient vector fitted to x;yy. All original-unit full and
subset coefficients are retained, including very small and nonzero values.

Primary calibration and subset rank at relative singular threshold 1e-10:

| Anchor / subset | Rank | Own-RMS condition | Primary-calibration-scale condition |
|---|---|---|---|
| 0 / full | 11 | 4.219004257430071 | 4.219004257430064 |
| 0 / first | 11 | 8.08255356763475 | 8.234770510095505 |
| 0 / second | 11 | 17.088490783450393 | 18.794818279902593 |
| 1 / full | 11 | 7.063153886383555 | 7.063153886383553 |
| 1 / first | 11 | 17.15789302071968 | 19.37303562874954 |
| 1 / second | 11 | 7.768964727381236 | 8.879970637412438 |
| 2 / full | 11 | 5.602907503265203 | 5.602907503265211 |
| 2 / first | 11 | 18.21318550805458 | 18.30990507153325 |
| 2 / second | 11 | 29.581147776150022 | 34.0820417860765 |

Both per-subset RMS conditioning and the actual common calibration-coordinate
conditioning are shown; they are different definitions. All primary ranks are
11 and all conditions are below 100. Full raw/scaled spectra and column maps
are retained in rank_details.json. Validation-feature rank was optional and
was not separately evaluated; it did not alter the split.

| Anchor (xi-, xi+) | Calibration y;xx rel. L2 | Theta subset discrepancy | Calibration x;yy transfer rel. L2 |
|---|---|---|---|
| [-2.0, 1.5] | 9.14668644206121e-13 | 5.883777885761667e-12 | 1.5584331567050465e-12 |
| [-0.4, 2.5] | 9.520306404295125e-14 | 3.290895328673643e-13 | 1.6761441013760292e-13 |
| [-3.0, 0.2] | 7.705223471719502e-14 | 7.20244318454607e-13 | 3.280547416369075e-13 |

The primary residual limit is 1e-8; normalized-theta subset discrepancy limit
is 1e-6. All primary gates passed before the coefficient freeze. Restored beta
values below use 17 significant digits for display; the full binary values,
scales, normalized theta and subset values are in the packet. No coefficient
was snapped to zero, a simple fraction, a sign or a published constant.

| Canonical coordinate | Anchor 0 beta | Anchor 1 beta | Anchor 2 beta |
|---|---|---|---|
| G1 | 0.14913165507221821 | 0.65891770199867961 | 0.98492548775086841 |
| G3 | -3.1129440126009727e-14 | -2.996191381163531e-13 | 1.6423105869884079e-13 |
| G4[-] | 0.064326115723077587 | 2.3922133850775471 | 0.074244233523478392 |
| G4[+] | -0.11294918332756605 | -0.087086684477194351 | -5.3594140526614282 |
| G6[-] | -8.9354881881651121e-14 | 4.7088039152250998e-13 | 1.1747166839593818e-13 |
| G6[+] | -7.0750295882825831e-14 | -3.4091241285976039e-13 | -4.6839636081042688e-13 |
| O1 | -0.010553190310468677 | -0.11849078146764294 | -0.33316718401723849 |
| O3[-] | -0.006698946765607821 | -0.49468759029015313 | -0.035502036460288385 |
| O3[+] | 0.011687067511348776 | 0.022607996998739707 | 0.46829532412559466 |
| D1[-] | -0.0034670467342177548 | -1.0264979908971468 | -0.00069725136712882763 |
| D1[+] | -0.010686378919106142 | -0.0014367084895300396 | -1.1474150080380967 |

coefficient_sequence_physical.csv contains the full coarse/fine/Richardson
sequence and both subset fits. Each value is an empirically identified local
coefficient at one spectrum, not a learned spectral function.

## Coefficient freeze, transfer and withheld responses

T005_COEFFICIENT_FREEZE.json binds the exact primary beta/theta/scales, calibration
data, source identities and original design before x;yy transfer was assessed.
File SHA256: `38532b7a2f052451e3bb11cb7a72ab1501960e0090ceb4b6c1c185f307d59565`.
The same primary vector predicts calibration x;yy with maximum relative L2
1.55843315671e-12. Only after that pass were
the six raw components for the 96 response-withheld jets generated.

All six anchor/component validation blocks pass, using unchanged primary beta:

| Anchor | Component | Raw RMS | Absolute RMS error | Relative L2 | Maximum absolute error |
|---|---|---|---|---|---|
| 0 | yxx | 0.00796162211343868 | 1.6794842064585118e-14 | 2.109474906657094e-12 | 6.397660179402465e-14 |
| 1 | yxx | 0.6966049764759856 | 8.241384037177841e-14 | 1.1830785474530626e-13 | 2.1135870831301418e-13 |
| 2 | yxx | 0.46928374639889403 | 6.812342516066909e-14 | 1.4516468060831533e-13 | 1.9950707752514063e-13 |
| 0 | xyy | 0.006414351406400353 | 1.141662750306115e-14 | 1.779856883373966e-12 | 3.673450432728487e-14 |
| 1 | xyy | 0.7086504613166631 | 1.1249131620087189e-13 | 1.5874020034060873e-13 | 4.2349457274326596e-13 |
| 2 | xyy | 0.5374031580215028 | 1.3536797255059345e-13 | 2.5189277459582224e-13 | 5.803135749715693e-13 |

Every block follows the relative-nonzero branch (raw RMS>1e-10). The alternative
absolute RMS<=1e-12 criterion was not used for any primary block. Predictions,
truth, residuals, raw/Hall/Ohmic tensors and indices are saved for every opened
stage. The raw data are now exposed and cannot serve as fresh responses after
future tuning. No coefficient update or whole-bank refit followed validation.

## Diagnostic failures and derivative sensitivity

Both original finite-step fits were run only as prescribed resolution diagnostics:

| Backend | Anchor | Calibration relative L2 | Theta subset discrepancy | Calibration gate |
|---|---|---|---|---|
| richardson_from_T004 | 0 | 9.14668644206121e-13 | 5.883777885761667e-12 | True |
| richardson_from_T004 | 1 | 9.520306404295125e-14 | 3.290895328673643e-13 | True |
| richardson_from_T004 | 2 | 7.705223471719502e-14 | 7.20244318454607e-13 | True |
| fine_h0.0005 | 0 | 1.2245491446413522e-07 | 8.59260379065366e-07 | False |
| fine_h0.0005 | 1 | 1.6909637657742234e-08 | 4.264731730090337e-08 | False |
| fine_h0.0005 | 2 | 1.6483289838623855e-08 | 2.0655772277765384e-07 | False |
| coarse_h0.001 | 0 | 4.898180928737272e-07 | 3.4370330049372663e-06 | False |
| coarse_h0.001 | 1 | 6.763845776898698e-08 | 1.7058940909954045e-07 | False |
| coarse_h0.001 | 2 | 6.59332057130292e-08 | 8.262317224854332e-07 | False |

All six unextrapolated calibration fits miss the 1e-8 residual target; the
coarse anchor-0 subset discrepancy also exceeds 1e-6. These failures are
preserved. The primary backend was chosen before labels and was never replaced
by a backend selected using validation performance.

Applying frozen primary coefficients to fine-step instead of primary features
changes validation predictions by relative-to-signal amounts 2.56256e-8 to
1.60540e-7 (all six blocks; exact values are in validation_derivative_sensitivity.csv).
These changes exceed the primary residuals. Together with the primary pass this
supports the usefulness of the predetermined derivative-error control, while
not supplying a rigorous continuum error bound. Per-step transfer/validation
errors, subset residuals and all actual nonpassing diagnostics are included.
No extra derivative step or analytic geometry calculation was attempted.

## One diagnosed implementation repair, fully preserved

The initial seven-test command had six passes and one error: Windows denied
access to the default temporary directory used by the freeze-mutation test.
It stopped before production labels, fits or eigenbasis controls. Its FAILED
scientific/test record, STOP, traceback, metrics and exact original source
remain under repair_01 and execution/span-calibration-01. The process returned
normally after recording that STOP, so the append-only runner ledger correctly
records process PASSED; this does not erase the test failure.

The ticket's single repair allowance moved that fixture into the accounted
workspace output and added explicit repair-source identity handling. The
original design and source snapshot remain immutable. REPAIR_01_FREEZE.json
prospectively records the two changed files and rationale. Only the failed test
was rerun; all six passing tests, including both synthetic raw evaluations,
were reused. No successful numerical result was repeated. Final outcome:
seven unique tests pass across eight test executions, one historical error
preserved. The audit has 82 passing records and one preserved initial failed
test record. Scientific settings, split, grammar and thresholds did not change.

## Provenance, accounting and limits

All 4861 previous output files and
177 earlier qgeom source files retain their
hashes. The 183 original source/config/plan snapshot entries match;
the two repaired paths match their additional freeze. Stage-order verification
confirms design -> calibration -> coefficient freeze -> transfer pass -> withheld
responses. Every raw attempt and solve is accounted for. No prior budget entry
was changed and all STARTED records have terminal records.

Task numerical/test/control use is **3.514459399914/60 seconds** in three
commands, including the initial failure and repair. Project cumulative use is
**781.776960200148/900 seconds**; remaining **118.223039799852 seconds**. Maximum
command use 1.409735199995/30 seconds.
Production: 192 jets, 1152 scalar raw components; independent diagnostics: 54;
tomography: 27 solves; focused synthetic controls: 2 scalar raw evaluations.
CPU only, two numerical thread limits, one worker. Maximum recorded worker RSS
60461056 bytes; 2 GiB memory target is
advisory. Python 3.13.1, NumPy 2.2.2, SciPy 1.15.3. No installation, subagent,
paid API, GPU, Git commit or push occurred. AI usage is unavailable. Administrative
file/hash/package inspection is outside the scientific subprocess ledger.

The provisional S8 unit-integral normalization and unresolved pi^2 convention
issue remain. Finite-temperature quadrature remains unvalidated. Fixed-spectrum
local representation support does not establish general coefficient functions,
arbitrary Gamma/temperature/band-count validity, a periodic integrated formula,
or uniqueness modulo integration by parts. T004's eight original pointwise
redundancies and T003's integrated-signal limitation are unchanged. No total
derivative was inserted or removed to improve a local fit.

The ZIP includes both design/coefficient freezes, repair freeze and original
failure, local evidence, source/tests/diff, actual executed commands, versions,
Git state, exposure register, updated state and append-only ledger, and SHA256
manifest. No repeated historical archives are embedded. Packaging enforces the
10 MiB target and verifies CRC and every manifested payload hash.

## One proposed next step — not executed

Request online review of a separately bounded spectral coefficient-sampling
pilot using this fixed 11-coordinate representative and primary feature policy,
with prospectively frozen spectral/calibration/response-validation splits and
explicit derivative-quality gates. It would test how beta varies across energy
coordinates beyond these three anchors. No such samples, coefficient-function
fit or symbolic search has been performed or authorized here. Stop for review.
