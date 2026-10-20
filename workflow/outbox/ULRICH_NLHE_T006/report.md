# ULRICH_NLHE_T006 v1.0 — Spectral coefficient table

**Scientific outcome: COEFFICIENT_TABLE_READY.** All 128 permitted spectra pass
the prescribed primary calibration, rank, subset stability, frozen-vector x;yy
transfer and response-withheld y;xx/x;yy gates. Worst response-withheld relative
L2 error is **2.32522767122e-12**, below 1e-8.
The packet contains 96 future-function training and 32 development coefficient
rows. The additional 32 reserved spectral rows contain parameters only.
No coefficient function, symbolic formula, neural model or spline was fitted.

## Authorization, prior evidence and unchanged scientific scope

Wen supplied ULRICH_NLHE_T006_SPECTRAL_TABLE_HANDOFF.zip and requested
implementation. That request authorized this bounded T006 ticket. The supplied
T005 review is recorded as scoped response-span acceptance, not permission for
future tasks. Preflight found no prior T006 attempt, verified all 497 T005 return
payload entries and all required input/source identities, and reused its valid
geometry. No T004 or T005 calculation was rerun. No published geometric answer
or online coefficient expression was consulted.

The unchanged nonlinear DC raw evaluator includes both input orders and the
contact vertex. Six independent tensor components are calculated from H0,
first derivatives and Hessians, then passed through the existing generic Hall
projector. Calibration uses only y;xx. The physics remains T=0, mu=0, Gamma=.18,
q=0, e=hbar=kB=1 and the provisional S8 unit-integral normalization.
Unknown coefficients were never obtained by rescaling T005 beta values.

T003 remains INCONCLUSIVE_INTEGRATED_SIGNAL, T004 remains UNDERDETERMINED_BASIS,
and T005 remains RESPONSE_SPAN_SUPPORTED. Their old records and failures were
preserved, including the T005 temporary-directory test error and original STOP
in its existing immutable return. No duplicate historical archive is embedded.

## Prospective spectral design and geometry reuse

The immutable T006_SPECTRAL_DESIGN_FREEZE.json records SciPy 1.15.3,
Sobol(d=2, scramble=True, seed=2026101906), exactly 256 generated points from
random_base2(m=8), and the first 160 parameter records in generated order.
Sampling is center=-2.5+5*u1 and gap=1.5+3*u2, with raw function inputs
xi_minus=center-gap/2 and xi_plus=center+gap/2. No sorting, rejection, rank
optimization or resampling occurred. IDs 0..95 are future_function_training,
96..127 future_function_development, and 128..159
reserved_spectral_final_UNEVALUATED. Reserved response arrays, coefficients,
features and response-dependent diagnostics were not constructed or read.

Only the first T004 64-probe bank, with energies (-2,1.5), is used. The generic
new core.affine helper applies H'=cI+lambda*(H-c0I), c0=-.25, lambda=gap/3.5,
with the same positive constant lambda on first derivatives and Hessians.
The canonical order is `G1, G3, G4[-], G4[+], G6[-], G6[+], O1, O3[-], O3[+], D1[-], D1[+]`. Full candidate tensors are scaled
by the structural degrees [0,0,1,1,1,1,0,1,1,2,2], before component selection.
The cached T005 Richardson primary and both original step arrays are preserved.
This structural transformation is not an assumption about unknown coefficients.

Before any new responses, the required 12 transformed probes were recomputed
at the center plus eight neighbors: indices [0,15,31,32,47,63] at each of
(center,gap)=(-2.5,1.5) and (2.5,4.5), with h=.001 and .0005. All 36 full-tensor
comparisons pass; maximum relative Frobenius discrepancy is
4.51275785145e-12, maximum absolute is
6.89268087051e-13. Independent energy/velocity/Hessian
checks have maximum relative 1.79879305001e-16
and maximum absolute 8.881784197e-16. All 108
sampled local gaps are positive. The original geometry quality remains finite-step.

## Per-spectrum measurement, freezes and actual primary errors

The 128 spectra were processed in 32 sequential batches of four. Each uses
local indices 0..31 for calibration, disjoint 0..15 and 16..31 stability halves,
and indices 32..63 for response-withheld controls. Each spectrum has its own
calibration-only column RMS d and target RMS b; no centering is applied.
The existing unregularized generic tomography function supplies the full and
two subset solves. All 11 coordinates are retained, with beta=b*theta/d.
No coefficient was constrained, rounded, snapped to zero, grouped or pruned.

| Check | Worst measured value | Required limit |
|---|---|---|
| Affine full-tensor relative Frobenius | 4.51275785145e-12 | <=1e-9 OR max absolute<=1e-10 |
| Calibration y;xx relative L2 | 1.05727802116e-12 | <=1e-8 |
| Normalized-theta subset discrepancy | 6.9125976134e-12 | <=1e-6 |
| Scaling roundtrip relative | 2.42792571816e-16 | <=1e-12 |
| Common-calibration-scale condition | 18.7948182799 | <=100 |
| Frozen calibration x;yy transfer relative L2 | 1.74348795166e-12 | <=1e-8 |
| Response-withheld y;xx/x;yy relative L2 | 2.32522767122e-12 | <=1e-8 |
| Raw eigenbasis relative discrepancy | 1.31525352378e-14 | <=1e-10 OR max absolute<=1e-12 |

Every full/subset calibration design has rank 11. The smallest calibration
signal RMS is 0.000544961153253, above 1e-10.
All 384 primary transfer/validation blocks used the relative-nonzero branch;
the prescribed near-zero absolute-RMS branch was not needed. The maximum
validation absolute RMS error is 1.79673044893e-13;
the maximum individual absolute residual is 4.82280881897e-13.
All raw tensor/projection identities pass; largest normalized discrepancy is
2.07875598657e-16. The 72 eigenbasis sentinels use
spectral IDs [0,24,48,72], indices [0,15,31], and all six raw components;
maximum absolute disagreement is 2.22044604925e-16.

Each groups/NNN/COEFFICIENT_FREEZE.json binds its spectrum, primary beta, d, b,
calibration hashes, design and source identities before x;yy agreement is
examined. Validation raw evaluation is blocked until the matching freeze and
transfer pass exist. Administrative event/hash review confirms this ordering
for all 128 groups and zero post-freeze coefficient updates. All 8192 measured
local responses are now exposed. The geometries were already known: these are
new-spectrum measurements with within-spectrum response-withheld controls,
not independent geometry-family final tests.

## Preserved diagnostic failures and derivative sensitivity

At the four prescribed sentinels only, both unextrapolated feature backends
were fitted with the same primary calibration scales and raw labels:

| Spectral ID | Backend | Calibration relative L2 | Theta subset discrepancy | Pass |
|---|---|---|---|---|
| 0 | fine_h0.0005 | 1.29414650423e-07 | 9.1702598153e-07 | False |
| 0 | coarse_h0.001 | 5.17656947453e-07 | 3.66809471093e-06 | False |
| 24 | fine_h0.0005 | 4.38932315967e-08 | 2.55582823111e-07 | False |
| 24 | coarse_h0.001 | 1.75572356859e-07 | 1.02232887806e-06 | False |
| 48 | fine_h0.0005 | 8.81558706295e-08 | 5.7399149811e-07 | False |
| 48 | coarse_h0.001 | 3.52622350296e-07 | 2.29596052393e-06 | False |
| 72 | fine_h0.0005 | 1.75482701745e-08 | 9.49763562628e-08 | False |
| 72 | coarse_h0.001 | 7.01928506893e-08 | 3.79904512485e-07 | False |

All eight diagnostic calibration fits miss the 1e-8 residual target; three
also miss the 1e-6 subset-discrepancy target. Their 16 transfer-component and
16 validation-component predictions also miss 1e-8. These are retained in
diagnostic_failures.json and the full per-spectrum records. They are predeclared
diagnostics, not alternative primary results selected by fit quality.

For every measured spectrum, the frozen primary beta was also applied to
fine-step features without refitting. Relative-to-signal changes of validation
predictions range from 5.02309714331e-11
to 1.85584013163e-07. These
sensitivities exceed the primary residuals and are not statistical confidence
intervals or certified continuum error bars. Full/subset beta and theta,
their differences, d and b are preserved in per-spectrum NPZ files; the
original/fine/Richardson physical coefficient sequence is also serialized as CSV.
Tiny coefficients remain full-precision numerical measurements, not exact zeros.

## Code, focused tests and execution

Added a benchmark-independent positive-affine jet/homogeneous-tensor helper,
the thin T006 adapter, task configuration, bounded runner entry, six focused
tests and an administrative packager. The tests cover affine polynomial jets,
structural scaling, reserved-ID blocking, validation freeze/transfer blocking,
calibration-only normalization/restoration and generic tomography/import reuse.
All six tests passed; 3180 primary/control pipeline records passed. No numerical
repair was needed. The raw evaluator, generic projector/tomography, T004 grammar
and every earlier qgeom source are unchanged.

After the first 64 groups, an additional execution driver was prospectively
hashed in EXECUTION_ADJUSTMENT.json. It calls the exact same measure_one gates
for IDs 64..127 and the same final resource checks, omitting only duplicate
combined-array serialization. No original scientific source, design, limits or
per-spectrum gate changed. The final command completed in 25.24438210000517
seconds under its 26.9-second limit. The coefficient CSV was subsequently
assembled by standard-library I/O from saved freeze values; raw arrays remain
in their complete per-spectrum files. No scientific calculation was moved into
unaccounted administrative time. No successful response or solve was repeated.

EXECUTED_COMMANDS.md lists the three actual accounted commands. Each execution
directory preserves command/environment, stdout/stderr, timing and RSS.
source/ contains the exact frozen scientific snapshot; its only extra execution
file is the separately hashed tail driver. changes.patch shows only this task's
changes against task-start snapshots, preserving earlier uncommitted work.

## Data layout and reproduction from saved measurements

coefficient_table.csv has exactly 128 rows and metadata plus 11 original-unit
beta columns, with no reserved targets. spectral_parameters.csv and the design
freeze contain all 160 parameter rows. groups/000 through groups/127 contain
raw/Hall/Ohmic arrays for calibration and validation, indices, coefficients,
scales, freezes, predictions, residuals, singular values, checks and immutable
completion hashes. Each raw stage has shape (32,2,2,2), tensor axes a,b,c and
x=0,y=1. No combined raw array is needed to reconstruct the full data.

base_features.npz contains three arrays of shape (64,11,2,2,2). For a measured
row, scale column j by lambda**degree[j], using feature_reconstruction.json;
contract its yxx or xyy component with that row's frozen beta. This reconstructs
every primary prediction without invoking a raw backend. Both step arrays and
all saved fine-feature sensitivity predictions are retained. array_metadata.json.gz
records exact saved shapes/dtypes. Source/input hashes and all 129 production
freezes are verified. Synthetic validation-gate fixture files under execution/
are labeled test fixtures, not physical spectra or production freezes.

## Accounting, preservation and limitations

Task scientific/test/control use: **58.081303399988/60 seconds** across three
commands. Project cumulative use: **839.858263600136/900 seconds**, remaining
**60.141736399864 seconds**. No prior ledger entry changed and all STARTED
events have terminal records. Counts: 49152 production scalar components,
72 eigenbasis controls, 384 primary plus 24 diagnostic solves, 12 transformed
geometry probes times nine locations, zero synthetic raw evaluations, zero
reserved responses, zero new BZ grids and zero function fits.

CPU only, two numerical thread limits, one worker. Maximum recorded worker RSS
is 97079296 bytes; the 2 GiB target is advisory.
Python 3.13.1, NumPy 2.2.2, SciPy 1.15.3.
No install, subagent, source download, paid API, GPU, commit or push occurred.
AI usage is unavailable. Administrative serialization, hash verification and
packaging are distinct from the accounted scientific/test subprocess time.

All 5361 protected prior output files and
178 prior qgeom source files match their
preflight hashes. The 185 original snapshot entries, the separate
execution-driver hash, all complete group artifacts, prior task state fields
and the entire ledger prefix are verified. Compact packaging is checked against
10 MiB, and retained task-local artifacts against 25 MiB, including work,
unpacked return and ZIP; byte counts are saved in the archive validation sidecar.

The unresolved pi^2 normalization convention and unvalidated finite-temperature
integration remain. This positive result supports a measured local coefficient
table only, at fixed Gamma=.18 and T=0 over the sampled domain. It is not a
continuous-domain accuracy certificate, symbolic identity, arbitrary-Gamma
formula, new-geometry generalization result or periodic integrated NLHE result.
No integration-by-parts rewrite or normalization correction was attempted.

## Administrative packaging adjustment

The first archive passed CRC and payload hashes, but the combined retained
work, unpacked return, archive, new source and handoff totaled 27,567,842 bytes,
above the unchanged 26,214,400-byte (25 MiB) target. The size-check failure is
preserved in packaging_failure.txt and PACKAGING_ADJUSTMENT.json. Two large
JSON metadata files are now stored as lossless gzip: array_metadata.json.gz
and protected_evidence.json.gz. Their full contents are retained; all scientific
arrays, gates, source identities, state and budgets are unchanged. No numerical
work or scientific test was repeated. The compact archive is verified again,
and final exact sizes are in ULRICH_NLHE_T006_return.validation.json beside it.

## One proposed next step — not executed

After online review, separately authorize a bounded independent generic symbolic
search on the 96 training rows with selection on the 32 development rows.
Keep all 32 reserved spectral targets closed until a later candidate-function
freeze and separate authorization. No such search or reserved response
evaluation was started. Stop for review; unused budget is not authorization.
