# XIANG_FF_T001 version 2.0

Status: **READY_FOR_REVIEW**. The prescribed finite-frequency calibration is
implemented and passed its local numerical gates. This is not scientific
acceptance, a proved identity, or authorization for another experiment.

## Implemented scope

The L1 band-harmonic sum and independent L2 original-orbital Liouville solve
implement only the supplied microscopic Eqs. (5)-(7). Both retain the full
complex current. Shared inputs are the bare Hamiltonian/current matrices,
eigensystems, filling and interband dipole conversion; their dynamical solution
paths differ. The harmonic helper fixes sine=Im(chi) for exp(-i omega t), and
two E0/2 field harmonics reproduce the real current. See SOURCE_MAPPING.md.

The new benchmark adapter uses the existing model, geometry grammar, dataset
builder and tomography functions. The generic tomography module, DC integrand
and Q1 raw code are unchanged against Git HEAD. One existing sixteen-label DC
smoke fixture passed and matched its saved reorganization coefficients. Earlier
full experiment/test outputs were reused rather than rerun. The generic API
changes and their reasons are documented separately.

## Fixed results

- One subprocess; 12 targeted unittest methods passed. All 362
  recorded numerical/provenance checks passed; no failed check or repair cycle.
- Periodic calibration: exactly 18 model/frequency/projection cases at N=24.
  Observed minimum gaps were 3.70, 3.30 and 4.22. Frequencies were exactly
  0.10, 0.35 and 0.60 times each model's observed minimum gap.
- Maximum tested raw comparison error: 9.28139002e-13
  (relative L2, or absolute RMS below the frozen 1e-12 reference norm).
  Limit: 1e-10. This includes pointwise, integrated, signed-frequency, gauge,
  zero-coupling and positive-regulator comparisons; all original errors remain
  in raw_backend_crosschecks.csv. Near-zero integrated transverse signals use
  the recorded absolute fallback rather than discarding the case.
- Maximum harmonic reconstruction error:
  1.04775304e-15; maximum independent metric/gauge error:
  5.13418865e-16; limits: 1e-10. All prescribed H and
  current matrices were Hermitian, with maximum recorded defect zero. Global
  filling, analytic insulating bounds, subgap frequency and denominator guards
  passed.
- The three eta/gap values 1e-3, 1e-4, 1e-5 gave measured relative errors
  0.00139409841, 0.000139409976, 1.39409978e-05 against eta=0. They decrease monotonically. No regulator fit
  or extrapolated response was used.
- Tomography: all 16 spectrum/projection cases passed. Maximum scaled full
  condition number 4.7965038; maximum half-design
  condition 9.33901559; limit 25. All full and
  half designs had the required ranks. Maximum physical reconstruction relative
  L2 7.67199618e-16 (limit 1e-10);
  maximum physical half-jet coefficient disagreement
  1.80342184e-15 (limit 1e-8).

Measured main-channel coefficients are shown below for convenience. These
numbers were extracted from the raw targets, with no source-answer comparison
or spectral-function fitting. All 56 coefficients, including small nonzero
values, remain in tomography_coefficients.csv. The largest absolute coefficient
on the other supplied columns is 1.34668879e-16; none was set to exact zero.

| E_minus | E_plus | omega | gxx coefficient | gxy coefficient |
|---|---|---|---|---|
| -1.4 | 1.7 | 0.31 | 0.651678071033 | 0.651678071033 |
| -1.4 | 1.7 | 1.24 | 0.768049155146 | 0.768049155146 |
| -2 | 1.3 | 0.33 | 0.612182430364 | 0.612182430364 |
| -2 | 1.3 | 1.32 | 0.721500721501 | 0.721500721501 |
| -1.7 | 2.4 | 0.41 | 0.492732200049 | 0.492732200049 |
| -1.7 | 2.4 | 1.64 | 0.580720092915 | 0.580720092915 |
| -2.2 | 2.8 | 0.5 | 0.40404040404 | 0.40404040404 |
| -2.2 | 2.8 | 2 | 0.47619047619 | 0.47619047619 |

## Freeze chronology and boundaries

PLANNED_CALIBRATION.json and RAW_RESPONSE_CONVENTIONS.json were saved at
2026-10-18T02:37:59.681985+00:00. The periodic design freeze was recorded at
2026-10-18T02:38:08.292731+00:00 and the local jet freeze at
2026-10-18T02:38:08.312073+00:00. The first raw-label event was later, at
2026-10-18T02:38:08.318587+00:00. events.jsonl records the hashes and chronology.

The structure-only selector accepted its first candidate permutation:
[13, 11, 34, 59, 7, 31, 17, 50, 57, 15, 24, 21]. The frozen generator specifies 64 candidate jets,
12 selected jets, two disjoint six-jet halves, the seed, distribution, design-only
selection rule and 128-candidate search ceiling. RMS scales use all 64 structural
rows per spectrum/column with no centering. Physical coefficients divide the
scaled-solver coefficients by these saved scales. No response value influenced
the bank or scales. The prescribed trace_metric is gxx+gyy; no dependent separate
gyy column was introduced.

The transitive import audit passed and rejected both injected indirect raw-to-
geometry leakage and generic-to-benchmark leakage. The raw helpers and adapter
do not import geometry or discovery. The common API check compares the actual
Python function identities and invokes the existing DC fixture through them.

No sealed geometric paper equations were inspected or compared. No spline,
dependency selection, sparse selection, neural training, nonlinear response,
finite-q derivative or final-test response was computed. These calibration
models/jets are now exposed and must not be described later as fresh tests.
This fixed-grid calibration does not establish continuum convergence or a
universal analytical energy function.

## Budget, provenance and return

Accounted subprocess wall time: 4.753580600023 seconds, including
startup/imports (unittest's internal execution timer was 0.606 seconds).
Task cap: 16 seconds; command cap: 10 seconds; planned timeout: 9.5 seconds.
Two numerical threads, one worker; no installation. The project ledger moved
from 579.430639400131 to 584.184220000154 / 600 seconds,
leaving 15.815779999846 seconds. No budget was reset.
Unused task allowance is not authorization for further work.

Python 3.13.1, NumPy 2.2.2, SciPy 1.15.3; dependency/configuration details are
saved. Base Git HEAD: edca66cc4f58d46df071b1d411eeab4a939c902a on
feature/two-band-workflow. Changes are uncommitted; no push or merge occurred.
The preparation-time Git status snapshot already includes initial runner/audit
edits; preservation_audit.json explains its timing. The source snapshot matches
every executed source hash. All 1892 pre-existing outbox files remain
byte-identical, and all previous task consumption, branches, acceptance and
final-test exposure records are preserved. The existing ledger is extended by
exactly one STARTED and one PASSED row.

REPRODUCTION.md contains the exact executed command; command.json, result.json
and test_output.txt preserve the run. The packet includes all response arrays,
coefficient/rank/scaling diagnostics, conventions, freezes, changed code/diff,
tests, executed sources, supplied handoff, versions, current state and cumulative
ledger. current_calibration_task is READY_FOR_REVIEW; the prior Q1/DC state is
retained. No missing gates. No source changes occurred after the successful run.

Proposed next step, without execution authorization: online scientific review
of the frozen coefficient table and source conventions, with any comparison
to the sealed paper answer separately authorized. Stop after this return.
