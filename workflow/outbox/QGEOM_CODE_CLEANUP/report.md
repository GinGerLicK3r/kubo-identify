# QGEOM_CODE_CLEANUP

The user authorized a clearer code summary, simpler supported interfaces, working
examples and a GitHub push, then chose to preserve the experimental solver failure.
The code and documentation are ready for review on `feature/two-band-workflow`.

## Changes

- Replaced the long landing-page chronology with installation, five example commands,
  a small package map and current limitations. The earlier narrative remains in
  `docs/RESEARCH_STATUS_HISTORY.md`; `docs/CODE_GUIDE.md` explains the main functions
  and their array shapes.
- Centralized examples in `qgeom.demos`; `python -m qgeom demo all` and the small
  legacy example scripts use the same implementations. The CLI keeps `summary`
  and `verify` and imports optional numerical paths only when needed.
- Added dataset shape/finite-value checks and clear coefficient-table errors at the
  orchestration boundary. Fitting still slices TRAIN and validation only; unavailable
  final targets remain supported. No numerical solver or scientific threshold changed.
- Added a bounded explicit core test suite and included it in CI. Historical ticket
  tests are not discovered by this suite.

## Actual checks

Executed from the canonical repository:

```powershell
C:/Users/goose/AppData/Local/Programs/Python/Python313/python.exe -B scripts/run_framework_checks.py --task QGEOM_CODE_CLEANUP --timeout 15 core-checks-01 scripts/check_core.py
```

**28 tests passed; all five examples passed.** The suite invokes the actual CLI
`main(['demo', 'all'])`, verifies its JSON, and checks frozen Q1 evidence, golden
behavior, independent labels/geometry, tomography, smooth selection, sparse support,
serialization, input failures, import boundaries and exposure ordering.

| Example | Saved result |
|---|---|
| Q1 | 64 aligned finite rows; four structural channels |
| Local DC tomography | Maximum reconstruction relative error 4.6521e-16 |
| Synthetic sparse fit | Support `[0,1,2]`; coefficients `[2,0.5,-0.75,0,0]`; validation error 5.42894e-16 |
| Synthetic smooth function | Selected only `x`; relative error 5.10063e-16; JSON roundtrip passed |
| Synthetic rational function | Distinct-point error 4.47875e-16; denominator screen and JSON roundtrip passed |

These are bounded software checks, including tiny raw-label examples, not new
research experiments or evidence of an exact physical identity. No reserved
scientific data was opened and no historical research fitting pipeline was rerun.
The experimental stabilized backend was not run, changed or presented as successful.

The single local test subprocess used **11.730814399954 / 30 seconds**;
project cumulative usage is **874.812827600092 / 900 seconds**.
Two numerical threads and one worker were used. The terminal event is PASSED;
complete output, environment, versions and metrics are under `checks/`.

## Preservation and publication

All **10907** pre-existing outbox files were rehashed and found unchanged.
The original scientific task state and every earlier task-consumption record are
unchanged. The original ledger remains an exact prefix. The T007R failure,
post-failure control and untested fail-fast guard are preserved byte-for-byte.

The publication contains source, configurations, documentation and compact reports.
Large duplicate local return ZIPs and detailed untracked numerical caches are not
added to Git. `workflow/ARTIFACT_INDEX.json` records their hashes and the files
published from each return. Existing tracked historical evidence remains intact.
The requested destination is the existing review branch; no merge or force-push.
