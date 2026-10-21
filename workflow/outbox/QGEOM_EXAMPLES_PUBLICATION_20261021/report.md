# Verified framework examples and new-branch publication

The existing generic architecture is retained. No second refactor or numerical
library change was needed. The code guide now includes the finite-sample APIs
and distinguishes the five computational demos from two saved-evidence readers.
The README identifies the new publication branch and the current research scope.

Two portability gaps were fixed: the original orbital-moment reader now uses
published frozen predictions, and the completed DC reader uses published metrics
without attempting historical task stages. The original T001 zero-signal status
and later T001R review status remain unchanged. Compact recent reports are
included in Git; large local archives and the online continuation ZIP stay local.

## Verification

All five registered public demos (q1, dc, sparse, function, rational) and both
saved-evidence readers passed. The user recalled four examples; the actual
registry has five and all were checked. The real seven script entry points ran
once from an export containing only files staged for Git, with no ignored
scientific working caches. All 201 src/qgeom Python files are unchanged.

The earlier 28-test core result is reused; it is not represented as a fresh run.
No archived experiment, neural training, held-out evaluation or experimental
stabilized solver repair ran. T007R's failure remains preserved.

Actual accounted command:

```powershell
& 'C:/Users/goose/AppData/Local/Programs/Python/Python313/python.exe' -B scripts/run_framework_checks.py --task QGEOM_EXAMPLES_PUBLICATION_20261021 --timeout 15 clean-checkout-examples scripts/check_published_examples.py --root 'D:/Machine Learning And Quantum Geometry/quantum_geometry_discovery/tmp/publish-20261021'
```

Python 3.13.1, NumPy 2.2.2, SciPy 1.15.3; CPU, two threads, one worker.
This command consumed 4.398071000003 seconds including
all demo calculations. Cumulative use is 973.607988700138
of 1200 seconds; 226.392011299862 remain. The ledger
was appended, never reset. The maintenance task is closed after these checks.

See example_checks.json for outputs and numeric errors; command.json,
result.json and test_output.txt preserve the command and complete output.
The Git-only export tree is identified in export.json. Preservation checks
confirm 1375 protected source/evidence files, all prior scientific
task records and the ledger's prior byte prefix are unchanged.

## Publication scope

Branch: `feature/framework-examples-2026-10-21`, based on local research HEAD
`6ae7d9771ae7dbd7e2c3d769db8856829903994c`. The user explicitly authorized this separate
branch and a normal GitHub push. No merge, force push or main update is intended.
Push success is verified against the remote ref after committing; this saved
check report itself does not claim a push occurred before that verification.
The source changes executed by the examples are the same ones committed for
publication; later edits only close accounting and record this report.
