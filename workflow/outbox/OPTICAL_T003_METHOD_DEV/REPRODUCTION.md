# Actually executed commands

From `D:\Machine Learning And Quantum Geometry\quantum_geometry_discovery`:

```powershell
& 'C:/Users/goose/AppData/Local/Programs/Python/Python313/python.exe' scripts/run_framework_checks.py --task OPTICAL_T003_METHOD_DEV --timeout 29 method-prepare-01 -m qgeom.benchmarks.optical_tensor.method_dev prepare
& 'C:/Users/goose/AppData/Local/Programs/Python/Python313/python.exe' scripts/run_framework_checks.py --task OPTICAL_T003_METHOD_DEV --timeout 29 method-rational-A1-01 -m qgeom.benchmarks.optical_tensor.method_dev rational_A1
& 'C:/Users/goose/AppData/Local/Programs/Python/Python313/python.exe' scripts/run_framework_checks.py --task OPTICAL_T003_METHOD_DEV --timeout 29 method-rational-A2-01 -m qgeom.benchmarks.optical_tensor.method_dev rational_A2
& 'C:/Users/goose/AppData/Local/Programs/Python/Python313/python.exe' scripts/run_framework_checks.py --task OPTICAL_T003_METHOD_DEV --timeout 29 method-shepard-01 -m qgeom.benchmarks.optical_tensor.method_dev shepard
& 'C:/Users/goose/AppData/Local/Programs/Python/Python313/python.exe' scripts/run_framework_checks.py --task OPTICAL_T003_METHOD_DEV --timeout 29 method-compare-01 -m qgeom.benchmarks.optical_tensor.method_dev compare
```

All five commands ran once. The first four passed; comparison returned exit 1
because no method met the fixed development targets. This is a scientific
negative outcome, not a repairable implementation exception. Commands/<attempt>
contains actual child argv/cwd/environment, result/accounting and combined
stdout/stderr. synthetic_test_logs.txt copies the original ten-test output.

The runner used Windows Job process limits, two numerical threads, one worker,
no GPU, and 29-second timeouts. The source snapshot and source_manifest.json
include the exact PLAN and INPUT_CONTRACT at their repository-relative paths.
The two saved NPZ inputs and baseline/fixture evidence are in reference_evidence/
at their original relative paths. No Kubo or geometry calculation is needed to
reproduce the method study. Existing spline comparators are loaded, not fitted.

These are executed reproduction records, not authorization to repeat the task.
The saved STOP and closed state prohibit further work. An independently
authorized reproduction needs its own task/accounting; do not reset state,
remove guards or overwrite old evidence. The working directory expected by the
adapter is workflow/work/OPTICAL_T003_METHOD_DEV. All returned model/prediction
and stage artifacts are at this packet's root.

Packaging uses only standard-library saved-byte reads, hashes, NPY header
inspection, copies and report serialization. It performs no scientific fit,
prediction, microscopic evaluation or numerical test.
