# Actually executed commands

Working directory: `D:\Machine Learning And Quantum Geometry\quantum_geometry_discovery`.
All six commands below were executed once in order:

```powershell
& 'C:/Users/goose/AppData/Local/Programs/Python/Python313/python.exe' scripts/run_framework_checks.py --task OPTICAL_T002R --timeout 34 robust-prepare-train-01 -m qgeom.benchmarks.optical_tensor.robust_functional_learning prepare_train
& 'C:/Users/goose/AppData/Local/Programs/Python/Python313/python.exe' scripts/run_framework_checks.py --task OPTICAL_T002R --timeout 34 robust-validation-01 -m qgeom.benchmarks.optical_tensor.robust_functional_learning validation
& 'C:/Users/goose/AppData/Local/Programs/Python/Python313/python.exe' scripts/run_framework_checks.py --task OPTICAL_T002R --timeout 34 robust-fit-12x20-01 -m qgeom.benchmarks.optical_tensor.robust_functional_learning fit_12x20
& 'C:/Users/goose/AppData/Local/Programs/Python/Python313/python.exe' scripts/run_framework_checks.py --task OPTICAL_T002R --timeout 34 robust-fit-14x24-01 -m qgeom.benchmarks.optical_tensor.robust_functional_learning fit_14x24
& 'C:/Users/goose/AppData/Local/Programs/Python/Python313/python.exe' scripts/run_framework_checks.py --task OPTICAL_T002R --timeout 34 robust-fit-16x28-01 -m qgeom.benchmarks.optical_tensor.robust_functional_learning fit_16x28
& 'C:/Users/goose/AppData/Local/Programs/Python/Python313/python.exe' scripts/run_framework_checks.py --task OPTICAL_T002R --timeout 34 robust-select-01 -m qgeom.benchmarks.optical_tensor.robust_functional_learning select
```

The first five passed; selection returned exit 1 on a scientific gate failure.
No reserved-data command ran. Each commands/<attempt>/ directory contains the
actual child argv/cwd/environment, result/accounting, and original combined
stdout/stderr. The prepare command includes all nine generic test results.

The existing Windows runner used two numerical threads, one Windows Job worker,
no GPU and a 34-second timeout. Exact source is in executed_source/ (163 files),
with source_manifest.json. Config, PLAN, frozen design, versions and the prior
state/ledger are included. reference_evidence/ stores the immutable old arrays,
provenance, tiny fixtures and old STOP needed by this execution, with original
repository-relative paths. Reused T002 TRAIN/VALIDATION arrays were not recomputed.

This is documentation of an executed reproduction, not permission to replay it.
Both the closed task state and saved STOP prohibit continuation. Independent
reproduction needs separately authorized accounting and task registration; do
not remove guards, reset the ledger or overwrite prior evidence. The code's
work location is workflow/work/OPTICAL_T002R. Current artifacts are returned at
the packet root; their original placement is explicit in the source.

Packaging uses only the standard library to read stored results, copy and hash
bytes, inspect NPY headers, and generate tables/report. No further numerical
fit, response, plot or test calculation occurred during packaging.
