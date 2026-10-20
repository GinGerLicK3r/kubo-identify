# Executed command and reproduction evidence

Working directory: `D:\Machine Learning And Quantum Geometry\quantum_geometry_discovery`

```powershell
& 'C:/Users/goose/AppData/Local/Programs/Python/Python313/python.exe' scripts/run_framework_checks.py --task OPTICAL_T001 --timeout 7.5 optical-calibration-01 -m unittest discover -s tests -p 'test_optical_calibration.py' -v
```

This exact command ran once. See command.json for the actual child command,
cwd and numerical thread environment; result.json and test_output.txt contain
the original exit status, timing, memory and combined stdout/stderr. The runner
inserts -B, uses the repository src via PYTHONPATH, two numerical threads, one
Windows Job worker, and the existing append-only cumulative ledger.

The command is documentation of an executed reproduction, not permission to
repeat it. The runner refuses completed OPTICAL_T001 runs and reused output
labels. An independent reproduction requires separately authorized budget,
a fresh output label and preserved historical accounting. The exact executed
source is under executed_source/ with repository-relative paths and hashes.
PLANNED_CALIBRATION.json and the frozen design records belong under
workflow/work/OPTICAL_T001/ when preparing an authorized reproduction. Earlier
exposed smoke fixtures referenced by these tests remain in the canonical
repository; their paths are visible in calibration.py. No state reset is authorized.
