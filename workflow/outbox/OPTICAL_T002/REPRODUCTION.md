# Actually executed commands

These four commands ran once, in order, from
`D:\Machine Learning And Quantum Geometry\quantum_geometry_discovery`:

```powershell
& 'C:/Users/goose/AppData/Local/Programs/Python/Python313/python.exe' scripts/run_framework_checks.py --task OPTICAL_T002 --timeout 24 optical-functions-prepare-01 -m qgeom.benchmarks.optical_tensor.functional_learning prepare
& 'C:/Users/goose/AppData/Local/Programs/Python/Python313/python.exe' scripts/run_framework_checks.py --task OPTICAL_T002 --timeout 24 optical-functions-train-01 -m qgeom.benchmarks.optical_tensor.functional_learning train
& 'C:/Users/goose/AppData/Local/Programs/Python/Python313/python.exe' scripts/run_framework_checks.py --task OPTICAL_T002 --timeout 24 optical-functions-fit-01 -m qgeom.benchmarks.optical_tensor.functional_learning fit
& 'C:/Users/goose/AppData/Local/Programs/Python/Python313/python.exe' scripts/run_framework_checks.py --task OPTICAL_T002 --timeout 24 optical-functions-spectral-final-01 -m qgeom.benchmarks.optical_tensor.functional_learning spectral_final
```

The first three commands passed. The fourth returned 1 at the fixed scientific
fresh-jet gate; its original traceback and all computed results are preserved.
No periodic_final command ran. `commands/<attempt>/command.json` records the
actual child argv, cwd, timeout and thread environment; `result.json` records
time, memory, status and cumulative accounting. `test_output.txt` is original
combined stdout/stderr, including all ten test results and the failure traceback.

This documents executed reproduction commands, not authorization to repeat a
completed experiment. Both the live task status and saved STOP prevent further
execution; no reset or bypass of either is authorized. Independent reproduction
requires a separately authorized task and budget with the prior ledger intact.

The exact 157-file execution snapshot is in executed_source/, with hashes in
source_manifest.json. The code uses Windows Job process limits, Python 3.13.1,
NumPy 2.2.2, SciPy 1.15.3, two numerical threads and one worker. No package was
installed. The original PLAN/config/versions and pre-task state/ledger/code are
included. reference_evidence/ contains the immutable earlier fixtures needed by
the tiny regression checks and center-control reuse, at repository-relative
paths. The benchmark's working location is workflow/work/OPTICAL_T002; its
frozen inputs and output chronology are included at the packet root. Do not
replace live state or remove guards merely to replay this return.

Packaging used only the Python standard library to read saved results, hash,
copy, inspect stored array headers, and serialize the report. It did not import
the scientific package, fit a model or compute further response labels.
