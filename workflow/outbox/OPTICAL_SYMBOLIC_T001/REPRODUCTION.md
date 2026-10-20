# Actually executed reproduction commands

Working directory: `D:/Machine Learning And Quantum Geometry/quantum_geometry_discovery`.

These ten commands were executed once in this order. Exact environments, command IDs, timings and outputs are in their command folders and the ledger.

```powershell
& "C:/Users/goose/AppData/Local/Programs/Python/Python313/python.exe" -B scripts/run_framework_checks.py --task OPTICAL_SYMBOLIC_T001 --timeout 29 symbolic-prepare-01 -m qgeom.benchmarks.optical_tensor.symbolic_distillation prepare
& "C:/Users/goose/AppData/Local/Programs/Python/Python313/python.exe" -B scripts/run_framework_checks.py --task OPTICAL_SYMBOLIC_T001 --timeout 29 symbolic-trees-L-01 -m qgeom.benchmarks.optical_tensor.symbolic_distillation trees_L
& "C:/Users/goose/AppData/Local/Programs/Python/Python313/python.exe" -B scripts/run_framework_checks.py --task OPTICAL_SYMBOLIC_T001 --timeout 29 symbolic-trees-H-01 -m qgeom.benchmarks.optical_tensor.symbolic_distillation trees_H
& "C:/Users/goose/AppData/Local/Programs/Python/Python313/python.exe" -B scripts/run_framework_checks.py --task OPTICAL_SYMBOLIC_T001 --timeout 29 symbolic-rational-L-01 -m qgeom.benchmarks.optical_tensor.symbolic_distillation rational_L
& "C:/Users/goose/AppData/Local/Programs/Python/Python313/python.exe" -B scripts/run_framework_checks.py --task OPTICAL_SYMBOLIC_T001 --timeout 29 symbolic-rational-H-01 -m qgeom.benchmarks.optical_tensor.symbolic_distillation rational_H
& "C:/Users/goose/AppData/Local/Programs/Python/Python313/python.exe" -B scripts/run_framework_checks.py --task OPTICAL_SYMBOLIC_T001 --timeout 29 symbolic-select-01 -m qgeom.benchmarks.optical_tensor.symbolic_distillation select
& "C:/Users/goose/AppData/Local/Programs/Python/Python313/python.exe" -B scripts/run_framework_checks.py --task OPTICAL_SYMBOLIC_T001 --timeout 29 symbolic-spectral-final-01 -m qgeom.benchmarks.optical_tensor.symbolic_distillation spectral_final
& "C:/Users/goose/AppData/Local/Programs/Python/Python313/python.exe" -B scripts/run_framework_checks.py --task OPTICAL_SYMBOLIC_T001 --timeout 29 symbolic-fresh-jet-01 -m qgeom.benchmarks.optical_tensor.symbolic_distillation fresh_jet
& "C:/Users/goose/AppData/Local/Programs/Python/Python313/python.exe" -B scripts/run_framework_checks.py --task OPTICAL_SYMBOLIC_T001 --timeout 29 symbolic-periodic-final-01 -m qgeom.benchmarks.optical_tensor.symbolic_distillation periodic_final
& "C:/Users/goose/AppData/Local/Programs/Python/Python313/python.exe" -B scripts/run_framework_checks.py --task OPTICAL_SYMBOLIC_T001 --timeout 15 symbolic-existing-smokes-01 scripts/verify_symbolic_smokes.py
```

Replay is not authorized in the completed working checkout. The runner rejects a closed task, repeated stage folders and changed execution sources. For a separately authorized forensic replay, use the packaged `executed_source/`, original input references, `before/` state/ledger and documented configuration in an isolated copy; never reset the live cumulative ledger. The separate post-freeze smoke script and its input hashes are in `verification_source/` and `verification_manifest.json`.
