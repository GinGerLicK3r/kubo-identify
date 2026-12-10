# Workflow and reproduction

Users supply the model, raw observable, structures, spectral coordinates and splits. Microscopic labels and structural evaluation remain independent until `build_discovery_dataset`. Tomography groups equal spectra with diverse geometry; arbitrary points cannot be grouped just because they share a Hamiltonian.

1. `discovery.pipeline.build_discovery_dataset` returns flattened labels, structures, coordinates, group/split IDs and definition hashes.
2. `discovery.tomography.tomograph_coefficients` operates on explicit grouped designs. Inspect ranks, conditions, residuals and subset stability; retain failures.
3. `discovery.dependency.select_dependencies` uses named coefficient columns, a finite capped list and disjoint train/validation/final IDs. If selection is missing, stop without altering the gates.
4. `discovery.pipeline.fit_smooth_coefficients` uses configured spline/transform paths and returns every rejected candidate. Scaling is train-only; selection uses validation.
5. `results.formula.FormulaResult` records functions, structure order, complete provenance and `functional_learned` status; save through versioned JSON.
6. Freeze before accessing reserved labels, then call `verify_on_new_models(result, ids, dataset_factory, freeze, exposure_sink)`. The factory provides independent labels, matching observable/structure definitions and `final` roles. Persist exposures and compare metrics with previously frozen criteria externally.

`examples/synthetic_function_discovery.py` executes tomography, selection and learning on an explicit synthetic design. The Q1/DC examples demonstrate independent dataset construction and local DC tomography. Tests also exercise successful/failed synthetic verification and exposure-before-label ordering. These are software checks, not new physical discoveries.

## Exact local commands

The commands below record the earlier framework-reorganization run. That task
is closed; they are not authorization to repeat it. Current examples share the
`python -m qgeom demo` entry point described in the [code guide](CODE_GUIDE.md).

Executed from `D:\Machine Learning And Quantum Geometry\quantum_geometry_discovery`:

```powershell
$python = 'C:\Users\goose\AppData\Local\Programs\Python\Python313\python.exe'
& $python scripts/run_framework_checks.py final-regression -m unittest discover -s tests -p test_framework.py -v
& $python scripts/run_framework_checks.py constant-api-check -m unittest discover -s tests -p test_framework.py -k constant_dependency -v
& $python scripts/run_framework_checks.py example-q1 examples/q1_two_band.py
& $python scripts/run_framework_checks.py example-dc examples/mitscherling_dc.py
& $python scripts/run_framework_checks.py example-synthetic examples/synthetic_function_discovery.py
```

The runner refuses existing output labels, caps commands at 15 seconds or remaining cumulative budget, sets numerical threads to two, uses one worker in a Windows Job Object and appends STARTED/terminal ledger records. Failures consume time. Use a new label only for an authorized new check; reuse saved results. Unmatched execution records block continuation. Memory is measured without claiming a hard cap; AI usage is unavailable and distinct from subprocess time.

For a portable checkout outside this experiment ledger, set `PYTHONPATH=src` and run the three examples or explicit `test_framework.py` directly. `python -m qgeom verify` checks frozen Q1 evidence without new eigensolves or fits. Unrestricted discovery would invoke historical research tests requiring ticket-specific environments.

The return preserves baseline/first-regression failures and passing output, commands, environment and import graphs. Pre-refactor Q1/DC fixtures compare exactly. Executed Q1 definitions are checked with moved imports normalized. The original scientific ledger remains a byte-identical prefix so later authorized tasks can append entries.

## Accounted maintenance checks

The separately authorized QGEOM_CODE_CLEANUP keeps scientific tickets closed and
uses the existing cumulative ceiling. Its actual core verification command was:

```powershell
python -B scripts/run_framework_checks.py --task QGEOM_CODE_CLEANUP --timeout 15 core-checks-01 scripts/check_core.py
```

The saved run passed 28 tests, including all five `qgeom demo` examples. The runner
records the interpreter, thread settings, complete output and elapsed time in
the cleanup report. Reuse the saved results once the maintenance task is closed.
For CI or an independent checkout, `python scripts/check_core.py` runs exactly
the supported core classes and avoids historical experiment discovery.

The 2026-10-21 publication maintenance uses its own
`QGEOM_EXAMPLES_PUBLICATION_20261021` record, with a 30-second task ceiling and
15-second command ceiling inside the unchanged 1200-second project budget.
`scripts/check_published_examples.py --root CHECKOUT` executes all five example
scripts once, then checks both saved-evidence readers. A Git-only export makes
missing published inputs visible; ignored local caches cannot hide a dependency.
The saved output and actual accounted command are in the publication report.
This maintenance does not reopen any research ticket or repair the experimental
stabilized solver.
