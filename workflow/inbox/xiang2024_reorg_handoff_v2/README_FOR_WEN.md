# Xiang 2024 finite-frequency benchmark — revised after repository reorganization

This is **version 2 of the earlier XIANG_FF_T001 handoff**, not a second concurrently active Xiang task. It replaces the previous T001 instructions.

## One-line objective

Add a source-faithful **q=0 finite-frequency linear density-matrix response observable** to the *already reorganized* `qgeom` package and demonstrate that its `xx` and symmetric `xy` sine-quadrature coefficient tomography uses the existing generic pipeline, not a Xiang-specific copy.

## Key changes from the previous handoff

1. Actual reviewed module names and function signatures are specified; hypothetical `BenchmarkSpec`, `run_formula_discovery_calibration`, and `HarmonicExtractor` are **not** represented as existing code.
2. Only the truly missing generic pieces may be added: a finite-frequency Liouvillian/response helper and a harmonic-quadrature extractor.
3. Xiang-specific model parameters, band occupations, source conventions and probe generation remain in `qgeom.benchmarks.xiang_2024_ff`.
4. Existing `build_discovery_dataset`, `tomograph_coefficients`, `StructureGrammar`, spectral-projector geometry, import-boundary audits and provenance are reused as implemented.
5. The reorganization is `READY_FOR_REVIEW` in the archive. Confirm the live checkout/branch/tests before editing; do not infer a verified GitHub commit from the archive.
6. The authoritative ledger now reports **579.4306394/600 s** after reorganization, not the previous 548.3752 s. The revised task authorizes at most **16** further scientific/test subprocess seconds. A shortfall means stop, not budget reset.

## Scientific boundary

Xiang et al., *Physical Review B* **109**, 115121 (2024), arXiv:2307.07145, begin this calculation with a **quantum Liouville equation**, not a Matsubara current-current expression. Use their Eqs. (5)–(7) as the microscopic source. Eqs. (8)–(13) and derived model examples are *post-freeze answer material* only.

At finite frequency and zero external spatial momentum, learn the coefficient of the *sine* harmonic of the interband AC current per unit frequency. The label code must not use metric/curvature formulae. This is a microscopic **response decomposition**, not a new full DC conductivity calculation.

## What to forward

Forward `TASK_XIANG_FF_T001_REORG_V2.md` to local Codex. Include this folder (all files) and the original reorganization return or point Codex to the live repository.

Expected return: `XIANG_FF_T001_return.zip`.
