# Ulrich nonlinear Hall studies

Separate nonlinear DC Hall calibration, tomography, response-span and spectral studies. Original failed checks, cache-repair history, finite-temperature limitations and exposure records are retained.

These folders separate supplementary research from the main report deliverables. Historical commands, guards and implementations are preserved; no experiment was rerun during organization. All existing holdout exposures, failures and review states still apply.

## Code

Canonical historical implementations are in `scripts/` below. Use their compatibility entry points from the repository root; do not invoke the moved files directly. The loader preserves the original `__file__`, root discovery, module names and sibling imports.

- [package_ulrich_cache_repair.py](scripts/package_ulrich_cache_repair.py) — entry point `python scripts/package_ulrich_cache_repair.py`
- [package_ulrich_t002.py](scripts/package_ulrich_t002.py) — entry point `python scripts/package_ulrich_t002.py`
- [package_ulrich_t003.py](scripts/package_ulrich_t003.py) — entry point `python scripts/package_ulrich_t003.py`
- [package_ulrich_t004.py](scripts/package_ulrich_t004.py) — entry point `python scripts/package_ulrich_t004.py`
- [package_ulrich_t005.py](scripts/package_ulrich_t005.py) — entry point `python scripts/package_ulrich_t005.py`
- [package_ulrich_t006.py](scripts/package_ulrich_t006.py) — entry point `python scripts/package_ulrich_t006.py`
- [package_ulrich_t007.py](scripts/package_ulrich_t007.py) — entry point `python scripts/package_ulrich_t007.py`
- [package_ulrich_t007r.py](scripts/package_ulrich_t007r.py) — entry point `python scripts/package_ulrich_t007r.py`
- [package_ulrich_t007s.py](scripts/package_ulrich_t007s.py) — entry point `python scripts/package_ulrich_t007s.py`
- [package_ulrich_t008.py](scripts/package_ulrich_t008.py) — entry point `python scripts/package_ulrich_t008.py`
- [package_ulrich_t009.py](scripts/package_ulrich_t009.py) — entry point `python scripts/package_ulrich_t009.py`
- [prepare_ulrich_cache_repair.py](scripts/prepare_ulrich_cache_repair.py) — entry point `python scripts/prepare_ulrich_cache_repair.py`
- [prepare_ulrich_t007s.py](scripts/prepare_ulrich_t007s.py) — entry point `python scripts/prepare_ulrich_t007s.py`
- [prepare_ulrich_t008.py](scripts/prepare_ulrich_t008.py) — entry point `python scripts/prepare_ulrich_t008.py`
- [prepare_ulrich_t009.py](scripts/prepare_ulrich_t009.py) — entry point `python scripts/prepare_ulrich_t009.py`
- [repair_ulrich_t009_shape.py](scripts/repair_ulrich_t009_shape.py) — entry point `python scripts/repair_ulrich_t009_shape.py`
- [run_ulrich_t004_batch.py](scripts/run_ulrich_t004_batch.py) — entry point `python scripts/run_ulrich_t004_batch.py`
- [run_ulrich_t004.py](scripts/run_ulrich_t004.py) — entry point `python scripts/run_ulrich_t004.py`
- [run_ulrich_t006_tail.py](scripts/run_ulrich_t006_tail.py) — entry point `python scripts/run_ulrich_t006_tail.py`
- [verify_ulrich_t002_repair.py](scripts/verify_ulrich_t002_repair.py) — entry point `python scripts/verify_ulrich_t002_repair.py`
- [verify_ulrich_t007_repair.py](scripts/verify_ulrich_t007_repair.py) — entry point `python scripts/verify_ulrich_t007_repair.py`

## Scientific records

- [ULRICH_NLHE_KUBO.md](../../docs/ULRICH_NLHE_KUBO.md)
- [ULRICH_NLHE_HALL_PROJECTION.md](../../docs/ULRICH_NLHE_HALL_PROJECTION.md)
- [ULRICH_NLHE_IDENTIFIABILITY.md](../../docs/ULRICH_NLHE_IDENTIFIABILITY.md)
- [ULRICH_NLHE_RESPONSE_SPAN.md](../../docs/ULRICH_NLHE_RESPONSE_SPAN.md)
- [ULRICH_NLHE_SPECTRAL_TABLE.md](../../docs/ULRICH_NLHE_SPECTRAL_TABLE.md)
- [ULRICH_NLHE_SYMBOLIC_SEARCH.md](../../docs/ULRICH_NLHE_SYMBOLIC_SEARCH.md)
- [ULRICH_NLHE_SOLVER_AUDIT.md](../../docs/ULRICH_NLHE_SOLVER_AUDIT.md)
- [ULRICH_NLHE_CACHE_REPAIR.md](../../docs/ULRICH_NLHE_CACHE_REPAIR.md)
- [ULRICH_NLHE_RESERVED_SPECTRA.md](../../docs/ULRICH_NLHE_RESERVED_SPECTRA.md)
- [ULRICH_NLHE_NEW_GEOMETRY.md](../../docs/ULRICH_NLHE_NEW_GEOMETRY.md)

Original archived returns remain under `workflow/outbox/`: ULRICH_NLHE_KUBO_T001 and ULRICH_NLHE_T002 through ULRICH_NLHE_T009, including repair returns. Those records have not been rewritten or relocated.

## Historical execution requirements

These are preserved research entry points, not an automatic rerun pipeline. Some prepare/package scripts refer to original handoff files or local temporary dependencies. Their saved output is the evidence of the completed task. A new execution must first reconcile its dependencies, frozen inputs and the accounted runner's task authorization. When capturing source for a new run, include both the legacy loader and the canonical implementation listed in the manifest.
