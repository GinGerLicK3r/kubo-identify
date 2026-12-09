# Earlier hybrid-method comparison

The earlier fixed-momentum supplied-library and smooth coefficient-learning comparison is retained as a separate pilot. Its in-domain interpolation result is not an extrapolation or universal-recovery claim.

These folders separate supplementary research from the main report deliverables. Historical commands, guards and implementations are preserved; no experiment was rerun during organization. All existing holdout exposures, failures and review states still apply.

## Code

Canonical historical implementations are in `scripts/` below. Use their compatibility entry points from the repository root; do not invoke the moved files directly. The loader preserves the original `__file__`, root discovery, module names and sibling imports.

- [check_hybrid_methods.py](scripts/check_hybrid_methods.py) — entry point `python scripts/check_hybrid_methods.py`
- [package_hybrid_comparison.py](scripts/package_hybrid_comparison.py) — entry point `python scripts/package_hybrid_comparison.py`
- [prepare_hybrid_comparison.py](scripts/prepare_hybrid_comparison.py) — entry point `python scripts/prepare_hybrid_comparison.py`
- [run_hybrid_comparison.py](scripts/run_hybrid_comparison.py) — entry point `python scripts/run_hybrid_comparison.py`

## Scientific records

- [HYBRID_METHODS.md](../../docs/HYBRID_METHODS.md)

Original archived returns remain under `workflow/outbox/`: QGEOM_HYBRID_Q1_PILOT_20261022. Those records have not been rewritten or relocated.

## Historical execution requirements

These are preserved research entry points, not an automatic rerun pipeline. Some prepare/package scripts refer to original handoff files or local temporary dependencies. Their saved output is the evidence of the completed task. A new execution must first reconcile its dependencies, frozen inputs and the accounted runner's task authorization. When capturing source for a new run, include both the legacy loader and the canonical implementation listed in the manifest.
