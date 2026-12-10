# Earlier colleague-branch reproduction

This folder records reproduction of the earlier phase-2 colleague submission. Its preserved six finite-q subtest failures and diagnosed interpolation-weight issue are historical evidence, separate from the final report's later phase-5 dependency.

This folder separates supplementary research from the main report deliverables. Historical commands, guards and implementations are preserved; no experiment was rerun during organization. All existing holdout exposures, failures and review states still apply.

## Code

Canonical historical implementations are in `scripts/` below. Use their compatibility entry points from the repository root; do not invoke the moved files directly. The loader preserves the original `__file__`, root discovery, module names and sibling imports.

- [check_phu_branch.py](scripts/check_phu_branch.py) — entry point `python scripts/check_phu_branch.py`
- [package_phu_reproduction.py](scripts/package_phu_reproduction.py) — entry point `python scripts/package_phu_reproduction.py`

Original archived returns remain under `workflow/outbox/`: QGEOM_PHU_REPRO_20261022. Those records have not been rewritten or relocated.

## Historical execution requirements

These are preserved research entry points, not an automatic rerun pipeline. Some prepare/package scripts refer to original handoff files or local temporary dependencies. Their saved output is the evidence of the completed task. A new execution must first reconcile its dependencies, frozen inputs and the accounted runner's task authorization. When capturing source for a new run, include both the legacy loader and the canonical implementation listed in the manifest.
