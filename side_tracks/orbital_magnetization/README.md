# Finite-sample orbital magnetization

The original null-signal calibration and the signed-model revision are preserved as distinct results. A finite-sample calibration does not establish a bulk response or a learned universal identity.

These folders separate supplementary research from the main report deliverables. Historical commands, guards and implementations are preserved; no experiment was rerun during organization. All existing holdout exposures, failures and review states still apply.

## Code

Canonical historical implementations are in `scripts/` below. Use their compatibility entry points from the repository root; do not invoke the moved files directly. The loader preserves the original `__file__`, root discovery, module names and sibling imports.

- [nlom_admin.py](scripts/nlom_admin.py) — entry point `python scripts/nlom_admin.py`
- [nlom_revision_admin.py](scripts/nlom_revision_admin.py) — entry point `python scripts/nlom_revision_admin.py`
- [package_nlom.py](scripts/package_nlom.py) — entry point `python scripts/package_nlom.py`
- [package_nlom_revision.py](scripts/package_nlom_revision.py) — entry point `python scripts/package_nlom_revision.py`
- [prepare_nlom.py](scripts/prepare_nlom.py) — entry point `python scripts/prepare_nlom.py`

## Scientific records

- [research/nonlinear_orbital_magnetization_scope.md](../../docs/research/nonlinear_orbital_magnetization_scope.md)
- [research/nlom/RESULT.md](../../docs/research/nlom/RESULT.md)
- [research/nlom/REVISION_RESULT.md](../../docs/research/nlom/REVISION_RESULT.md)

Original archived returns remain under `workflow/outbox/`: QGEOM_BASELINE_NLOM_T001 and QGEOM_NLOM_T001R. Those records have not been rewritten or relocated.

## Historical execution requirements

These are preserved research entry points, not an automatic rerun pipeline. Some prepare/package scripts refer to original handoff files or local temporary dependencies. Their saved output is the evidence of the completed task. A new execution must first reconcile its dependencies, frozen inputs and the accounted runner's task authorization. When capturing source for a new run, include both the legacy loader and the canonical implementation listed in the manifest.
