# Absorptive optical-response studies

Separate optical calibration, smooth-coefficient and symbolic studies. This is supplementary research, not the canonical two-band Q1 program or the main report's multiband Hall target.

These folders separate supplementary research from the main report deliverables. Historical commands, guards and implementations are preserved; no experiment was rerun during organization. All existing holdout exposures, failures and review states still apply.

## Code

Canonical historical implementations are in `scripts/` below. Use their compatibility entry points from the repository root; do not invoke the moved files directly. The loader preserves the original `__file__`, root discovery, module names and sibling imports.

- [verify_symbolic_smokes.py](scripts/verify_symbolic_smokes.py): entry point `python scripts/verify_symbolic_smokes.py`

## Scientific records

- [OPTICAL_TENSOR_CALIBRATION.md](../../docs/OPTICAL_TENSOR_CALIBRATION.md)
- [OPTICAL_FUNCTION_DISCOVERY.md](../../docs/OPTICAL_FUNCTION_DISCOVERY.md)
- [OPTICAL_SYMBOLIC_DISCOVERY.md](../../docs/OPTICAL_SYMBOLIC_DISCOVERY.md)

Original archived returns remain under `workflow/outbox/`: OPTICAL_T001, OPTICAL_T002, OPTICAL_T002R, OPTICAL_T003_METHOD_DEV and OPTICAL_SYMBOLIC_T001. Those records have not been rewritten or relocated.

## Historical execution requirements

These are preserved research entry points, not an automatic sequence for rerunning experiments. Some prepare/package scripts refer to original handoff files or local temporary dependencies. Their saved output is the evidence of the completed task. A new execution must first reconcile its dependencies, frozen inputs and the accounted runner's task authorization. When capturing source for a new run, include both the legacy loader and the canonical implementation listed in the manifest.
