# Mitscherling DC coefficient discovery

Earlier longitudinal DC calibration, tomography and coefficient-function studies. The failed bias/smooth/global-transfer attempts and later continuous-domain result remain separate historical outcomes; their scientific review states are unchanged.

These folders separate supplementary research from the main report deliverables. Historical commands, guards and implementations are preserved; no experiment was rerun during organization. All existing holdout exposures, failures and review states still apply.

## Code

Canonical historical implementations are in `scripts/` below. Use their compatibility entry points from the repository root; do not invoke the moved files directly. The loader preserves the original `__file__`, root discovery, module names and sibling imports.

- [package_mits_dc.py](scripts/package_mits_dc.py): entry point `python scripts/package_mits_dc.py`
- [package_mits_dc_bias.py](scripts/package_mits_dc_bias.py): entry point `python scripts/package_mits_dc_bias.py`
- [package_mits_dc_continuous.py](scripts/package_mits_dc_continuous.py): entry point `python scripts/package_mits_dc_continuous.py`
- [package_mits_dc_dependencies.py](scripts/package_mits_dc_dependencies.py): entry point `python scripts/package_mits_dc_dependencies.py`
- [package_mits_dc_smooth.py](scripts/package_mits_dc_smooth.py): entry point `python scripts/package_mits_dc_smooth.py`
- [package_mits_dc_tomography.py](scripts/package_mits_dc_tomography.py): entry point `python scripts/package_mits_dc_tomography.py`
- [prepare_mits_dc.py](scripts/prepare_mits_dc.py): entry point `python scripts/prepare_mits_dc.py`
- [prepare_mits_dc_bias.py](scripts/prepare_mits_dc_bias.py): entry point `python scripts/prepare_mits_dc_bias.py`
- [prepare_mits_dc_continuous.py](scripts/prepare_mits_dc_continuous.py): entry point `python scripts/prepare_mits_dc_continuous.py`
- [prepare_mits_dc_dependencies.py](scripts/prepare_mits_dc_dependencies.py): entry point `python scripts/prepare_mits_dc_dependencies.py`
- [prepare_mits_dc_smooth.py](scripts/prepare_mits_dc_smooth.py): entry point `python scripts/prepare_mits_dc_smooth.py`
- [prepare_mits_dc_tomography.py](scripts/prepare_mits_dc_tomography.py): entry point `python scripts/prepare_mits_dc_tomography.py`

## Scientific records

- [MITSCHERLING_DC.md](../../docs/MITSCHERLING_DC.md)
- [COEFFICIENT_TOMOGRAPHY.md](../../docs/COEFFICIENT_TOMOGRAPHY.md)
- [SMOOTH_COEFFICIENT_DISCOVERY.md](../../docs/SMOOTH_COEFFICIENT_DISCOVERY.md)
- [SPECTRAL_DEPENDENCY_SELECTION.md](../../docs/SPECTRAL_DEPENDENCY_SELECTION.md)
- [CONTINUOUS_COEFFICIENT_FUNCTIONS.md](../../docs/CONTINUOUS_COEFFICIENT_FUNCTIONS.md)

Original archived returns remain under `workflow/outbox/`: MITS_DC_T001 through MITS_DC_T003R3. Those records have not been rewritten or relocated.

## Historical execution requirements

These are preserved research entry points, not an automatic sequence for rerunning experiments. Some prepare/package scripts refer to original handoff files or local temporary dependencies. Their saved output is the evidence of the completed task. A new execution must first reconcile its dependencies, frozen inputs and the accounted runner's task authorization. When capturing source for a new run, include both the legacy loader and the canonical implementation listed in the manifest.
