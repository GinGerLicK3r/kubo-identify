# Third- and fifth-harmonic optical studies

Higher electric-field-order calibration, flat-band candidate discovery and exact differential-algebra certificates. These are outside the final report's main spatial-dispersion comparison. The proof remains limited to its stated clean, flat, filled one-dimensional two-band model.

These folders separate supplementary research from the main report deliverables. Historical commands, guards and implementations are preserved; no experiment was rerun during organization. All existing holdout exposures, failures and review states still apply.

## Code

Canonical historical implementations are in `scripts/` below. Use their compatibility entry points from the repository root; do not invoke the moved files directly. The loader preserves the original `__file__`, root discovery, module names and sibling imports.

- [check_flat_optical.py](scripts/check_flat_optical.py): entry point `python scripts/check_flat_optical.py`
- [check_harmonic_current.py](scripts/check_harmonic_current.py): entry point `python scripts/check_harmonic_current.py`
- [flat_algebra_admin.py](scripts/flat_algebra_admin.py): entry point `python scripts/flat_algebra_admin.py`
- [flat_optical_admin.py](scripts/flat_optical_admin.py): entry point `python scripts/flat_optical_admin.py`
- [harmonic_pilot_admin.py](scripts/harmonic_pilot_admin.py): entry point `python scripts/harmonic_pilot_admin.py`
- [prove_flat_optical.py](scripts/prove_flat_optical.py): entry point `python scripts/prove_flat_optical.py`
- [run_flat_optical.py](scripts/run_flat_optical.py): entry point `python scripts/run_flat_optical.py`
- [run_harmonic_pilot.py](scripts/run_harmonic_pilot.py): entry point `python scripts/run_harmonic_pilot.py`

## Scientific records

- [HIGH_ORDER_OPTICAL_CURRENT.md](../../docs/HIGH_ORDER_OPTICAL_CURRENT.md)
- [FLAT_BAND_HARMONIC_DISCOVERY.md](../../docs/FLAT_BAND_HARMONIC_DISCOVERY.md)
- [FLAT_BAND_GEOMETRIC_DERIVATION.md](../../docs/FLAT_BAND_GEOMETRIC_DERIVATION.md)
- [BLOCH_CURVE_GEOMETRY.md](../../docs/BLOCH_CURVE_GEOMETRY.md)

Original archived returns remain under `workflow/outbox/`: QGEOM_EFIELD35_PILOT_20261022, QGEOM_FLAT_E5_DISCOVERY_20261023 and QGEOM_FLAT_E5_ALGEBRA_20261024. Those records have not been rewritten or relocated.

## Historical execution requirements

These are preserved research entry points, not an automatic sequence for rerunning experiments. Some prepare/package scripts refer to original handoff files or local temporary dependencies. Their saved output is the evidence of the completed task. A new execution must first reconcile its dependencies, frozen inputs and the accounted runner's task authorization. When capturing source for a new run, include both the legacy loader and the canonical implementation listed in the manifest.
