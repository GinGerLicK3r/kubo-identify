# Additional symbolic-regression methods

This folder contains PhySO, PSE, Sym-Q availability/comparison and general-energy pilots. These are distinct from the report's direct rational reconstruction and neural distillation. Availability limits, unsuccessful recoveries and failed extrapolation remain part of the saved evidence.

This folder separates supplementary research from the main report deliverables. Historical commands, guards and implementations are preserved; no experiment was rerun during organization. All existing holdout exposures, failures and review states still apply.

## Code

Canonical historical implementations are in `scripts/` below. Use their compatibility entry points from the repository root; do not invoke the moved files directly. The loader preserves the original `__file__`, root discovery, module names and sibling imports.

- [audit_general_energy.py](scripts/audit_general_energy.py) — entry point `python scripts/audit_general_energy.py`
- [benchmark_general_energy.py](scripts/benchmark_general_energy.py) — entry point `python scripts/benchmark_general_energy.py`
- [challenge_general_energy.py](scripts/challenge_general_energy.py) — entry point `python scripts/challenge_general_energy.py`
- [hybrid_physo_coefficients.py](scripts/hybrid_physo_coefficients.py) — entry point `python scripts/hybrid_physo_coefficients.py`
- [pilot_physo_time_response.py](scripts/pilot_physo_time_response.py) — entry point `python scripts/pilot_physo_time_response.py`
- [prepare_physo_separated.py](scripts/prepare_physo_separated.py) — entry point `python scripts/prepare_physo_separated.py`
- [pse_environment_check.py](scripts/pse_environment_check.py) — entry point `python scripts/pse_environment_check.py`
- [pse_official_adapter.py](scripts/pse_official_adapter.py) — entry point `python scripts/pse_official_adapter.py`
- [pse_q2_compare.py](scripts/pse_q2_compare.py) — entry point `python scripts/pse_q2_compare.py`
- [report_pse_symq.py](scripts/report_pse_symq.py) — entry point `python scripts/report_pse_symq.py`
- [run_physo_pilot.py](scripts/run_physo_pilot.py) — entry point `python scripts/run_physo_pilot.py`
- [train_physo_invariant.py](scripts/train_physo_invariant.py) — entry point `python scripts/train_physo_invariant.py`
- [validate_physo_invariant.py](scripts/validate_physo_invariant.py) — entry point `python scripts/validate_physo_invariant.py`

## Scientific records

- [NEURAL_SYMBOLIC_PILOT.md](../../docs/NEURAL_SYMBOLIC_PILOT.md)
- [INVARIANT_PHYSO_RESULTS.md](../../docs/INVARIANT_PHYSO_RESULTS.md)
- [GENERAL_ENERGY_BENCHMARK.md](../../docs/GENERAL_ENERGY_BENCHMARK.md)

## Saved summaries

`evidence/` contains byte-identical compact copies of saved plans, results and STOP records when available. The original-path and SHA-256 inventory is in [the side-track manifest](../manifest.json). Large arrays, training checkpoints and temporary external installations are not duplicated here. Complete local work remains at its recorded `workflow/work/<task>` location.

## Historical execution requirements

These are preserved research entry points, not an automatic rerun pipeline. Some prepare/package scripts refer to original handoff files or local temporary dependencies. Their saved output is the evidence of the completed task. A new execution must first reconcile its dependencies, frozen inputs and the accounted runner's task authorization. When capturing source for a new run, include both the legacy loader and the canonical implementation listed in the manifest.
