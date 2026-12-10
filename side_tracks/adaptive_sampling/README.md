# Adaptive sampling comparisons

Adaptive point selection and L1 sampling diagnostics are supplementary experiments, separate from the frozen report comparisons.

These folders separate supplementary research from the main report deliverables. Historical commands, guards and implementations are preserved; no experiment was rerun during organization. All existing holdout exposures, failures and review states still apply.

## Code

Canonical historical implementations are in `scripts/` below. Use their compatibility entry points from the repository root; do not invoke the moved files directly. The loader preserves the original `__file__`, root discovery, module names and sibling imports.

- [adaptive_kubo_sampling.py](scripts/adaptive_kubo_sampling.py): entry point `python scripts/adaptive_kubo_sampling.py`
- [adaptive_q2_l1.py](scripts/adaptive_q2_l1.py): entry point `python scripts/adaptive_q2_l1.py`
- [adaptive_q2_sampling.py](scripts/adaptive_q2_sampling.py): entry point `python scripts/adaptive_q2_sampling.py`
- [audit_adaptive_online.py](scripts/audit_adaptive_online.py): entry point `python scripts/audit_adaptive_online.py`
- [plot_adaptive_sampling.py](scripts/plot_adaptive_sampling.py): entry point `python scripts/plot_adaptive_sampling.py`
- [refit_q2_sampling_l1.py](scripts/refit_q2_sampling_l1.py): entry point `python scripts/refit_q2_sampling_l1.py`
- [report_q2_sampling.py](scripts/report_q2_sampling.py): entry point `python scripts/report_q2_sampling.py`

## Saved summaries

`evidence/` contains byte-identical compact copies of saved plans, results and STOP records when available. The original-path and SHA-256 inventory is in [the side-track manifest](../manifest.json). Large arrays, training checkpoints and temporary external installations are not duplicated here. Complete local work remains at its recorded `workflow/work/<task>` location.

## Historical execution requirements

These are preserved research entry points, not an automatic sequence for rerunning experiments. Some prepare/package scripts refer to original handoff files or local temporary dependencies. Their saved output is the evidence of the completed task. A new execution must first reconcile its dependencies, frozen inputs and the accounted runner's task authorization. When capturing source for a new run, include both the legacy loader and the canonical implementation listed in the manifest.
