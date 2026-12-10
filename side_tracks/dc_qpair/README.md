# Finite-broadening DC q-pair charts

Local q-pair chart generation, reduction and Brillouin-zone checks for the separate finite-broadening DC study.

These folders separate supplementary research from the main report deliverables. Historical commands, guards and implementations are preserved; no experiment was rerun during organization. All existing holdout exposures, failures and review states still apply.

## Code

Canonical historical implementations are in `scripts/` below. Use their compatibility entry points from the repository root; do not invoke the moved files directly. The loader preserves the original `__file__`, root discovery, module names and sibling imports.

- [check_dc_chart_reduction.py](scripts/check_dc_chart_reduction.py): entry point `python scripts/check_dc_chart_reduction.py`
- [check_dc_qpair_bz.py](scripts/check_dc_qpair_bz.py): entry point `python scripts/check_dc_qpair_bz.py`
- [export_dc_chart.py](scripts/export_dc_chart.py): entry point `python scripts/export_dc_chart.py`
- [qpair_stencil.py](scripts/qpair_stencil.py): entry point `python scripts/qpair_stencil.py`
- [reduce_dc_chart.py](scripts/reduce_dc_chart.py): entry point `python scripts/reduce_dc_chart.py`
- [render_dc_chart.py](scripts/render_dc_chart.py): entry point `python scripts/render_dc_chart.py`
- [render_dc_mixed.py](scripts/render_dc_mixed.py): entry point `python scripts/render_dc_mixed.py`
- [run_dc_kubo_qpair.py](scripts/run_dc_kubo_qpair.py): entry point `python scripts/run_dc_kubo_qpair.py`
- [run_dc_qpair_av.py](scripts/run_dc_qpair_av.py): entry point `python scripts/run_dc_qpair_av.py`

## Scientific records

- [DC_QPAIR_LOCAL_CHART.md](../../docs/DC_QPAIR_LOCAL_CHART.md)
- [dc_qpair_chart/README.md](../../docs/dc_qpair_chart/README.md)

## Saved summaries

`evidence/` contains byte-identical compact copies of saved plans, results and STOP records when available. The original-path and SHA-256 inventory is in [the side-track manifest](../manifest.json). Large arrays, training checkpoints and temporary external installations are not duplicated here. Complete local work remains at its recorded `workflow/work/<task>` location.

## Historical execution requirements

These are preserved research entry points, not an automatic sequence for rerunning experiments. Some prepare/package scripts refer to original handoff files or local temporary dependencies. Their saved output is the evidence of the completed task. A new execution must first reconcile its dependencies, frozen inputs and the accounted runner's task authorization. When capturing source for a new run, include both the legacy loader and the canonical implementation listed in the manifest.
