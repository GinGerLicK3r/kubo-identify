# Geometric representation and learning pilots

This folder contains exact representation changes and transformer, contrastive and policy-gradient pilots. The saved results do not demonstrate an ML advantage over the classical methods, a complete g/Omega/T reduction, or a new validated Kubo identity. The final nonlinear exports use the manuscript Q/C signs and swapped band labels.

These folders separate supplementary research from the main report deliverables. Historical commands, guards and implementations are preserved; no experiment was rerun during organization. All existing holdout exposures, failures and review states still apply.

## Code

Canonical historical implementations are in `scripts/` below. Use their compatibility entry points from the repository root; do not invoke the moved files directly. The loader preserves the original `__file__`, root discovery, module names and sibling imports.

- [compare_geometric_ml_variants.py](scripts/compare_geometric_ml_variants.py) — entry point `python scripts/compare_geometric_ml_variants.py`
- [complete_geometric_simplification.py](scripts/complete_geometric_simplification.py) — entry point `python scripts/complete_geometric_simplification.py`
- [export_geometric_simplification.py](scripts/export_geometric_simplification.py) — entry point `python scripts/export_geometric_simplification.py`
- [finalize_geometric_simplification.py](scripts/finalize_geometric_simplification.py) — entry point `python scripts/finalize_geometric_simplification.py`
- [geometric_simplify_connection.py](scripts/geometric_simplify_connection.py) — entry point `python scripts/geometric_simplify_connection.py`
- [geometric_simplify_derivatives.py](scripts/geometric_simplify_derivatives.py) — entry point `python scripts/geometric_simplify_derivatives.py`
- [geometric_simplify_graph_variants.py](scripts/geometric_simplify_graph_variants.py) — entry point `python scripts/geometric_simplify_graph_variants.py`
- [geometric_simplify_ml_variants.py](scripts/geometric_simplify_ml_variants.py) — entry point `python scripts/geometric_simplify_ml_variants.py`
- [geometric_simplify_multiband.py](scripts/geometric_simplify_multiband.py) — entry point `python scripts/geometric_simplify_multiband.py`
- [geometric_simplify_nonlinear.py](scripts/geometric_simplify_nonlinear.py) — entry point `python scripts/geometric_simplify_nonlinear.py`
- [geometric_simplify_policy.py](scripts/geometric_simplify_policy.py) — entry point `python scripts/geometric_simplify_policy.py`
- [geometric_simplify_two_band.py](scripts/geometric_simplify_two_band.py) — entry point `python scripts/geometric_simplify_two_band.py`
- [register_geometric_completion.py](scripts/register_geometric_completion.py) — entry point `python scripts/register_geometric_completion.py`
- [register_geometric_export.py](scripts/register_geometric_export.py) — entry point `python scripts/register_geometric_export.py`
- [register_geometric_ml_variants.py](scripts/register_geometric_ml_variants.py) — entry point `python scripts/register_geometric_ml_variants.py`
- [register_geometric_simplification.py](scripts/register_geometric_simplification.py) — entry point `python scripts/register_geometric_simplification.py`
- [run_geometric_simplification.py](scripts/run_geometric_simplification.py) — entry point `python scripts/run_geometric_simplification.py`

## Scientific records

- [GEOMETRIC_SIMPLIFICATION_RESULTS.txt](../../docs/GEOMETRIC_SIMPLIFICATION_RESULTS.txt)

## Saved summaries

`evidence/` contains byte-identical compact copies of saved plans, results and STOP records when available. The original-path and SHA-256 inventory is in [the side-track manifest](../manifest.json). Large arrays, training checkpoints and temporary external installations are not duplicated here. Complete local work remains at its recorded `workflow/work/<task>` location.

## Historical execution requirements

These are preserved research entry points, not an automatic rerun pipeline. Some prepare/package scripts refer to original handoff files or local temporary dependencies. Their saved output is the evidence of the completed task. A new execution must first reconcile its dependencies, frozen inputs and the accounted runner's task authorization. When capturing source for a new run, include both the legacy loader and the canonical implementation listed in the manifest.
