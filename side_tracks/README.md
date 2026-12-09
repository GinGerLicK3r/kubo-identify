# Supplementary research and side tracks

The final report focuses on two-band Q1 and multiband Hall q² comparisons. The folders below retain the other studies, including unsuccessful checks and incomplete source-gated work. They are not additional claims of the submitted report.

| Folder | Study |
|---|---|
| [adaptive_sampling](adaptive_sampling/) | Adaptive sampling comparisons |
| [neural_symbolic_methods](neural_symbolic_methods/) | Additional symbolic-regression methods |
| [geometric_simplification](geometric_simplification/) | Geometric representation and learning pilots |
| [dc_qpair](dc_qpair/) | Finite-broadening DC q-pair charts |
| [dc_response](dc_response/) | Mitscherling DC coefficient discovery |
| [optical_response](optical_response/) | Absorptive optical-response studies |
| [nonlinear_hall](nonlinear_hall/) | Ulrich nonlinear Hall studies |
| [orbital_magnetization](orbital_magnetization/) | Finite-sample orbital magnetization |
| [higher_harmonics](higher_harmonics/) | Third- and fifth-harmonic optical studies |
| [hybrid_comparison](hybrid_comparison/) | Earlier hybrid-method comparison |
| [colleague_reproduction](colleague_reproduction/) | Earlier colleague-branch reproduction |
| [source_gated_studies](source_gated_studies/) | Xiang and QCNM source-gated studies |

## Preservation and execution

The scientific implementations were moved byte-for-byte. Historical `scripts/*.py` commands remain small loaders so recorded commands and sibling imports continue to resolve. [manifest.json](manifest.json) records every original entry point, canonical implementation, content hash and compact evidence copy. The helper is [scripts/_side_track_compat.py](../scripts/_side_track_compat.py).

Reusable benchmark modules remain in `src/qgeom/benchmarks/`; original frozen returns remain in `workflow/outbox/`. This organization changes neither the scientific ledger nor review/exposure status. Historical preparation and package scripts retain original handoff paths and should not be run as a fresh submission pipeline. Read each study's README before interpreting or executing it.
