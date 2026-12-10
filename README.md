# Quantum geometry project code

This repository collects the computational projects of Wen Li and Phu Nguyen.
The studies begin with a known two-band Q1 benchmark, continue with neural
coefficient learning and explicit library recovery, and extend to a five-band
local Hall correction at order q². This repository contains code, technical
documentation, configurations and frozen reproducibility assets.

## Projects

| Material | Contents |
|---|---|
| [Two-band Q1](deliverables/q1_two_band/) | Sparse baseline, neural tuning, frozen-network distillation and staged energy-library evidence |
| [Multiband Hall q²](deliverables/multiband_q2/) | Named 47-term rational reconstruction, full geometry-aware neural comparison and independent finite-q checks |
| [Side tracks](side_tracks/) | Twelve separate folders for supplementary studies, their code and saved outcomes |

The original Q1_2B program remains the 12-term LASSO/OLS baseline with independent
Kubo labels and numerical projector geometry. The later neural studies and the
multiband extension are separately identified; they do not replace that baseline.
The q² target is the local, ordered-pair conserved-minus-midpoint Hall correction,
not the full integrated conductivity.

## Inspect a fresh checkout

These commands verify file hashes and check Python syntax using the standard library.
They do not train models, generate labels, or rerun historical experiments.

```sh
python scripts/verify_deliverables.py
python scripts/materialize_deliverable_evidence.py --verify-only
```

The category READMEs map each reported result to its code and immutable evidence.
Models, formulas, plans, evaluation arrays and negative results are included.
Use the materializer only when a legacy experiment reader needs the historical
`workflow/work/` paths; it verifies hashes and refuses to replace different files.

The recorded submission environment uses Python 3.13.1:

```sh
python -m venv .venv
# Activate .venv using your shell's normal command.
python -m pip install -r requirements-deliverables.txt
python -m pip install -e .
```

[Environment metadata](deliverables/environment.json) records the installed
versions used during packaging. This is a reproducibility snapshot, not a claim
that every historical run used an identical environment or that all platforms
have been tested. No dependency installation or training was performed for this
organization task. Original experiment commands and their execution guards are
documented in the two study folders; closed task records are retained.

## Code organization

| Directory | Purpose |
|---|---|
| `src/qgeom/` | Shared microscopic labels, numerical geometry, learners, validation and benchmark adapters |
| `scripts/` | Main Q1/q² experiment drivers, integrity tools and compatibility entry points |
| `deliverables/` | Study evidence, code maps and provenance |
| `side_tracks/` | Supplementary experiment implementations, separated by topic |
| `third_party/phu_phase5/` | Attributed, pinned dependency for the multiband catalog and response code |
| `configs/` | Original experiment configurations |
| `workflow/outbox/` | Preserved historical return records |
| `workflow/state.json`, `workflow/budget_ledger.csv` | Scientific review, exposure and calculation accounting |

The historical script names still work through compatibility loaders. Their
implementations now live in the appropriate side-track folder; package import
paths remain stable. Source snapshots, failed gates and exposed-test records are
preserved. The colleague dependency is verified against its exact Git commit and
isolated from the canonical geometry package.

See the [code guide](docs/CODE_GUIDE.md), [framework examples](docs/FRAMEWORK_GUIDE.md),
and [organization record](docs/DELIVERABLES_ORGANIZATION.md) for further detail.
The [branch guide](docs/BRANCHES.md) lists the maintained branches and archived stages.
The original starter kit and workspace recovery backups are outside this Git root.

## Scope of the results

The report distinguishes response prediction, coefficient identification and
extrapolation. Direct rational regression recovers 47 terms within the supplied
catalog. Neural interpolation succeeds in the tested domain, but large-gap
transfer and exact multiband symbolic recovery fail. Neither numerical agreement
nor repository publication establishes a universal analytical identity. Read the
saved evaluation tables, including failed cases, alongside the report.

## AI disclosure

We used ChatGPT (including Codex) and Claude (including Claude Code) extensively
throughout the project. They helped us study the relevant physics and
machine-learning methods, develop and clarify ideas, and organize the project.
We also used them to implement and debug code, prepare figures and documentation,
and discuss derivations and the interpretation of numerical results.
Wen Li and Phu Nguyen are responsible for verifying the calculations, checking
the scientific claims, and explaining the submitted work.

Third-party source attribution is retained in the dependency manifest. Reports
and presentations are maintained separately in Overleaf and local document
folders and are excluded from this repository.
