# Canonical machine learning program

"Machine learning program", "machine learning project", "Kubo identity repository",
and "kubo-identify" mean this Q1_2B two-band project exclusively. Remote:
https://github.com/GinGerLicK3r/kubo-identify.git

## Scientific scope

Use the supplied Nguyen-Kozii manuscript's reduced static interband paramagnetic
kernel, through first order in external q_x, in the symmetric xy/yx channel.
Generate labels through the independent matrix/Kubo path. Construct geometry
from numerical projector differences. Learn coefficients in the fixed 12-term
energy/geometric library using LASSO and least-squares refits, then test frozen
coefficients on separate Hamiltonians. There is no trained neural network.
The user chose on 2026-10-16 to document this existing sparse model.

## Current evidence and authorization

Read workflow/state.json and workflow/budget_ledger.csv before scientific work.
Q1_2B_T001-T005 have scoped acceptance. T006's frozen H7/H8 predictions passed
their numerical criteria and await scientific review. H1-H8 are already exposed;
none are fresh tests for a newly tuned model. Preserve frozen Q1 outbox packets,
selection/exposure records, and the cumulative historical ledger.

The 2026-10-16 user request authorizes repository cleanup, documentation,
read-only evidence verification, GitHub publication, and a revised PDF. It does
not authorize a new physics sweep, refitting completed trials, or neural training.
Implement new scientific experiments only after an explicit user request.
Do not run tests/test_q1*.py casually: these are accounted historical experiments.
Use python -m qgeom verify and tests/test_evidence.py for portable, read-only checks.

## Project organization

- src/qgeom/q1*.py: scientific implementation and historical ticket evaluators.
- configs/Q1_2B_*.json: frozen numerical experiment specifications.
- workflow/inbox/Q1_2B*: source manuscript, specifications, and reviews.
- workflow/outbox/Q1_2B*: immutable results and exact executed-source snapshots.
- workflow/work/Q1_2B*: local historical working files, ignored by Git.
- docs/: current physics and usage; output/pdf/: current paper.

Old instruction copies inside immutable evidence describe past execution only;
they do not override these current instructions or authorize reruns. The generic
susceptibility/STLSQ package and optical-absorption branch are retired from the
active source. Do not reintroduce them as this project. Preserve unrelated user
work and the original starter kit outside the repository. Use one coding agent.
