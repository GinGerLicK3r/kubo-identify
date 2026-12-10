# Repository connection

Canonical local root: `D:\Machine Learning And Quantum Geometry\quantum_geometry_discovery`.
Remote: `https://github.com/GinGerLicK3r/kubo-identify.git`.
The existing Git history was retained when the tree was replaced with the
two-band Q1 workflow. The old `v0.1.0` tag belongs to the retired generic demo;
current project identity and instructions are in this tree's README.md and AGENTS.md.

## Current branches

Use `main` for the organized project code, documentation and saved evidence.
`feature/phu-phase5` retains Phu Nguyen's separate development history. Its
implementation has not been merged wholesale into `main`; the pinned dependency
in `third_party/phu_phase5/` records the code used by the organized projects.

Completed branches are preserved as `archive/2026-12-10/<former-branch-name>`
tags. The [branch guide](docs/BRANCHES.md) lists their original tips and explains
how to inspect or resume them. Archive tags are historical snapshots, not active
development branches.

## Earlier publication

The cleanup and revised supplement were originally published on
`feature/two-band-workflow`. On 2026-10-16 the user chose to keep that work on a
review branch and leave remote `main` unchanged. The branch organization requested
on 2026-12-10 supersedes that arrangement: `main` now contains the organized code.

## Before committing

Run `git status -sb`, review `git diff`, and run the portable evidence checks
before committing. Stage only intended paths. Do not force-push or rewrite old
scientific history. Frozen outbox packets must not be edited. New artifacts
must use fresh directories. Machine-specific work caches stay ignored.
