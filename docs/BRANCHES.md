# Branches and archived work

The repository has two maintained branches:

| Branch | Purpose |
|---|---|
| [`main`](https://github.com/GinGerLicK3r/kubo-identify/tree/main) | Organized project code, technical documentation and saved reproducibility evidence; the default branch |
| [`feature/phu-phase5`](https://github.com/GinGerLicK3r/kubo-identify/tree/feature/phu-phase5) | Phu Nguyen's separate multiband development history |

The phase-5 history has not been merged wholesale into `main`. The organized
projects use the attributed dependency in `third_party/phu_phase5/`, pinned to
`3efde62a59568d58a85e7b9e951794baebe551d2`.

## Archived branches

On December 10, 2026, the completed branch tips below were preserved as tags
before their redundant branch names were removed. Each tag points to the exact
commit recorded here. The earlier Phu phases are ancestors of phase 5; the other
archived branches are ancestors of the organized code on `main`.

| Former branch | Archive tag | Commit |
|---|---|---|
| `deliverables/final-report-2026-12-08` | `archive/2026-12-10/deliverables/final-report-2026-12-08` | `2731a67412b55bd34c12503e362327272fbbc435` |
| `feature/framework-examples-2026-10-21` | `archive/2026-12-10/feature/framework-examples-2026-10-21` | `fceb6a0b63e87f84ad62f0b9af8e5e7b6b484bcb` |
| `feature/two-band-workflow` | `archive/2026-12-10/feature/two-band-workflow` | `0103a9321a50e577ec3eb90f4445c40c26eda4fc` |
| `feature/phu-phase0` | `archive/2026-12-10/feature/phu-phase0` | `1bd168499be640cfb3f76375bbde78f9f873d56f` |
| `feature/phu-phase1` | `archive/2026-12-10/feature/phu-phase1` | `4278e633da1279bdf1a80398ce63a90bc2a017ec` |
| `feature/phu-phase1b` | `archive/2026-12-10/feature/phu-phase1b` | `98fa753cd002091b8e8de5d84cadcb7f6bd042a1` |
| `feature/phu-phase2` | `archive/2026-12-10/feature/phu-phase2` | `82601666d111b70e87805df7a5553cbe5b177708` |
| `feature/phu-phase2b` | `archive/2026-12-10/feature/phu-phase2b` | `b828d9e4bea70ddf5c670b3ac66988d0534c5411` |
| `feature/phu-phase3` | `archive/2026-12-10/feature/phu-phase3` | `4483471e5db5f3b46d74cefa2ae3a964167c22fe` |
| `feature/phu-phase4` | `archive/2026-12-10/feature/phu-phase4` | `d9947ab1706eb15f5928ce96ab292bafef150d65` |

`main` advanced from `ed9b27fcfaea9793e3cd4f38b290f61544f9dde2` by a
fast-forward. No commits were rewritten. The `v0.1.0` tag still belongs to the
retired generic demo and is not a release of the current Q1 project. Local review
worktrees and their branches remain intact.

## Inspect or resume archived work

Fetch the archive tags and remove stale remote-tracking names:

```sh
git fetch origin --prune --tags
```

Inspect a historical tip without changing the working tree:

```sh
git show archive/2026-12-10/feature/phu-phase2
```

To resume that work, create a new branch from its tag:

```sh
git switch -c research/phu-phase2-followup archive/2026-12-10/feature/phu-phase2
```

Keep archive tags fixed. New work should use a short-lived branch named for the
change, such as `docs/<topic>`, `fix/<topic>` or `research/<topic>`. Merge reviewed
work into the appropriate maintained branch, then remove the completed branch.
Scientific experiment records, review states and frozen evidence retain their
existing preservation rules.
