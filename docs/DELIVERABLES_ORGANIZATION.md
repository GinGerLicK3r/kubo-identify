# Final-deliverable organization, December 8, 2026

The user requested that the GitHub code repository follow the Overleaf slides
and final report, with side tracks in separate folders and necessary local work
published. This is a maintenance and publication task, not a new experiment.

## Editorial source

Both documents belong to the same
[Overleaf project](https://www.overleaf.com/project/6b0c53dfff29986c18b3674a).
The current project source and compiled report were downloaded through Overleaf
on December 8. `final-report/main_report.tex` includes the full 47-term appendix,
Hamiltonian/BZ and Kubo background, and expanded AI disclosure. `complete.tex`
selects the current presentation. Older local drafts were not used as the final
submission source. Document manifests record the exact exported bytes.

## Publication contents

- `deliverables/report/` and `deliverables/slides/` contain the editorial snapshot.
- `deliverables/q1_two_band/` and `deliverables/multiband_q2/` contain evidence and
  code maps for the reported studies, including failed extrapolation/recovery.
- `side_tracks/` separates supplementary experiment implementations into twelve
  topic folders. Original `scripts/` names remain compatibility entry points;
  their path context and execution guards are preserved.
- `third_party/phu_phase5/` packages the necessary colleague dependency, pinned
  to `3efde62a59568d58a85e7b9e951794baebe551d2`. Exact source snapshots and
  isolated import adaptations are separately recorded.
- Five main neural drivers now use installed libraries rather than prepend
  ignored temporary dependency directories. Only those path insertions changed;
  their original and new hashes are recorded in
  `deliverables/provenance/portable_import_changes.json`.

The established `qgeom` package hierarchy and benchmark import paths remain.
Historical workflow records are not relocated: preserving their paths avoids
breaking provenance, source hashes and recorded commands. Compact evidence was
copied with SHA-256 manifests; the materializer restores legacy input paths only
after validation and refuses different existing bytes.

## Preserved state and limits

Scientific use remains **2852.480490700791 / 3000 seconds** at publication.
No labels, fits, training, symbolic searches or new holdouts were generated.
Scientific acceptance, exposure histories, failed gates, STOP records, ledger
values and original archived evidence remain unchanged by this maintenance.
Pre-existing local state/ledger updates are included so publication reflects
the completed December studies.

Validation covers syntax, hashes, source/dependency preservation, compatibility
loaders, document assets and repository links. It does not claim a fresh replay
of every experiment. A recorded environment with pinned direct dependencies is
included; a clean installation on every operating system was not tested.

The full historical research workspaces, duplicate ZIP returns, temporary
dependency installations, stale local editorial drafts, rendered page previews,
and workspace recovery backups are not bulk-published. They remain local.
Supplementary folders are historical studies, not a promise of turnkey replay
of every experiment or availability of every optional external solver.

The publication uses an ordinary new branch,
`deliverables/final-report-2026-12-08`. Main and the colleague's branches are
preserved; no history is rewritten.
