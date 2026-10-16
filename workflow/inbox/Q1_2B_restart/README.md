# Q1_2B restart: two-band, static interband kernel through first order in q

Prepared October 15, 2026. This is a new scientific branch in the EXISTING project,
not a replacement repository, blank state, reset budget, or neural-network task.
It contains derivations, a scope amendment, and one proposed execution ticket.
No new physics calculation or regression has been run online for this branch.

## Read and use

1. Read SCOPE_AMENDMENT.md and SOURCE_CONTRACT.md.
2. Read ANALYTIC_NOTES.md for the derivation and the separate diagnostic formulas.
3. Forward HANDOFF.txt with this folder to authorize only Q1_2B_T001 v1.0 locally.
4. Return Q1_2B_T001_return.zip. Stop before coefficient fitting.

Use the existing repository's instructions, source/test layout, timeout runner,
lock, and append-only ledger. Names here are proposed task filenames, not a claim
that a runnable command has already been implemented. The local executor must
implement a task interface before reporting its actual executed command.

## Question and stages

The first-order nontrivial quantity is the symmetric xy/yx coefficient of the
manuscript's REDUCED STATIC INTERBAND PARAMAGNETIC kernel. The antisymmetric Hall
channel is a zeroth-order Berry-curvature calibration and a first-order zero
control. This is not the complete static symmetric conductivity.

- Here: fix the source convention and derive the expected local identity.
- Q1_2B_T001: independently implement the Kubo labels and numerical projector
  features; validate them on three fixed scalar-tilt controls and three grids.
- Later, separately ticketed: fit three shared coefficients from SAVED pointwise
  arrays, without imposing the paper's coefficient values.
- Later, separately ticketed: freeze the coefficients and test new geometry /
  scalar-dispersion cases, with integrated consistency checks.

Only the first numerical ticket is supplied. There is no automatic continuation.
The later roadmap is not permission to compute more cases, fits, or figures.

## Evidence and provenance

The attached manuscript is the user-supplied version, not an asserted published
or corrected edition. SOURCE_CONTRACT.md identifies the inspected equations and
scope. Prior evidence files are historical snapshots ONLY. They must never be
copied over the live state or ledger. The CP4 acceptance record remains historical
and is incorporated only if not already reflected in matching local history.

The last reviewed project consumption is 69.827745500 seconds. The live ledger
may be newer. The project ceiling remains 600 seconds; T001 permits at most 90
aggregate numerical/test/control seconds and 45 seconds per command, reduced by
remaining limits. These are allowances, not runtime, monetary, or AI-usage claims.
