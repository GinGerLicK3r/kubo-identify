# Two-band Q1 workflow records

`inbox/Q1_2B*` holds the manuscript, specifications, and review decisions.
`outbox/Q1_2B_T001` through `Q1_2B_T006` are immutable completed-result packets.
Their embedded source and old instruction snapshots are historical evidence,
not active project guidance. Use the repository AGENTS.md and state.json.

The original budget ledger is preserved intact, including older accounting
entries. Removed optical-absorption work is not an active workflow. Do not reset
the ledger or relabel already exposed Hamiltonians as fresh validation/test data.

Current discovery: T005 selected columns [0, 3, 7]; T006 evaluated the frozen
expression on H7/H8 without fitting. T006 numerical criteria passed, scientific
review remains pending. `python -m qgeom verify` audits these saved packets
without rerunning numerical experiments.
# Publication policy

Source, configuration, current state, the cumulative ledger and compact return
reports are published on the existing review branch. Large duplicate return ZIPs
and untracked numerical caches remain local. `ARTIFACT_INDEX.json` records archive
sizes and SHA-256 values, plus the compact files included in this update. Existing
tracked scientific evidence remains unchanged. A compact report alone does not
replace its full local return packet for detailed scientific review.
