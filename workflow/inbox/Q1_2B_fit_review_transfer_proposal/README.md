# Q1_2B fitted-result review and one proposed transfer test

The returned T002 data support scoped acceptance of stage 2. The primary learned
coefficients are (1.0020463772245827, -1.0036633666786445, -1.0077150395439753),
with worst calibration pointwise relative L2 error 0.670574%.

- Q1_2B_T002_REVIEW.md: evidence, source interpretation and limitations.
- Q1_2B_T002_REVIEW_AUDIT.json and recalculated CSVs: independent arithmetic audit
  of frozen inputs/coefficients; no new fit or physics solver was run online.
- Q1_2B_T002_REVIEW_RECORD.json: additive scoped decision, not replacement state.
- evidence/: unchanged small source return files, freeze, state and ledger.
- source_context/: preserved branch definitions/analytic notes, not new physics.
- Q1_2B_T003.md: one bounded proposed new-case test with frozen coefficients.
- PROTECTED_INPUTS.json: exact input and protected-code identities for the task.
- HANDOFF.txt: forward only to authorize that one test in the existing project.

No charts, new predictions, or test-case physics outcomes are in this package.
The new cases are PROPOSED, not executed. The live local repository and ledger
were not changed by this online review. Do not duplicate large old arrays or
reset an old numerical task. Do not execute audit_saved_fit.py locally as part
of T003; it documents the online evidence-only check, not an extra local task.
