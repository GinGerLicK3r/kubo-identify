# Authorized colleague branch reproduction

User requests local reproduction and checking of submitted q2/q4 conductivity claims.

See workflow/outbox/QGEOM_PHU_REPRO_20261022/PLAN_FREEZE.json for exact immutable inputs and bounded checks.
Use the canonical accounted runner. Task allocation 180 seconds within the existing 1200-second project ceiling; 45 seconds per command, two CPU threads, one worker. No budget reset or imported stale remote state. No fits, source changes in the colleague checkout, historical-result overwrites, merge, or push. Reevaluate already-exposed held-out models; do not label them new held-outs. Preserve all failures. The q4 correlator must not be described as a full q4 conductivity.
