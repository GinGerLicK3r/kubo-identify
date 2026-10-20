# Hard gates and required return

## Gate A: source method actually specified

- Supplemental equation bytes/page labels identified and provenance hashed.
- S1–S20 and S28 transcribed with explicit sign, center, wave-packet normalization and energy-definition conventions.
- The mixed-derivative/moment equivalence proved or refuted under the author's approximation.
- Status may be `BLOCKED_MICROSCOPIC_MOMENT`, with no code simulation.

## Gate B: perturbative order and source-defined observable

- `m0*f2 + m1*f1 + m2*f0` tracked explicitly.
- Source leading-order moment is not incorrectly called a complete pointwise E² answer.
- TR pairing proved for any integrated omissions; otherwise `m1*f1` is labeled a truncated sector.
- Status may be `BLOCKED_ORDER_COMPLETENESS` or `SOURCE_DEFINED_SECTOR_ONLY`.

## Gate C: minimal operator numerical checks (conditional)

- 2-model, <= 4 momentum points/model small operator pilot; no open sweeps.
- All claimed symmetries, positions, gauge and field-step convergences measured and logged.
- RTA test independent from moment code.
- A near-zero response is a valid result; do not replace test models or prune terms.

## Gate D: reusable interface preservation (conditional)

- `ConstructionBackedObservable` conforms to `RawObservable` and the existing dataset builder.
- No generic discovery/model fitting code was copied into benchmark folder.
- No source-final geometric equation appears in raw labels.

## Numerical budget

Last reviewed cumulative `708.8632171001938 / 900 s`. Actual checkout ledger overrides this snapshot. This ticket allows at most **45** new scientific/test subprocess seconds, **20** per command, max one diagnosis-and-rerun cycle; **2** BLAS threads and **1** worker. No full Brillouin-zone simulation, training, symbolic search, or code push.

## Archive

`QCNM_SEMI_T001R_return.zip` with source/transcription, construction proof, order/TR proof, code/tests if executed, actual command logs, cumulative budget, before/after hashes, all unresolved limitations, and one recommended next task. A blocked result is scientifically valid and must not be replaced with a synthetic target.
