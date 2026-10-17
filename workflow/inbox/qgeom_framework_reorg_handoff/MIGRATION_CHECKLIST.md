# MIGRATION_CHECKLIST

## Phase 1 — inventory

- [ ] Map current source files to scientific responsibilities.
- [ ] Identify duplicate implementations.
- [ ] Identify benchmark-specific imports leaking into generic modules.
- [ ] Identify all existing public scripts/tests.
- [ ] Record baseline test command and results.

## Phase 2 — generic primitives

- [ ] Extract model/domain/band interfaces.
- [ ] Extract raw-observable base interface.
- [ ] Extract structural channel interface.
- [ ] Extract tomography.
- [ ] Extract dependency selection.
- [ ] Extract smooth coefficient learner.
- [ ] Extract coverage/freeze/provenance utilities.
- [ ] Extract result/serialization objects.

## Phase 3 — benchmark adapters

- [ ] Q1/Phu adapter.
- [ ] Mitscherling adapter.
- [ ] Preserve benchmark configs.
- [ ] Preserve evidence directories untouched.

## Phase 4 — compatibility

- [ ] Update imports.
- [ ] Add minimal compatibility shims where necessary.
- [ ] Remove duplicate active implementations.
- [ ] Add deprecation comments.

## Phase 5 — tests

- [ ] Unit tests pass.
- [ ] Import-boundary tests pass.
- [ ] Serialization tests pass.
- [ ] Q1 smoke test passes.
- [ ] Mitscherling tomography smoke test passes.
- [ ] Synthetic functional-discovery smoke test passes.

## Phase 6 — docs

- [ ] README.
- [ ] architecture.
- [ ] workflow.
- [ ] adding observable.
- [ ] adding structures.
- [ ] examples.

## Phase 7 — return

- [ ] Record final tree.
- [ ] Record test commands/logs.
- [ ] Record git status.
- [ ] Package `QGEOM_FRAMEWORK_REORG_return.zip`.
