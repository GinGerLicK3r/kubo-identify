# ULRICH_NLHE_T007R — solver audit return

Task: `ULRICH_NLHE_T007R_SOLVER_AUDIT`, ticket version 1.0. Outcome: **NUMERICAL_IMPLEMENTATION_INCONCLUSIVE**.

The weighted orthogonal backend failed the prescribed S2 synthetic control before its
first homogeneous solve: recurrence reconstruction relative error was
**4.146605218086191e-10**, exceeding the frozen **1e-10** safeguard.
Orthogonality remained 3.726922740976461e-16. No S2 stabilized prediction,
DEVELOPMENT score, or pole screen exists. No physical-table shortlist fit ran.
This does not establish a degree-capacity limit or an error in the physical coefficients.

## What changed and what was checked

The existing monomial solver gained opt-in best-TRAIN-iterate retention and audit
diagnostics while keeping its defaults. A generic weighted Arnoldi / stabilized SK
backend stores parent multi-indices and both reorthogonalization contributions, uses
recurrence evaluation at new points, and reports homogeneous null-space diagnostics.
A separate adapter freezes TRAIN-only selection, rejects reserved IDs before file I/O,
and applies the unchanged coefficient and pole gates. The numerical method and source
mapping are in `current_source/docs/ULRICH_NLHE_SOLVER_AUDIT.md`.
The allowed reference was [Hokanson, arXiv:2009.10803v1](https://arxiv.org/pdf/2009.10803v1),
sections 1–2. No physics-answer lookup was performed.

All two- and eight-degree full-rank basis fixture checks passed. The largest recorded
fixture error was 1.0844412432283101e-14 (monomial-span projection); distinct-coordinate
evaluation also passed. Five returned models passed JSON roundtrip, arbitrary-name
and TRAIN-only affine checks. Stabilized model invalid-domain rejection passed.
The adapter rejected four reserved/invalid-ID requests before loading values.
Three prior repair assertions were reused from saved evidence. Their old process
timeout remains preserved; it was not rerun. The recognition function's AST and
eligibility caller were unchanged. No constant recognition was invoked.

| Backend | Synthetic control | Distinct-point relative L2 | Result |
|---|---|---:|---|
| A | S1 | 9.76147e-16 | PASS |
| A | S2 | 2.26177e-15 | PASS |
| A | S3 | 2.84903e-16 | PASS |
| B | S1 | 4.60105e-16 | PASS |
| B | S2 | not evaluated | FAIL: recurrence invariant |
| B | S3 | 3.6915e-16 | PASS |

These are implementation controls using the fixed TRAIN/DEVELOPMENT coordinate
locations, not physical targets. A is the longer monomial iteration; B is the
stabilized basis. The three A controls and B S1/S3 each completed 20 steps.
B S2 failed before its first solve: 100 linear solves total, six attempted controls,
five saved selected models. Full histories, singular spectra, true/cross-multiplied
residuals, denominator sensitivity and numerical pole screens accompany the models.
The coefficient pointwise gates remain separately reported; synthetic passage uses
the required distinct-point relative-L2 gate and finite pole screen.

## Failure and one orchestration repair

The original control loop continued to B S3 after B S2 failed. This violated the
instruction to stop using allowance after a decisive blocker. B S3 took
0.00881769997068 seconds inside the fully accounted command.
It is retained as post-failure evidence, not justification to continue. There were
no subsequent scientific commands and no physical fits. `PROTOCOL_DEVIATION.json`
preserves the chronology and actual error.

One diagnosed repair added an immediate break after a failed B control. It changes
no solver or numerical threshold. This guard was reviewed as a source diff but was
**not runtime-tested**: the decisive failure closes the task, and all six allowed
synthetic fits were consumed. `executed_source/` is the exact source that produced
the saved results; `current_source/` includes that untested fail-fast guard. The
original source freeze remains unchanged and `REPAIR_01_RECORD.json` links both.

## Scope, budget and existing evidence

The original archive and exposed-table hashes matched the handoff. No earlier T007R
attempt existed. The 24 fixed pairs were selected solely by saved true TRAIN relative
L2, parameter count, p+q, p, q, excluding the original rank rejections and numerical
zero channels. `SHORTLIST_FREEZE.json` records the selection; cached baseline models
are included. `baseline_comparison.csv` explicitly marks all 48 comparator slots
**NOT_RUN_SYNTHETIC_GATE_FAILED**. Their DEVELOPMENT scores never selected a degree.
The three original numerical-zero classifications are unchanged.

Scientific/test/control subprocess usage: **6.681132300000 / 30 seconds**.
The one command failed with exit code 1, without timeout, within its 12-second request
and the 15-second command cap. Peak recorded worker RSS: 59785216 bytes.
Project cumulative usage: **863.082013200137 / 900 seconds**;
remaining 36.917986799863 seconds. All failure time is charged.
The unused task allowance is not permission to continue. The ledger was appended,
never reset. Administrative hashing, copying and report generation did no new
scientific calculation. Two numerical threads and one CPU worker were used.

No Kubo/geometry/tomography generation, combined-128 refit, new zero classification,
reserved target/feature/prediction access, full response assembly, constant recognition,
neural training, installation, agent, commit or push occurred. The 907 protected T007
files and original archive were verified unchanged, including rejected models,
the original recognition deviation and repair-timeout record. Earlier task state
entries and statuses were preserved.

## Reproduction and review

Actually executed from `D:\Machine Learning And Quantum Geometry\quantum_geometry_discovery`:

```powershell
C:/Users/goose/AppData/Local/Programs/Python/Python313/python.exe -B scripts/run_framework_checks.py --task ULRICH_NLHE_T007R_SOLVER_AUDIT --timeout 12 controls-01 -m qgeom.benchmarks.ulrich_nlhe.solver_audit_run controls
```

The saved exit status, stdout/stderr, command environment, Python/NumPy/SciPy versions
and configuration are in `controls-01/`. This is an execution record, not an instruction
to bypass the now-closed task. Repeating it in this live repository is deliberately
blocked. Code, frozen inputs, cached models and diffs allow review of the execution.
`reproduction_commands.json` also gives the read-only archive verification command.
No claim of same-degree physical recovery, a global optimum, or an analytical identity
is made. Return for online review; no next scientific task is authorized.
