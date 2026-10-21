# ULRICH_NLHE_T007S_CACHE_REPAIR — return, version 1.0

**Status: CANDIDATE_FROZEN_ON_EXPOSED_DATA.** The cache repair and local replay
completed. All 512 response blocks pass the original gates, covering 16,384
predicted values from the existing 128 exposed spectra. A new
`STRUCTURED_CANDIDATE_FREEZE.json` was written only in this repair workspace.
The original T007S remains `NUMERICAL_IMPLEMENTATION_INCONCLUSIVE`, with its
STOP, missing-cache traceback and interpreter failure preserved.

## What changed

The original response stage expected nonexistent measured_tensors.npz. The new
task adapter reads the actual 256 T006 per-group cache files and aligns rows by
local_indices. It validates IDs before I/O, checks hash, dtype, shape and index
sets, then selects the corresponding cached feature rows. A small reusable
schema loader implements those checks. The existing stable evaluator, domain
checks, Hall projection and freeze/provenance helpers are reused unchanged.

The old stopped adapter source is deliberately retained to preserve its frozen
identity. `cache_repair_run` is the working replacement entry point. No generic
solver, factor compiler, coefficient, zero decision or old result was changed.

## Completed checks and results

| Check | Actual outcome |
|---|---|
| Provenance | 323 file identities verified before arrays/replay; two source archives matched supplied hashes. |
| Synthetic cache controls | All seven bundles passed: valid schemas/alignment; deliberate permutation; duplicate/missing/wrong shape; reserved ID before I/O; missing-file schema error with no physics fallback; failed validation prevents freeze; changed model prevents freeze. |
| Frozen-candidate replay | Eight stable models and three frozen zeros exactly reproduce saved predictions; relative/absolute discrepancies are zero. |
| Raw-cache schema | All 256 files pass; explicit storage and aligned local indices saved. |
| Saved raw projection | Recomputed Hall and Ohmic projections match saved tensors exactly. |
| Response closure | 512/512 blocks pass, both y;xx and x;yy and both 32-probe groups. |
| Immutable inputs after replay | Every input/model hash matches its before-replay value. |

Worst response relative L2: **8.4709992451021e-11**,
below 1e-8. Largest response absolute RMS:
3.430024690008e-10; largest absolute residual:
9.6429175755475e-10. The CSV records target
RMS, relative/absolute errors, maximum residual, signed residual mean and the
exact gate for every block. There were 0 near-zero blocks using the
RMS<=1e-10 / absolute-RMS<=1e-12 branch.

Fine-versus-Richardson sensitivity is recorded in geometry_sensitivity.csv and
the fine_prediction array. Its largest RMS is
1.1515020629888e-08. This remains a
discretization diagnostic, not a rigorous continuum bound; it did not alter
any primary threshold. No online audit decimal was used as a target.

## Scope and interpretation

The information regime remains construction_informed_no_final_answer, at fixed
T=0, Gamma=0.18, mu=0, q=0, pointwise source-defined Hall response and provisional
S8 unit-integral normalization. Candidate denominators/numerators and the
canonical basis are unchanged. No fit, search, numerical-zero retest, Kubo
evaluation, eigensolve, geometry generation or constant recognition occurred.

IDs 0..95 are TRAIN and 96..127 are already exposed DEVELOPMENT. This successful
replay completes an exposed-data check. It is not prospective validation,
analytical verification, exact constant recovery or proof of a general physical
identity. IDs 128..159 remain closed: no target, geometry, prediction or
diagnostic was accessed. No commit or push was made.

## Freeze and preservation

The new freeze binds every actual model.json, result.json, predictions.npz and
available raw_expression.json, the original raw declaration and factor/search/
source freezes, original coefficient table and feature metadata/base arrays,
all 256 raw cache hashes, repaired source/config hashes, response-check hash,
prediction hash, settings/domain and closed reserved IDs.

All 13435 protected prior source/evidence files match their original
hashes, including the entire old T007S work directory and its return packet.
Previous task states and the full prior ledger prefix are unchanged. The live
state points additively to this task and its new candidate freeze.

## Reproduction and accounting

The actual commands are in EXECUTED_COMMANDS.md, with saved command.json,
result.json, versions.json and test_output.txt under controls-01 and replay-01.
Python 3.13.1, NumPy 2.2.2 and SciPy 1.15.3 were already installed; no installation
was performed. Source and minimal diff accompany the packet. Candidate-reference
files are byte copies, not refitted models. T006 raw arrays remain at the
canonical paths recorded by the verified cache manifest.

Both accounted subprocesses passed; no repair/retest cycle was consumed.
Task usage: **5.333257600025 / 12 seconds**. Cumulative usage:
**883.963628400101 / 900 seconds**.
Remaining cumulative allocation: 16.036371599899
seconds. Each command had a 7-second timeout, within the 8-second cap; two
numerical threads and one worker were enforced. Memory measurements are in the
ledger. AI interaction usage is unavailable and is separate from these timings.
Packaging used only file I/O, saved scalar summaries and hashing.

The task is closed for review. No further symbolic search or prospective
verification is authorized.
