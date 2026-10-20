# Handoff for local Codex — Ulrich nonlinear Hall T002

Forward **`TASK_ULRICH_NLHE_T002_HALL_PROJECTION.md`** in this folder to the local Codex/verifier.

## Goal

Do not build another Kubo response solver. The accepted T001 one already evaluates `sigma^{a;bc}` with arbitrary indices.

Calculate the full quadratic conductivity tensor from the existing raw Green-function implementation. Algebraically separate its fully symmetric Ohmic part and Hall remainder, and validate the genuine second-order Hall projection. The main requested target is

\[
\sigma_{\rm H}^{y;xx}=\tfrac23(\sigma^{y;xx}-\sigma^{x;xy}).
\]

This is a **physics and raw-label calibration** task; no geometry features or symbolic discovery yet. No published final geometric formula is supplied.

## Reusability

Place the pure tensor projector in a generic `qgeom.observables` utility. Keep Ulrich models/configuration only in its benchmark adapter. Preserve all existing discovery modules and earlier evidence.

## Compute budget

Latest accepted ledger: 710.4351668/900 scientific seconds. This task allows at most 100 additional seconds and at most 30 seconds per scientific command, **without increasing the total 900-second ceiling**. This fits the remaining allowance if the live ledger still matches. Larger future research jobs need prospective approval and an updated ceiling.

## Return

`ULRICH_NLHE_T002_return.zip`, containing actual checks, changed code, freeze and provenance. No automatic GitHub push.
