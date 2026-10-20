# Validation, negative controls and freeze policy

## Before scientific execution

1. Read live project AGENTS/instructions, source tree, current git state, task runner and authoritative budget ledger.
2. Record T001 accepted archive/source hashes and current code mapping.
3. Freeze config, E-vector bank, random seeds, U1/U2/UI model parameters, k grids, mu and Gamma values.
4. Verify the T001 `unit_integral` normalization metadata and T0-only scope.
5. Do not rewrite historical freeze and measurement files.

## Layer 1 — synthetic tensor projector checks

A correct generic projector must pass dimension 2,3,4 and batched cases; idempotence, complementary projectors, full symmetry, zero Hall power contraction, and deliberate invalid-input rejects.

Use random synthetic tensor entries only from the fixed seed and record reproducible generator metadata. Separate the algebraic projector tests from Kubo physics tests.

## Layer 2 — new raw mixed component checks

Evaluate `x;xy` and `x;yx` directly through T001 raw backend and compare to independently computed eigenbasis scalar sums. Ensure Hxy is present. Add mutation test for missing Hxy, missing b/c exchange, and incorrectly repeated contact. Tests must detect each mutation on at least one frozen nondegenerate matrix fixture; if a null fixture hides one, do not silently invent a new favourable one.

## Layer 3 — full tensor and Hall checks

For every pilot condition, build tensor shape `(N,N,2,2,2)` and project in a separate module. Save raw / Ohmic / Hall arrays or sufficient verified per-component summaries, pointwise residuals, and BZ averages.

For each k and fixed field E, evaluate Hall power `einsum('...abc,a,b,c->...', hall, E,E,E)`. Normalize by `max(1, sum_{abc}|raw_abc E_a E_b E_c|, tensor_scale * ||E||^3)` with consistent per-point floor; report maximum normalized residual.

Check `H_yxx = 2/3 (raw_yxx - raw_xxy)` and `H_xxy = -H_yxx/2` both pointwise and after BZ mean.

## Layer 4 — invariance/controls

Re-check on the projected tensor: fixed orbital U(2) covariance, common energy-shift invariance, UI integrated inversion null, and nonzero Hall signal at least at one exposed U1/U2 fixed k sample. If Hall signal is too small, **return inconclusive** and preserve parameters.

## Quantitative gates

All gates are exact in `CONFIG_ULRICH_NLHE_T002.json`. Do not change after seeing data. Use both scale-normalized residuals and absolute floors for near-zero responses. A passing zero Hall current contraction does not replace the nonzero-signal test.

## Exposure / final-test scope

U1/U2/UI have been exposed in T001; they are calibration only. The task creates no new untouched Hamiltonian tests. Such tests belong in the later discovery task after coefficient functions and geometric structures are frozen. Do not use model search or tune parameters to force a nonzero Hall response.

## Budget

Authorizes up to 100 new scientific-command seconds within the old 900-second project ceiling; 30 seconds per command. Stop early on a decisive gate failure. Continue preserving historical ledgers rather than resetting totals.

## Scientific output boundary

Passing T002 means the *operational Hall-projected raw label is trustworthy at T=0 under the selected source normalization*, not that the source's geometric formula or integrated response has been recovered.
