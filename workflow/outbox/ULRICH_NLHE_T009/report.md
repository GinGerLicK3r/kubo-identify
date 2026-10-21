# ULRICH_NLHE_T009 — return, version 1.0

**Status: NEW_GEOMETRY_TRANSFER_PASS.** The unchanged candidate passed all
seven prescribed batches: 96 new local jets and two new periodic texture
families at both grids and all three scalar center shifts. All 132 response
gate rows passed, covering 61,632 distinct target predictions. Nonvacuity
passed for each of LOCAL, UG9_A and UG9_B and both targets.

## Results and scope

| Batch | Gate rows | Worst relative L2 | Result |
|---|---:|---:|---|
| LOCAL_anchor0 | 4 | 1.3898583972130704e-11 | PASS |
| LOCAL_anchor1 | 4 | 1.4985930970117963e-11 | PASS |
| LOCAL_anchor2 | 4 | 1.0881822298948879e-11 | PASS |
| UG9_A_N32 | 30 | 1.7034519800365413e-11 | PASS |
| UG9_A_N64 | 30 | 1.6873988083369463e-11 | PASS |
| UG9_B_N32 | 30 | 1.6630652851732266e-10 | PASS |
| UG9_B_N64 | 30 | 1.7015532590731375e-10 | PASS |

The 132 rows comprise 12 local half-bank blocks, 24 full periodic grids and
96 quadrant guards. Aggregate metrics count each target value once:
relative L2 **1.8981124086375367e-11**, absolute RMS
**8.456435450909154e-12**. The maximum block absolute RMS is
2.5837110144330196e-11; largest absolute residual is
1.698148288653556e-10. Maximum normalized tensor residual:
4.995561512563034e-16.

The response threshold stayed relative L2 <=1e-8 when raw Hall-target RMS
>1e-10, otherwise absolute RMS <=1e-12. The tensor threshold stayed 1e-12.
All actual block errors, sums of squares, signed means and gate branches are
saved. No failed block was discarded or hidden by a favorable aggregate.

Fine-minus-primary geometry sensitivity reached maximum block RMS
7.819894467520183e-07. Primary always used the prescribed
Richardson combination with h=.001 and h/2=.0005. Sensitivity did not change
the gate or choose a different prediction. It is not a continuum certificate.
Equal-grid means, RMS/absolute contributions and N64-minus-N32 changes are
saved in integrated_diagnostics.csv and mesh_changes.csv; they are secondary
diagnostics, not evidence that signed material-response integrals converged.

This is prospective geometry transfer at fixed T=0, mu=0, Gamma=.18, q=0,
within the original spectral domain, using provisional S8 unit-integral
normalization. The two periodic families share the same dispersions and
offsets but have different projectors. The information regime remains
construction_informed_no_final_answer.

The result does not prove an arbitrary two-band theorem, exact rational
constants, arbitrary Gamma/T, resolved normalization, convergence of integrated
responses or equality with every integrated/asymptotic/IBP representation.
No published final formula was consulted.

## Implementation and tests

New code is limited to input-model adapters, task orchestration, focused
controls and budget wiring. The existing Kubo evaluator, full tensor Hall
projector, spectral-projector geometry, 19-template grammar and stable frozen
coefficient evaluator were reused without changes. The original eleven
canonical channels include all three prior numerical zeros. No fitting, search,
tomography, coefficient pruning, recognition or model substitution occurred.

Preflight verified 86 input identities, both supplied prior archive identities,
internal candidate/result freezes, selected models and the canonical basis.
No earlier T009 attempts or occurrences of the proposed geometry names/seed
were found in the searched live manifests. Old spectral IDs 0..159 were
already exposed; the experiment makes no claim that they are new holdouts.

The plan froze all config, code, seeds, sampling, identities and gates before
new geometry. One PCG64 stream generated exactly 96 new local jets in the
prescribed order; their unscaled draws and full H0/J/K arrays were frozen.
The new periodic models use analytic normalization derivatives and whole-model
shifts for geometric derivatives, not BZ array rolls or local Taylor surrogates.
Only constant scalar shifts share new structural arrays within a model/grid.

Twelve focused mock/import/runtime controls passed, including missing/mutated
model or plan rejection, blocking later batches after a scientific failure,
and fit/search/tomography rejection before the function body. The existing
T008 ID128 four-block replay passed without a new raw response. Model checks
saved 200 derivative/identity rows; fine-step derivative errors met 2e-7.
Primitive guards checked Hermiticity, eigenpair/projector reconstruction,
mixed derivatives, stencil gaps, metric/curvature symmetries and the frozen
canonical identities. Domain ranges are saved per batch.

For every batch predictions were frozen before the independent raw call.
The raw reference received only microscopic H/J/K; no candidate coefficients
or geometric tensors entered it. Exactly 42 vectorized calls produced 184,896
raw scalar components, with the six-component order and contact term intact.
All raw, Hall, Ohmic, coefficients and primary/fine/coarse features are saved.
See ARRAY_LAYOUT.md and actual array_metadata.json.

## Preserved implementation failure and single repair

The first LOCAL_anchor0 attempt failed with:
`ValueError: operands could not be broadcast together with shapes (1,64) (2,)`.
The frozen evaluator expects one-dimensional coordinate arrays, while the
new adapter initially passed offset/probe axes directly. This happened after
geometry and prediction exposure were recorded and before any raw call.

The single authorized repair flattens those leading axes for inference and
restores the output shape. Its focused control used only exposed ID128 and
passed. The first batch resumed from saved geometry; no random bank or features
were regenerated and no raw response was repeated. The original failure,
STOP.json, executed source, plan and elapsed time remain preserved. The
additive REPAIR_01_FREEZE.json binds both code versions and the saved geometry.
There were no scientific gate failures and no second implementation repair.

## Identity, reproduction and accounting

Candidate file SHA-256: `914cac858a5834e6e4be9745d2d168d943b665a9921a32278dbb0fc4d40c4fea`.
Candidate payload SHA-256: `674f33786fcee0bc7c827f85007215e6b3ce235292cdab39537d121d449e5531`.
The candidate is unchanged. T009_NEW_GEOMETRY_RESULT_FREEZE.json separately
binds the plan, repair, local bank, batch completion/prediction/raw hashes
and result summaries. Every upstream input hash matches before and after.
Prior task states, STOPs, failures, source/evidence and result pointers are
preserved; the live state adds a new verification pointer.

Actual commands and saved stdout/results/versions accompany the return,
including the failed command. Python 3.13.1, NumPy
2.2.2 and SciPy 1.15.3 were installed
already. No dependency installation, subagent, external service, commit or
push was used. The archive includes changed source, the original failed
source, minimal diff, immutable model references and manifests.

The additive amendment raised the cumulative ceiling from 900 to 1200 seconds,
retaining the prior 890.0882997001592 seconds. Eleven scientific/test/control
commands consumed **29.037372200051323 / 180 seconds**, including one failed attempt.
Project cumulative use is **919.1256719002105
/ 1200 seconds**, leaving **280.8743280997895 seconds**.
No command exceeded the 45-second cap; two numerical threads and one worker
were enforced. AI usage is unavailable and is separate from subprocess time.
Packaging used only I/O, hashing, array-header inspection, administrative budget
accounting and transcription of saved numerical summaries.

All prescribed new geometry is now exposed. The task is complete and stopped
for review. Remaining questions are listed separately; no next calculation,
refit, experiment or GitHub push is authorized.
