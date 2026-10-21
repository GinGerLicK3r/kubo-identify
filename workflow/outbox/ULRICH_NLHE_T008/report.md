# ULRICH_NLHE_T008 — return, version 1.0

**Status: PROSPECTIVE_SPECTRAL_PASS.** All 32 originally reserved spectra,
IDs 128..159, completed in the four prescribed batches. All 128 response
blocks pass, covering 4,096 target predictions on the existing 64-jet bank.
No failed numerical checks or implementation repairs occurred in T008.
The previously frozen candidate is unchanged; a separate
T008_PROSPECTIVE_RESULT_FREEZE.json records this verification.

## Actual results

| Quantity | Saved result |
|---|---|
| Worst block relative L2 | 2.476141423670207e-11 |
| Worst block absolute RMS | 5.7632252206513776e-11 |
| Largest absolute residual | 1.5787193774485786e-10 |
| Aggregate relative L2 | 1.2694542633081777e-11 |
| Aggregate absolute RMS | 1.1427459004508727e-11 |
| Largest normalized tensor residual | 1.511322981318259e-16 |
| Largest fine-minus-Richardson block RMS | 1.2331873182704186e-08 |
| Raw evaluations | 24 vectorized calls; 12,288 scalar component values |
| Fit/search/tomography/new geometry counts | 0 / 0 / 0 / 0 |

The primary gate remains relative L2 <= 1e-8 for Hall-target RMS > 1e-10,
otherwise absolute RMS <= 1e-12. All point/component/half-bank errors and signed
residual means are preserved in response_errors.csv. Tensor checks retain
their 1e-12 normalized tolerance (absolute 1e-12 for negligible tensors).
The fine-versus-Richardson diagnostic is separate from acceptance and provides
no continuum certificate. No averaging of passing/failing blocks hid a failure.

## What was implemented and checked

A thin new reserved_spectra_run adapter and task wiring reuse the existing
stable factored model evaluator, domain guards, feature scaling, affine jets,
raw orbital backend and Hall/Ohmic projector. No physics or solver function
was rewritten. Old task guards and STOPs remain untouched.

Preflight verified 80 input identities, the supplied archive identities,
internal candidate/design/selection payloads and eight selected numerical
models plus three already-frozen zero channels. It checked original parameter
rows and reserved roles against T006's frozen design. Available live history
showed no earlier prediction or response for these reserved IDs; that history
and its hashes are saved in exposure_preflight.json.

The plan was frozen before reserved prediction or scaling. Seven mock cases
passed: absent/mutated model, candidate or plan, and wrong task authorization
all prevented the callback. The exposed-ID-0 saved-coefficient and four-block
reference replay passed without new physics. Previously passing cache-schema
tests were reused by hash against unchanged loader code.

For each fixed batch, prediction exposure was recorded, all eleven unchanged
coefficients evaluated, and predictions frozen before raw response evaluation.
The raw reference came independently from transformed original microscopic
jets and six ordered backend calls. It did not use candidate coefficients or
geometric features. All raw, Hall and Ohmic arrays, component call records and
prediction freezes are saved by batch. See ARRAY_LAYOUT.md.

## Identity, scope and preservation

Accepted candidate file SHA-256:
`914cac858a5834e6e4be9745d2d168d943b665a9921a32278dbb0fc4d40c4fea`.
Candidate internal payload SHA-256:
`674f33786fcee0bc7c827f85007215e6b3ce235292cdab39537d121d449e5531`.
Both are unchanged. The exact INPUT_IDENTITIES.json is in handoff/;
input_hashes.json and input_hashes_after.json match. Candidate/model/data byte
copies accompany the packet under input_reference/.

This establishes prospective spectral transfer of this frozen
construction-informed numerical candidate at T=0, mu=0, Gamma=0.18, q=0,
in the original center/gap domain and existing 64-jet geometry bank. Units
remain e=hbar=kB=1 and normalization remains provisional S8 unit-integral.
The information regime is construction_informed_no_final_answer.

Neither half-bank is a new-geometry holdout. This result does not establish an
exact analytical identity, arbitrary Gamma/T, new periodic-Hamiltonian
generalization, resolved full normalization, converged integrated response,
or the paper's final integrated/IBP expression. No source answer was consulted,
constant recognized, coefficient adjusted or point substituted.

All 20034 protected prior source/evidence files retain their hashes.
All prior task states, original failed checks and STOPs, the old candidate
pointer, and the complete earlier ledger prefix are preserved. No commit or
push was made. IDs 128..159 are now exposed, with no reserved IDs left closed
in this original spectral design. The live state adds a separate prospective
result pointer; it does not replace the candidate.

## Execution and resources

The two actually executed commands are in EXECUTED_COMMANDS.md. Their command,
result, stdout/test output and versions files are under prepare-01 and
verify-01. Source files and changes.patch are included. The numerical source
freeze is unchanged after execution. Python 3.13.1,
NumPy 2.2.2 and SciPy 1.15.3 were
already available; no installation was performed.

Task numerical/test/control use: **6.124671300058253 / 15 seconds**.
Cumulative project use: **890.0882997001592 / 900 seconds**.
Remaining cumulative budget: **9.911700299840845 seconds**.
Both commands used a 7-second timeout, within the 8-second cap, two numerical
threads and one worker. No repair cycle was consumed. The budget was never
reset. AI usage is unavailable and is not inferred from subprocess timings.
Packaging used only file I/O, hashing, administrative accounting and
transcription of saved results; no new scientific diagnostics were computed.

The task is complete and stopped for review. See REMAINING_QUESTIONS.md.
No automatic next task, additional calculation, commit or push is authorized.
