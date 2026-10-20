# ULRICH_NLHE_T007 v1.0 — Independent symbolic coefficient search

**Scientific outcome: PARTIAL_CANDIDATES.** The complete fixed search found no
validated expression for any of the eight appreciably nonzero channels. Three
channels pass the prescribed numerical-zero TRAIN and DEVELOPMENT tests. No
complete symbolic formula set or T007_SYMBOLIC_CANDIDATE_FREEZE.json exists.
No reserved-spectrum prediction, new Kubo/geometry/tomography calculation,
neural/spline fit, or next task was performed.

All 568 prescribed pairs for the eight nonzero channels were examined (71 each).
There was no eligible total-degree tier, so no early stopping shortcut applied.
497 fits completed; 71 were rejected by the unchanged rank/condition criteria.
The three remaining channels were proposed as zeros by TRAIN-only numerical
criteria, not by hardcoded names. This is a negative nonzero-function recovery
result within the frozen hypothesis class, not a disproof of the physical theory.

## Authorization, inputs and provenance

Wen forwarded the T007 handoff and requested implementation. Preflight found
no prior T007 attempt. The supplied T006 scoped acceptance was recorded
additively. Its archive SHA256 is `05695922ea844e8b79338ffb22ac330216eaf350bb24eaa64d046a10765d37ae`; all 4529
manifested payload entries and specified design/data identities were verified.
The 128-row coefficient CSV matches both per-spectrum coefficient freezes and
binary primary arrays exactly. T006 was not recalculated.

The learner receives raw xi_minus and xi_plus, measured coefficient values and
TRAIN-only scales/noise indicators. Each channel is independently fitted on
IDs 0..95. IDs 96..127 are exposed development selection data. Neither targets
nor model predictions for IDs 128..159 were accessed. No shared denominator,
physical factor, desired sign/constant, inverse gap, source answer or final
published geometric decomposition was supplied. The search is continued
source-withheld work, not historically assumption-free discovery.

Gamma=.18, T=0, mu=0 and provisional S8 unit-integral normalization stay fixed.
The serializable domain is the parallelogram with center in [-2.5,2.5] and
positive gap in [1.5,4.5]. Its explicit 41x41 center/gap screen plus 128 measured
coordinates gives 1809 probe locations for eligible/final diagnostic screens.
No rectangular mesh outside this physical domain is substituted. Sampled
denominator tests are not a proof of absence of intervening poles.

## Fixed generic search and actual coefficient errors

T007_SEARCH_FREEZE.json binds the original 187 implementation/configuration
entries, input hashes, TRAIN/DEVELOPMENT roles, exact 71-pair schedule and plan
before scientific fits. Each pair uses all total-degree monomials, the existing
identifiable denominator gauge, TRAIN-only affine input conditioning and RMS
target scale. The unchanged generic fit_rational solver performs up to three
scaled least-squares steps with inverse-previous-denominator reweighting.
Full column rank at relative threshold 1e-12 and condition <=1e10 are required.
1632 production solver steps were recorded, including rejected attempts.

Both TRAIN and DEVELOPMENT must have true coefficient relative L2 <=1e-8 and
maximum stabilized pointwise relative error <=1e-6, using the prescribed
1e-8*TRAIN_RMS floor. Inaccurate fits are rejected before costly domain screens.
No coefficient gate was relaxed. Every numerical model, original-unit numerator
and denominator, coordinate scales, TRAIN RMS, singular spectrum, reweighting
diagnostic and rejected rank/condition result is retained.

The following are the lowest DEVELOPMENT-error diagnostic models after each
unsuccessful full search. They are **rejected partial models**, not promoted
expressions or validated discoveries. Full raw-variable ASTs and their own
re-evaluated errors are saved separately; these table entries use stable direct
polynomial evaluation.

| Channel | Best diagnostic (p,q) | TRAIN relative L2 | DEVELOPMENT relative L2 | DEVELOPMENT max stabilized error |
|---|---|---|---|---|
| G1 | [4, 0] | 0.4777062445 | 0.5060444617 | 14.69267709 |
| G4[-] | [6, 6] | 0.0009030098099 | 0.1083791556 | 0.2736909139 |
| G4[+] | [2, 7] | 0.003024628192 | 0.1710266233 | 8.931333182 |
| O1 | [2, 2] | 0.415643761 | 0.6599716728 | 11.00559631 |
| O3[-] | [1, 2] | 0.1088890246 | 0.05981017844 | 17.46627884 |
| O3[+] | [7, 5] | 0.0009021692134 | 0.4175501297 | 5.131786714 |
| D1[-] | [1, 2] | 0.102924713 | 0.08813099543 | 136.5926496 |
| D1[+] | [0, 2] | 0.09984886925 | 0.2005332461 | 41.14465977 |

Their best development relative errors range from about 5.98% to 66.00%, far
above 1e-8. Several raw-variable diagnostic expressions also have sampled
denominator sign changes; all pole failures are retained. No stability-half fit
was run because there was no eligible selected nonzero expression. In
particular, a rejected high-parameter model is not promoted merely because a
lower-degree diagnostic has fewer than 40 parameters.

## Numerical-zero candidates and unopened later checks

For every channel, rho=max_TRAIN(abs(beta)*d/b) and
u=max_TRAIN(abs(beta_half1-beta_half2)*d/b) were computed from saved T006
calibration scales and subset estimates. Each TRAIN proposal was frozen before
the DEVELOPMENT zero check. Eligibility requires rho<=1e-9 and
rho<=max(20*u,1e-12); DEVELOPMENT requires the same 1e-9 contribution cap.

| Channel | TRAIN rho | TRAIN uncertainty u | DEVELOPMENT normalized contribution |
|---|---|---|---|
| G3 | 2.36310970791e-13 | 1.46241352361e-12 | 2.28372876165e-13 |
| G6[-] | 2.68462335695e-13 | 9.19927328757e-13 | 2.47656062324e-13 |
| G6[+] | 2.8367586058e-13 | 2.13055267873e-12 | 2.74801015276e-13 |

All other channels fail the zero proposal and were searched as nonzero. These
three retained zeros are numerical candidates, not proven identities. They have
not passed a full assembled-response check: the prospective execution plan
does not open that check without an eligible expression for every coordinate.
Because all eight nonzero channels failed their coefficient gates, response
assembly, its 512 block checks and the global candidate freeze were not opened.
No response error is reported as passing for an unexecuted stage. The zero
candidates therefore remain partial and unpromoted as a complete response model.

T006 derivative sensitivity and half-bank noise remain relevant numerical
limitations, not confidence intervals. Its validation fine-versus-Richardson
sensitivity reaches 1.855840131627618e-7, and all eight original unextrapolated
sentinel fits failed their calibration target. Those original results are
unchanged; no finite-difference settings or scientific thresholds were adjusted.
The present nonzero fitting errors greatly exceed those recorded sensitivities,
but this run does not identify a unique cause or justify expanding the search.

## Implementation, tests, protocol deviation and one repair

The implementation adds a thin data-only adapter and an opt-in generic
TieredRationalSearch wrapper around the existing rational solver, polynomial
evaluation and arithmetic AST. Generic domain validation accepts serialized
linear inequalities and explicit probes; numerical-zero proposal helpers use
no benchmark names. The existing SymbolicExpressionSearch.fit defaults remain
unchanged. No microscopic, Hall-projector, canonical-grammar, affine-transform
or geometry source was changed. GENERIC_API_CHANGE_JUSTIFICATION.md and the
repair addendum document the interfaces and evidence.

Eight focused tests passed before searching: unknown synthetic rational and
sign-changing numerator, noisy zero gates, training-only conditioning,
nonrectangular domain/poles, reserved-access rejection, serialization/default
legacy search, saved optical expression predictions, and schedule/import
boundaries. No new benchmark physical labels were generated by tests.

**Preserved protocol deviation:** after no eligible fit was found, the adapter
serialized the best rejected numerical model per nonzero channel for inspection.
The shared conversion function also attempted optional constant recognition on
those eight ineligible diagnostic models. The ticket permits recognition only
for eligible finalists. All eight proposals failed; none replaced the original
numeric model, and no coefficient search or selected support was affected.
The original proposals, before/after metrics, code and decision records remain.
This execution is not described as strict protocol compliance.

The single diagnosed implementation repair added a default-preserving
recognize_constants option and an eligibility guard. Rejected models now
serialize their original numeric AST without attempting recognition. The
original source/design freeze is unchanged; REPAIR_01_FREEZE.json binds the
additional repaired files and verification driver. Production fits and their
diagnostic output were not rerun or retrospectively rewritten.

The new guard test plus two affected legacy regressions passed and saved
repair_test_result.json: nine unique tests passed over eleven executions.
Nevertheless, that verification subprocess hit its six-second timeout after
the completed test record was saved. Its terminal ledger status is FAILED,
with actual elapsed 6.149950199993327 seconds and RSS unavailable. Preserve this
process failure independently of the successful test assertions; no rerun or
second repair was attempted. The original two scientific commands completed.

## Resource accounting and preserved state

Total scientific/test/control use: **16.542617300001/45 seconds** in three
commands, including the full failed verification time. Project cumulative use:
**856.400880900137/900 seconds**; remaining **43.599119099863 seconds**. The ledger
prefix is byte-for-byte intact and all STARTED entries are reconciled.
Maximum completed-command recorded RSS is 97357824
bytes; the timed-out verification command has no RSS measurement. Two numerical
threads, one worker, CPU only. Python 3.13.1, NumPy 2.2.2, SciPy 1.15.3.
AI usage is unavailable. No installs, subagents, source downloads, paid APIs,
Git commit or push occurred. Administrative hashes/serialization/package I/O
are outside scientific timing; no numerical fits or metrics were hidden there.

All 9893 protected prior output files retain their hashes. The
180 prior qgeom files are unchanged except the three authorized,
documented generic symbolic/validation interfaces. Their original source copies
are retained. All old per-task accounting and T003/T004/T005/T006 current state
fields remain unchanged. T003 is still INCONCLUSIVE_INTEGRATED_SIGNAL, T004
UNDERDETERMINED_BASIS, T005 RESPONSE_SPAN_SUPPORTED, T006 COEFFICIENT_TABLE_READY.
The normalization/pi^2 caveat, unvalidated finite-T integration and unchanged
IBP convention remain. No arbitrary-Gamma formula, exact physical identity or
independent periodic-Hamiltonian validation is claimed.

## Return contents and reproduction

The return includes coefficient data/scales/subsets, original search and zero
proposal freezes, channel results, complete degree-path CSV and detailed numeric
records, partial raw-variable ASTs, original/recognized diagnostics and failures,
source snapshots/diff, tests/logs, actual commands, versions and hashes, state,
exposure register and the full append-only budget ledger. There is no global
candidate freeze. Existing response errors are absent because that stage was
not opened, as recorded in response_stage_status.json.

Large per-pair JSON records are stored losslessly as channels/NN/pair_*.json.gz.
compressed_record_map.json records their logical names and original hashes;
decompression reproduces the exact files referenced by each COMPLETE.json.
Original executed source is under original_source/; repaired files are under
repaired_source/. Both versions are needed to understand the historical
deviation and its subsequent fix. Original T006/optical inputs are referenced
by immutable hashes; no duplicated historical return archive is embedded.
EXECUTED_COMMANDS.md gives the commands that actually ran. A replay would need
separate authorization and the recorded original source/input snapshots, never
a cumulative-ledger reset. ZIP CRC, payload hashes and size limits are checked.

## Proposed next step — not executed

Request review of the failed degree paths, conditioning and training/development
errors to design one separately authorized generic recovery/conditioning pilot.
Keep the current hypothesis limits and all 32 reserved spectra closed until
that review. No larger degree list, new data, response reconstruction with
rejected functions or prospective test is started here. Stop for review.
