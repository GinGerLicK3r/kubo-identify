"""Package saved T007 results with standard-library I/O only."""
import csv
from datetime import datetime,timezone
import difflib
import gzip
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import zipfile
from package_ulrich_t004 import read,sha,save,copy,rows,git,table,npz_headers

ROOT=Path(__file__).resolve().parents[1]
TASK='ULRICH_NLHE_T007'
WORK=ROOT/'workflow/work'/TASK
OUT=ROOT/'workflow/outbox'/TASK


def frozen(path):
    value=read(path)
    digest=hashlib.sha256(json.dumps(value['payload'],sort_keys=True,separators=(',',':'),allow_nan=False).encode()).hexdigest()
    assert digest==value['sha256'] and value['kind']=='frozen_design',str(path)
    return value['payload']


def csv_file(path,records):
    with path.open('w',newline='',encoding='utf-8') as f:
        writer=csv.DictWriter(f,fieldnames=list(records[0]));writer.writeheader();writer.writerows(records)


def main():
    archive=OUT.parent/(TASK+'_return.zip')
    assert not OUT.exists() and not archive.exists()
    m=read(WORK/'metrics.json');cfg=read(ROOT/'configs/ULRICH_NLHE_T007.json')
    assert m['status']=='PARTIAL_CANDIDATES' and m['channels_completed']==list(range(11))
    assert (m['candidate_pairs_attempted'],m['least_squares_steps'],m['half_table_fits'],m['finalist_conversions'])==(568,1632,0,8)
    assert all(m[k]==0 for k in ('new_raw_evaluations','new_geometry_evaluations','new_tomography_solves',
        'reserved_predictions','reserved_responses','neural_or_spline_fits','exact_canonicalizations','assembled_response_blocks'))
    assert not (WORK/'T007_SYMBOLIC_CANDIDATE_FREEZE.json').exists()
    assert m['tests']==dict(run=8,failures=0,errors=0)
    repair_tests=read(WORK/'symbolic-guard-repair-01/repair_test_result.json')
    assert repair_tests['run']==3 and repair_tests['errors']==repair_tests['failures']==0
    with gzip.open(WORK/'protected_evidence.json.gz','rt',encoding='utf-8') as f:protected=json.load(f)
    for path,digest in protected.items():assert sha(ROOT/path)==digest,path
    previous_source=read(WORK/'prior_source_hashes.json')
    allowed={'src/qgeom/discovery/symbolic.py','src/qgeom/discovery/rational_reconstruction.py','src/qgeom/validation/symbolic_validation.py'}
    for path,digest in previous_source.items():
        if path not in allowed:assert sha(ROOT/path)==digest,path
        else:assert sha(WORK/'before'/path)==digest,path
    original=read(WORK/'source_manifest.json');repair=frozen(WORK/'REPAIR_01_FREEZE.json')
    effective={**original,**repair['repaired_source_hashes']}
    for path,digest in original.items():assert sha(WORK/'executed_source'/path)==digest,path
    for path,digest in effective.items():assert sha(ROOT/path)==digest,path
    assert sha(WORK/'source_manifest.json')==repair['original_source_manifest_sha256']
    assert sha(WORK/'T007_SEARCH_FREEZE.json')==repair['original_search_freeze_sha256']
    assert sha(WORK/'metrics.json')==repair['original_metrics_sha256']
    assert sha(ROOT/'scripts/verify_ulrich_t007_repair.py')==repair['verification_driver_sha256']
    design=frozen(WORK/'T007_SEARCH_FREEZE.json')
    assert design['source_hashes']==original and design['config']==cfg
    inputs=read(WORK/'input_hashes.json')
    for path,digest in inputs.items():assert sha(ROOT/path)==digest,path
    assert sha(ROOT/'workflow/outbox/ULRICH_NLHE_T006_return.zip')==cfg['source_return_sha256']
    events=[json.loads(s) for s in (WORK/'events.jsonl').read_text().splitlines()]
    attempt=[e for e in events if e['event']=='rational_pair_attempt']
    assert len(attempt)==568 and len({(e['channel_index'],e['p'],e['q']) for e in attempt})==568
    assert sum(e['event']=='finalist_conversion' for e in events)==8
    assert sum(e['event']=='half_table_fit_attempt' for e in events)==0
    assert not any(e['event']=='existing_response_reconstruction_started' for e in events)
    assert events[0]['event']=='search_design_frozen'
    first_fit=next(i for i,e in enumerate(events) if e['event']=='rational_pair_attempt')
    assert len([e for e in events[:first_fit] if e['event']=='training_zero_proposal_frozen'])==11

    results=[];degree_rows=[];zero_rows=[];channel_summary=[];constant_rows=[]
    rejection_count=0;model_count=0
    for a,name in enumerate(cfg['canonical_channels']):
        g=WORK/'channels'/f'{a:02d}';complete=read(g/'COMPLETE.json')
        for path,digest in complete['hashes'].items():assert sha(g/path)==digest,str(g/path)
        result=read(g/'result.json');results.append(result);zero=read(g/'zero_check.json')
        proposal=frozen(WORK/f'ZERO_TRAIN_PROPOSAL_{a:02d}.json')
        assert proposal['proposal']==zero['training']
        assert proposal['exposed_table_sha256']==sha(WORK/'exposed_table.npz')
        zero_rows.append(dict(channel=name,**zero['training'],development_performed=zero['development_performed'],
            development_normalized_contribution=zero['development_normalized_contribution'],passed=zero['passed']))
        summary=dict(channel=name,status=result['status'],zero_candidate=result['zero'],
            examined_pairs=0,rank_or_condition_rejections=0,diagnostic_degrees=None,
            parameter_count=None,train_relative_l2=None,development_relative_l2=None,
            train_maximum_stabilized_relative=None,development_maximum_stabilized_relative=None,
            raw_expression_pole_screen_passed=None,constant_replacement_adopted=False,
            coefficient_gates_passed=bool(result.get('coefficient_candidate_eligible',result['zero'])),
            assembled_response_tested=False,independent_half_stability_tested=False)
        paths=list(g.glob('pair_*.json'))
        if result['zero']:
            assert not paths and zero['passed']
        else:
            assert len(paths)==71 and result['status']=='NO_VALIDATED_EXPRESSION'
            selection=frozen(g/'NUMERIC_SELECTION.json')['selection']
            allrows={}
            for p in paths:
                row=read(p);allrows[(row['p'],row['q'])]=row
                assert not row['eligible']
            assert set(allrows)=={tuple(p) for p in cfg['search']['degree_pairs']}
            for p,q in cfg['search']['degree_pairs']:
                row=allrows[(p,q)];model=row.get('model');solver=model['solver'] if model else row['solver']
                rejected=model is None;rejection_count+=rejected;model_count+=not rejected
                item=dict(channel=name,id=row['id'],p=p,q=q,total_degree=p+q,fit_role='TRAIN',
                    parameter_count=model['fit_parameter_count'] if model else None,
                    solver_steps=len(solver),rank_or_condition_rejected=rejected,
                    rejected_reason=row.get('rejected_reason'),eligible=False,
                    condition=model['condition'] if model else (solver[-1]['condition'] if solver else None),
                    train_relative_l2=row.get('train_metrics',{}).get('relative_l2'),
                    development_relative_l2=row.get('development_metrics',{}).get('relative_l2'),
                    train_maximum_stabilized_relative=row.get('train_metrics',{}).get('maximum_stabilized_relative'),
                    development_maximum_stabilized_relative=row.get('development_metrics',{}).get('maximum_stabilized_relative'),
                    domain_probe_performed=row.get('pole_screen',{}).get('performed',False),
                    domain_probe_passed=row.get('pole_screen',{}).get('passed',False))
                degree_rows.append(item)
            final=read(g/'expression_finalist.json');recognition=final['recognition']
            assert not recognition['replacement_accepted']
            summary.update(examined_pairs=71,rank_or_condition_rejections=sum('model' not in x for x in allrows.values()),
                diagnostic_degrees=[selection['p'],selection['q']],parameter_count=selection['parameter_count'],
                train_relative_l2=selection['train_metrics']['relative_l2'],development_relative_l2=selection['development_metrics']['relative_l2'],
                train_maximum_stabilized_relative=selection['train_metrics']['maximum_stabilized_relative'],
                development_maximum_stabilized_relative=selection['development_metrics']['maximum_stabilized_relative'],
                raw_expression_pole_screen_passed=recognition['original_metrics']['pole_screen']['passed'])
            constant_rows.append(dict(channel=name,eligible_before_recognition=False,
                deviation='Recognition attempted on rejected diagnostic model; guard repaired after run',
                original_metrics=recognition['original_metrics'],proposal_metrics=recognition['proposal_metrics'],
                replacement_adopted=False))
        channel_summary.append(summary)
    assert len(degree_rows)==568 and sum(r['solver_steps'] for r in degree_rows)==1632
    assert rejection_count==71 and model_count==497
    assert sum(r['zero'] for r in results)==3 and len(constant_rows)==8

    before=read(WORK/'before/workflow/state.json');state=read(ROOT/'workflow/state.json')
    for key,value in before['per_task_consumption'].items():assert state['per_task_consumption'][key]==value,key
    for key in ('current_ulrich_bz_task','current_ulrich_identifiability_task','current_ulrich_response_span_task','current_ulrich_spectral_table_task'):
        assert state[key]==before[key],key
    ledger=(ROOT/'workflow/budget_ledger.csv').read_bytes();prefix=(WORK/'before/workflow/budget_ledger.csv').read_bytes()
    assert ledger.startswith(prefix)
    accounting=rows(ROOT/'workflow/budget_ledger.csv')
    assert {r['command_id'] for r in accounting if r['status']=='STARTED'}=={r['command_id'] for r in accounting if r['status']!='STARTED'}
    commands=[r for r in accounting if r['task_id']==TASK and r['status']!='STARTED']
    assert [r['status'] for r in commands]==['PASSED','PASSED','FAILED']
    seconds=sum(float(r['elapsed_seconds']) for r in commands);total=state['cumulative_numerical_subprocess_seconds']
    assert seconds==state['per_task_consumption'][TASK]['numerical_subprocess_seconds'] and seconds<=45 and total<=900
    assert abs(total-before['cumulative_numerical_subprocess_seconds']-seconds)<1e-9
    assert max(float(r['elapsed_seconds']) for r in commands)<20
    assert git('rev-parse','HEAD')==read(WORK/'git_before.json')['head']
    summary=dict(task_id=TASK,version='1.0',status=m['status'],nonzero_channels_validated=0,
        numerical_zero_candidates=['G3','G6[-]','G6[+]'],zero_identity_proven=False,
        channels_completed=11,candidate_pairs_examined=568,candidate_pairs_limit=781,
        fitted_numeric_models=497,rank_or_condition_rejections=71,primary_rational_solver_steps=1632,
        half_table_stability_fits=0,finalist_serializations=8,exact_symbolic_simplifications=0,
        nonzero_raw_variable_diagnostic_expressions=8,constant_recognition_attempts_on_rejected_models=8,
        recognition_replacements_adopted=0,protocol_deviations_preserved=1,repair_cycles_used=1,
        candidate_freeze_created=False,assembled_response_blocks=0,
        assembly_not_opened_reason='Eight nonzero channels failed coefficient gates; no eligible complete coefficient set',
        existing_response_checks_are_development=True,reserved_predictions=0,reserved_responses=0,
        new_raw_evaluations=0,new_geometry_evaluations=0,new_tomography_solves=0,neural_or_spline_fits=0,
        unique_tests_passed=9,test_executions=11,test_failures=0,test_errors=0,
        original_preparation_tests_passed=8,repair_tests_passed=3,
        failed_commands=1,repair_verification_process='TIMEOUT_AFTER_TEST_RESULTS_SAVED',
        scientific_test_seconds=seconds,task_limit_seconds=45,task_remaining_seconds=45-seconds,
        project_cumulative_seconds=total,project_ceiling_seconds=900,project_remaining_seconds=900-total,
        maximum_recorded_worker_RSS_bytes=max(int(r['peak_memory_bytes']) for r in commands if r['peak_memory_bytes']),
        failed_command_RSS_unavailable=True,source_manifest_sha256=sha(WORK/'source_manifest.json'),
        design_sha256=sha(WORK/'T007_SEARCH_FREEZE.json'),repair_sha256=sha(WORK/'REPAIR_01_FREEZE.json'),
        next_task_authorized=False,push_performed=False,exact_physical_identity=False)
    exposure=dict(task_id=TASK,train_fit_ids=list(range(96)),exposed_development_selection_ids=list(range(96,128)),
        reserved_ids_never_predicted=list(range(128,160)),reserved_target_arrays_read=False,
        reserved_responses_computed=False,reserved_model_predictions=False,existing_geometry_previously_exposed=True,
        domain_screen='1681 fixed center/gap-grid coordinates plus 128 measured coordinates; no reserved-design points supplied',
        response_reconstruction_opened=False,new_physical_data=False,combined_128_row_refit=False,next_task_authorized=False)
    OUT.mkdir()
    updates={}
    for key,value in [('active_task_id',TASK),('scientific_status',m['status']),('latest_return_path',f'workflow/outbox/{TASK}/report.md')]:
        if state.get(key)!=value:updates[key]=dict(before=state.get(key),after=value)
        state[key]=value
    pointer=dict(utc=datetime.now(timezone.utc).isoformat(),reason='T007 bounded search complete with partial zero candidates; retain protocol deviation and verification timeout, stop for review.',changes=updates)
    state['workflow_pointer_history'].append(pointer);state['state_version']+=1
    state['per_task_consumption'][TASK].update(status=m['status'],remaining_seconds=45-seconds,
        tests_passed=9,test_executions=11,repair_cycles_consumed=1,failed_commands=1,
        stopped_for_review=True,return_path=f'workflow/outbox/{TASK}/report.md')
    state['current_ulrich_symbolic_task'].update(status=m['status'],completed_utc=pointer['utc'],
        scientific_seconds=seconds,return_path=f'workflow/outbox/{TASK}/report.md',
        packet_path=f'workflow/outbox/{TASK}_return.zip',summary=summary,next_task_authorized=False,push_authorized=False)
    state['ulrich_symbolic_exposure_register']=exposure
    save(ROOT/'workflow/state.json',state)
    save(OUT/'summary_metrics.json',summary);save(OUT/'exposure_register.json',exposure)
    save(OUT/'channel_summary.json',channel_summary);csv_file(OUT/'channel_summary.csv',channel_summary)
    csv_file(OUT/'zero_candidate_checks.csv',zero_rows);csv_file(OUT/'degree_path.csv',degree_rows)
    save(OUT/'constant_recognition_review.json',constant_rows)
    save(OUT/'pointer_reconciliation_final.json',pointer)
    save(OUT/'STOP_FOR_REVIEW.json',dict(task_id=TASK,status=m['status'],reason=summary['assembly_not_opened_reason'],next_task_authorized=False))
    save(OUT/'preservation_audit.json',dict(protected_prior_output_files=len(protected),old_output_hashes_match=True,
        prior_source_files=len(previous_source),authorized_modified_generic_files=sorted(allowed),
        other_old_scientific_sources_unchanged=True,original_executed_source_entries=len(original),
        original_snapshot_matches=True,repaired_sources_match_additional_freeze=True,
        all_prior_per_task_records_unchanged=True,T003_T004_T005_T006_fields_unchanged=True,
        all_11_zero_proposals_valid=True,all_completed_channel_hashes_valid=True,no_repeated_degree_pairs=True,
        source_return_hash_matches=True,ledger_prefix_preserved=True,ledger_prefix_bytes=len(prefix),
        ledger_prefix_sha256=hashlib.sha256(prefix).hexdigest(),all_STARTED_records_reconciled=True,
        failed_verification_command_preserved=True,production_results_not_rerun=True))

    best_table=table(['Channel','Best diagnostic (p,q)','TRAIN relative L2','DEVELOPMENT relative L2','DEVELOPMENT max stabilized error'],
        [[r['channel'],str(r['diagnostic_degrees']),format(r['train_relative_l2'],'.10g'),
          format(r['development_relative_l2'],'.10g'),format(r['development_maximum_stabilized_relative'],'.10g')]
         for r in channel_summary if not r['zero_candidate']])
    zero_table=table(['Channel','TRAIN rho','TRAIN uncertainty u','DEVELOPMENT normalized contribution'],
        [[r['channel'],format(r['rho'],'.12g'),format(r['u'],'.12g'),format(r['development_normalized_contribution'],'.12g')]
         for r in zero_rows if r['passed']])
    report=f'''# ULRICH_NLHE_T007 v1.0 — Independent symbolic coefficient search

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
additively. Its archive SHA256 is `{cfg['source_return_sha256']}`; all 4529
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

{best_table}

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

{zero_table}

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

Total scientific/test/control use: **{seconds:.12f}/45 seconds** in three
commands, including the full failed verification time. Project cumulative use:
**{total:.12f}/900 seconds**; remaining **{900-total:.12f} seconds**. The ledger
prefix is byte-for-byte intact and all STARTED entries are reconciled.
Maximum completed-command recorded RSS is {summary['maximum_recorded_worker_RSS_bytes']}
bytes; the timed-out verification command has no RSS measurement. Two numerical
threads, one worker, CPU only. Python 3.13.1, NumPy 2.2.2, SciPy 1.15.3.
AI usage is unavailable. No installs, subagents, source downloads, paid APIs,
Git commit or push occurred. Administrative hashes/serialization/package I/O
are outside scientific timing; no numerical fits or metrics were hidden there.

All {len(protected)} protected prior output files retain their hashes. The
{len(previous_source)} prior qgeom files are unchanged except the three authorized,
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
'''
    (OUT/'report.md').write_text(report,encoding='utf-8')
    save(OUT/'response_stage_status.json',dict(performed=False,blocks=0,
        reason=summary['assembly_not_opened_reason'],not_a_passing_response_check=True,
        complete_candidate_freeze_created=False,eligible_nonzero_functions=0))
    doc=f'''# Ulrich independent symbolic search — T007

**ULRICH_NLHE_T007 v1.0: PARTIAL_CANDIDATES.** Three channels (G3, G6[-], G6[+])
pass TRAIN/DEVELOPMENT numerical-zero criteria. All eight nonzero channels
exhaust the fixed 71-pair rational schedule without a validated expression.
568 pairs, 497 fitted models and 71 rank/condition rejections are preserved.
Best diagnostic development errors range from about 5.98% to 66.00%.

No complete formula set, response assembly or candidate freeze was produced.
The 32 reserved spectra remain unpredicted and unevaluated. There were no new
Kubo, geometry or tomography evaluations, neural/spline fits or combined refits.

Nine unique tests passed across eleven executions. An optional-recognition
guard was repaired after eight proposals on rejected models; none was adopted.
The repair verification saved passing test results but then timed out; its
FAILED command record remains. Original sources/results and the repair freeze
are retained. Task use {seconds:.12f}/45 seconds; cumulative {total:.12f}/900.

See the [report](../workflow/outbox/ULRICH_NLHE_T007/report.md) and
[return packet](../workflow/outbox/ULRICH_NLHE_T007_return.zip). Earlier statuses,
normalization and finite-T limits persist. Stop for review; no next task or push.
'''
    (ROOT/'docs/ULRICH_NLHE_SYMBOLIC_SEARCH.md').write_text(doc,encoding='utf-8')
    p=ROOT/'README.md';text=p.read_text(encoding='utf-8')
    assert 'docs/ULRICH_NLHE_SYMBOLIC_SEARCH.md' not in text
    text=text.replace('## Getting started',
        'The [Ulrich symbolic search](docs/ULRICH_NLHE_SYMBOLIC_SEARCH.md) returned\n'
        '**PARTIAL_CANDIDATES**: three numerical-zero candidates, no validated\n'
        'nonzero expressions within the fixed search. Reserved spectra stay closed.\n\n## Getting started',1)
    p.write_text(text,encoding='utf-8')
    p=ROOT/'AGENTS.md';text=p.read_text(encoding='utf-8')
    marker='retain <=25 MiB new task-local data, then stop. No next stage is authorized.\n'
    assert marker in text
    completion=f'''
T007 completed PARTIAL_CANDIDATES: G3/G6[-]/G6[+] pass numerical-zero criteria,
but all eight nonzero searches exhausted 71 pairs without a valid expression.
All 568 degree pairs, 71 rank/condition rejections and partial ASTs are retained.
No response assembly or global candidate freeze exists; all 32 reserved spectra
remain unpredicted and unevaluated. No new physics or coefficient tomography.
One optional-recognition eligibility guard was repaired after eight rejected
diagnostic-model proposals; no proposal was adopted and no search was repeated.
Nine unique tests passed, eleven executions; the repair verification command
timed out after passing results were saved. Preserve its FAILED ledger record.
Task {seconds:.12f}/45 seconds; cumulative {total:.12f}/900. Read
docs/ULRICH_NLHE_SYMBOLIC_SEARCH.md, current_ulrich_symbolic_task and the return.
Prior states/failures remain unchanged. Stop for review. No next task or push.
'''
    p.write_text(text.replace(marker,marker+completion,1),encoding='utf-8')

    for p in WORK.iterdir():
        if p.is_file():copy(p,OUT/p.name)
    shutil.copytree(WORK/'before',OUT/'before')
    shutil.copytree(WORK/'executed_source',OUT/'original_source')
    compressed={}
    for p in sorted((WORK/'channels').rglob('*')):
        if not p.is_file():continue
        relative=p.relative_to(WORK);destination=OUT/relative
        if p.name.startswith('pair_'):
            destination=destination.with_suffix('.json.gz');destination.parent.mkdir(parents=True,exist_ok=True)
            with destination.open('xb') as f:
                with gzip.GzipFile(fileobj=f,mode='wb',mtime=0) as stream:stream.write(p.read_bytes())
            assert gzip.decompress(destination.read_bytes())==p.read_bytes()
            compressed[relative.as_posix()]=dict(stored=destination.relative_to(OUT).as_posix(),original_sha256=sha(p))
        else:copy(p,destination)
    save(OUT/'compressed_record_map.json',compressed)
    for path in repair['repaired_source_hashes']:copy(ROOT/path,OUT/'repaired_source'/path)
    copy(ROOT/'scripts/verify_ulrich_t007_repair.py',OUT/'repaired_source/scripts/verify_ulrich_t007_repair.py')
    for name in ('package_ulrich_t007.py','package_ulrich_t004.py'):
        copy(ROOT/'scripts'/name,OUT/'administration'/name)
    shutil.copytree(ROOT/'workflow/inbox/ULRICH_NLHE_T007_SYMBOLIC_HANDOFF',OUT/'handoff')
    for name in ('coefficient_table.csv','feature_reconstruction.json','base_features.npz','summary_metrics.json'):
        copy(ROOT/'workflow/outbox/ULRICH_NLHE_T006'/name,OUT/'T006_reference'/name)
    copy(ROOT/'docs/ULRICH_NLHE_SOURCE_NORMALIZATION.md',OUT/'source_context/ULRICH_NLHE_SOURCE_NORMALIZATION.md')
    for c in commands:shutil.copytree(WORK/c['attempt_id'],OUT/'execution'/c['attempt_id'])
    save(OUT/'executed_commands.json',commands)
    exe=read(WORK/'versions.json')['executable'].replace('\\','/')
    command_text=['# Actually executed commands','',f'Working directory: `{ROOT}`.','',
        'The first two commands used original_source/. The third used the additional',
        'repair freeze and repaired_source/; it saved passing tests but timed out.',
        'These are historical execution records, not instructions to bypass the',
        'closed task or reset accounting. Replay needs separate authorization.', '', '```powershell']
    for c in commands:
        info=read(WORK/c['attempt_id']/'command.json')
        command_text.append(f"& '{exe}' -B scripts/run_framework_checks.py --task {TASK} --timeout {info['timeout_seconds']:g} {c['attempt_id']} "+' '.join(info['command'][2:]))
    command_text+=['```','','The administrative packaging command was python -B scripts/package_ulrich_t007.py.',
        'All original T006 and saved optical inputs are listed by path/hash in input_hashes.json.',
        'Only the original code generated the retained 568 pair results; the repair was verified',
        'with synthetic and saved legacy fixtures. No production search was repeated.']
    (OUT/'EXECUTED_COMMANDS.md').write_text('\n'.join(command_text)+'\n',encoding='utf-8')
    save(OUT/'array_metadata.json',{p.relative_to(OUT).as_posix():npz_headers(p) for p in OUT.rglob('*.npz')})
    edited=['AGENTS.md','README.md','scripts/run_framework_checks.py','workflow/state.json','workflow/budget_ledger.csv',
        'src/qgeom/discovery/symbolic.py','src/qgeom/discovery/rational_reconstruction.py','src/qgeom/validation/symbolic_validation.py']
    added=['configs/ULRICH_NLHE_T007.json','src/qgeom/benchmarks/ulrich_nlhe/symbolic_coeff_run.py',
        'tests/test_ulrich_symbolic_coeff.py','scripts/verify_ulrich_t007_repair.py','scripts/package_ulrich_t007.py',
        'docs/ULRICH_NLHE_SYMBOLIC_SEARCH.md']
    diff=[]
    for path in edited+added:
        previous=(WORK/'before'/path).read_text(encoding='utf-8').splitlines(True) if path in edited else []
        current=(ROOT/path).read_text(encoding='utf-8').splitlines(True)
        diff.extend(difflib.unified_diff(previous,current,fromfile='a/'+path if previous else '/dev/null',tofile='b/'+path))
    (OUT/'changes.patch').write_text(''.join(diff),encoding='utf-8')
    save(OUT/'changed_files.json',dict(modified=edited,added=added,baseline='Task-start snapshots; prior user changes preserved'))
    for path in ('AGENTS.md','README.md','workflow/state.json','workflow/budget_ledger.csv','docs/ULRICH_NLHE_SYMBOLIC_SEARCH.md'):
        copy(ROOT/path,OUT/'live'/path)
    whitespace=subprocess.run(['git','diff','--check','--',*edited],cwd=ROOT,capture_output=True,text=True)
    save(OUT/'static_diff_check.json',dict(returncode=whitespace.returncode,stdout=whitespace.stdout,stderr=whitespace.stderr))
    assert whitespace.returncode==0,whitespace.stdout
    save(OUT/'git_after.json',dict(head=git('rev-parse','HEAD'),branch=git('branch','--show-current'),status=git('status','--short'),no_commit_or_push=True))
    manifest={p.relative_to(OUT).as_posix():sha(p) for p in sorted(OUT.rglob('*')) if p.is_file()}
    save(OUT/'MANIFEST_SHA256.json',manifest)
    with zipfile.ZipFile(archive,'x',compression=zipfile.ZIP_DEFLATED,compresslevel=6) as z:
        for p in sorted(OUT.rglob('*')):
            if p.is_file():z.write(p,p.relative_to(OUT).as_posix())
    with zipfile.ZipFile(archive) as z:
        assert z.testzip() is None
        assert all(hashlib.sha256(z.read(path)).hexdigest()==digest for path,digest in manifest.items())
        for logical,entry in compressed.items():
            assert hashlib.sha256(gzip.decompress(z.read(entry['stored']))).hexdigest()==entry['original_sha256'],logical
        assert z.read('live/workflow/state.json')==(ROOT/'workflow/state.json').read_bytes()
        assert z.read('live/workflow/budget_ledger.csv')==ledger
        count=len(z.namelist())
    size=lambda d:sum(p.stat().st_size for p in d.rglob('*') if p.is_file())
    retained=size(WORK)+size(OUT)+archive.stat().st_size+sum((ROOT/p).stat().st_size for p in added)
    retained+=size(ROOT/'workflow/inbox/ULRICH_NLHE_T007_SYMBOLIC_HANDOFF')
    assert archive.stat().st_size<=10*1024**2
    assert retained+8192<=25*1024**2,retained
    result=dict(task_id=TASK,status=m['status'],archive=str(archive),sha256=sha(archive),bytes=archive.stat().st_size,
        entries=count,CRC_passed=True,manifest_verified=True,compressed_original_hashes_verified=True,
        state_and_ledger_match_live=True,prior_evidence_preserved=True,protocol_deviation_and_timeout_preserved=True,
        work_bytes=size(WORK),unpacked_return_bytes=size(OUT),retained_bytes=retained,
        return_under_10_MiB=True,retained_under_25_MiB=True,scientific_seconds=seconds,project_cumulative_seconds=total,
        candidate_freeze_created=False,reserved_targets_and_predictions_unopened=True,next_task_started=False)
    save(archive.with_suffix('.validation.json'),result)
    print(json.dumps(result,indent=2))


if __name__=='__main__':main()
