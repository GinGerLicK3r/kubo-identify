"""I/O-only T007S return: summarize saved results, preserve history, no numerics."""
import csv
from datetime import datetime, timezone
import difflib
import gzip
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import zipfile

ROOT=Path(__file__).resolve().parents[1]
TASK='ULRICH_NLHE_T007S_STRUCTURED_SPECTRAL'
WORK=ROOT/'workflow/work'/TASK
OUT=ROOT/'workflow/outbox/ULRICH_NLHE_T007S'
ARCHIVE=OUT.with_name('ULRICH_NLHE_T007S_return.zip')
INBOX=ROOT/'workflow/inbox'/TASK


def read(p):return json.loads(p.read_text(encoding='utf-8'))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(p,v):
    p.parent.mkdir(parents=True,exist_ok=True);p.write_text(json.dumps(v,indent=2,allow_nan=False)+'\n',encoding='utf-8')
def copy(a,b):
    b.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(a,b)
def git(*args):return subprocess.check_output(['git',*args],cwd=ROOT).decode('utf-8')
def write_csv(path,rows):
    with path.open('w',newline='',encoding='utf-8') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)


def main():
    if OUT.exists() or ARCHIVE.exists():raise RuntimeError('Existing return: inspect and reuse')
    stop=read(WORK/'STOP.json');assert stop['status']=='NUMERICAL_IMPLEMENTATION_INCONCLUSIVE'
    assert 'measured_tensors.npz' in stop['traceback']
    protected=json.loads(gzip.decompress((WORK/'protected_evidence.json.gz').read_bytes()))
    for path,digest in protected.items():assert sha(ROOT/path)==digest,path
    before=read(WORK/'before/workflow/state.json');state=read(ROOT/'workflow/state.json')
    for key,value in before['per_task_consumption'].items():assert state['per_task_consumption'][key]==value,key
    for key,value in before.items():
        if key.startswith('current_'):assert state[key]==value,key
    assert (ROOT/'workflow/budget_ledger.csv').read_bytes().startswith((WORK/'before/workflow/budget_ledger.csv').read_bytes())
    with (ROOT/'workflow/budget_ledger.csv').open(newline='',encoding='utf-8') as f:ledger=list(csv.DictReader(f))
    assert {r['command_id'] for r in ledger if r['status']=='STARTED'}<={r['command_id'] for r in ledger if r['status']!='STARTED'}
    runs=[r for r in ledger if r['task_id']==TASK and r['status']!='STARTED']
    elapsed=sum(float(r['elapsed_seconds']) for r in runs)
    assert state['cumulative_numerical_subprocess_seconds']==before['cumulative_numerical_subprocess_seconds']+elapsed
    cfg=read(ROOT/'configs'/f'{TASK}.json');metrics=read(WORK/'metrics.json')
    schedule=read(WORK/'SEARCH_SCHEDULE_FREEZE.json')['payload']
    factors=read(WORK/'SPECTRAL_FACTOR_FREEZE.json')['payload']
    all_ids=[c['id'] for c in schedule['candidates']]
    rows=[];coverage={};baseline=[]
    old={r['channel']:r for r in read(ROOT/'workflow/outbox/ULRICH_NLHE_T007/channel_summary.json')}
    total_fits=0;rejections=0
    for a,name in enumerate(cfg['canonical_order']):
        group=WORK/'channels'/f'{a:02d}'
        files=sorted(group.glob('e*.json.gz'))
        records=[json.loads(gzip.decompress(p.read_bytes())) for p in files]
        examined={r['id'] for r in records};result=read(group/'result.json')
        count=sum('rejection' in r for r in records);rejections+=count;total_fits+=len(records)
        coverage[name]=dict(examined_ids=[i for i in all_ids if i in examined],
            unexamined_ids=[i for i in all_ids if i not in examined],
            reason='Numerical-zero policy passed' if result['zero'] else 'Stopped after first eligible complete tier, as prescribed')
        row=dict(channel=name,status=result['status'],selected_id=result.get('id'),candidate_fits=len(records),rank_or_condition_rejections=count,
            numerator_parameters=result.get('parameters'),train_relative_l2=None,development_relative_l2=None,
            maximum_pointwise_relative=None,subset_agreement=None,condition=None,raw_conversion_relative=None,
            predictions=f'channels/{a:02d}/predictions.npz')
        if not result['zero']:
            model=read(group/'model.json');selection=result['selection']
            row.update(train_relative_l2=selection['train']['relative_l2'],development_relative_l2=selection['development']['relative_l2'],
                maximum_pointwise_relative=max(v['maximum_stabilized_relative'] for v in selection.values()),
                subset_agreement=result['stability']['relative_agreement'],condition=model['diagnostics']['condition'],
                raw_conversion_relative=max(read(group/'raw_expression.json')['errors'].values()))
        rows.append(row)
        baseline.append(dict(channel=name,T007=old[name],T007S=row))
    assert total_fits==metrics['physical_fits']==989 and max(r['candidate_fits'] for r in rows)<=512
    assert not (WORK/'STRUCTURED_CANDIDATE_FREEZE.json').exists()
    nonzero=[r for r in rows if r['train_relative_l2'] is not None]
    metrics.update(status=stop['status'],phase_D='FAILED_INPUT_LAYOUT_BEFORE_RESPONSE_ASSEMBLY',
        failure=stop,repair_cycles_consumed=1,failed_commands=sum(r['status']=='FAILED' for r in runs),
        coefficient_candidates=8,numerical_zero_candidates=3,rank_condition_rejections=rejections,
        denominator_choices=schedule['denominator_count'],candidate_pairs_per_channel=len(all_ids),
        maximum_train_relative_l2=max(r['train_relative_l2'] for r in nonzero),
        maximum_development_relative_l2=max(r['development_relative_l2'] for r in nonzero),
        maximum_pointwise_relative=max(r['maximum_pointwise_relative'] for r in nonzero),
        maximum_subset_agreement=max(r['subset_agreement'] for r in nonzero),
        maximum_raw_conversion_relative=max(r['raw_conversion_relative'] for r in nonzero),
        assembled_response_blocks=0,global_candidate_freeze=False,
        scientific_test_control_seconds=elapsed,task_limit_seconds=30,task_remaining_seconds=30-elapsed,
        project_cumulative_seconds=state['cumulative_numerical_subprocess_seconds'],project_limit_seconds=900,
        project_remaining_seconds=state['remaining_project_seconds'],no_further_execution_authorized=True,
        next_task_authorized=False,git_push_performed=False,ai_usage='unavailable; not inferred from local compute time')
    save(WORK/'metrics.json',metrics)
    save(WORK/'candidate_coverage.json',coverage);write_csv(WORK/'channel_summary.csv',rows);save(WORK/'channel_summary.json',rows)
    save(WORK/'baseline_comparison.json',dict(channels=baseline,comparison_is_controlled_same_degree=False,
        changes=dict(information=['T007 data-only','T007S raw-construction factors'],
            representation=['T007 unknown numerator and denominator monomials','T007S fixed factor divisors and direct Chebyshev numerator'],
            capacity=['T007 p,q<=8, p+q<=12, <=64 parameters','T007S p<=11, <=80 numerator parameters; envelope denominator degree <=16'],
            stability=['T007 disjoint half subsets, <=40 parameters','T007S overlapping 80-row subsets, <=72 parameters']),
        interpretation='Improvement cannot be attributed solely to the linear solver; information, hypothesis family and capacity differ.',
        T007R='Prior failed recurrence and zero physical fits preserved; no repaired numerical claim'))
    raw_paths=[]
    for point_id in range(128):
        for stage in ('calibration','validation'):
            p=ROOT/'workflow/outbox/ULRICH_NLHE_T006/groups'/f'{point_id:03d}'/(stage+'_raw.npz')
            assert p.is_file()
            raw_paths.append(dict(point_id=point_id,stage=stage,path=str(p.relative_to(ROOT)).replace('\\','/'),sha256=sha(p),bytes=p.stat().st_size))
    save(WORK/'RAW_CACHE_LAYOUT_DIAGNOSIS.json',dict(status='READ_ONLY_METADATA_DIAGNOSIS_NO_REPAIR',
        attempted_path='workflow/outbox/ULRICH_NLHE_T006/measured_tensors.npz',attempted_path_exists=False,
        actual_saved_inputs=raw_paths,
        proposed_future_fix='Read per-group calibration_raw.npz and validation_raw.npz through the existing guarded loader; preserve all candidates and do not refit. Requires a separately authorized repair/validation task.',
        raw_arrays_opened_in_T007S=False,new_physics_needed=False))
    save(WORK/'exposure_register.json',dict(mode='construction_informed_no_final_answer',
        train_ids=list(range(96)),exposed_development_ids=list(range(96,128)),reserved_closed_ids=list(range(128,160)),
        reserved_targets_loaded=0,reserved_predictions=0,reserved_diagnostics=0,new_physical_evaluations=0,
        raw_response_arrays_loaded=0,response_validation='NOT_EXECUTED: input layout error',
        historical_blinding_claim=False,source_final_answer_accessed=False,development_is_prospective=False))
    save(WORK/'preservation_audit.json',dict(protected_files_verified=len(protected),all_prior_source_and_outbox_hashes_match=True,
        prior_task_state_unchanged=True,ledger_prefix_preserved=True,unmatched_started_events=0))
    save(WORK/'executed_commands.json',runs)
    command_text='# Actually executed commands\n\nRun from the canonical repository root. These are recorded commands, not authorization to rerun a closed task. Reproduction requires the same cached inputs and matching source hashes in a separately authorized fresh task workspace.\n\n'
    for r in runs:
        command_text+=f"{r['attempt_id']}: {r['status']}; {r['elapsed_seconds']} accounted seconds.\n\n```powershell\n"
        record=read(WORK/r['attempt_id']/'command.json');python=record['command'][0]
        command_text+=f"& '{python}' -B scripts/run_framework_checks.py --task {TASK} --timeout {record['timeout_seconds']} {r['attempt_id']} "+' '.join(record['command'][2:])+'\n```\n\n'
    (WORK/'EXECUTED_COMMANDS.md').write_text(command_text,encoding='utf-8')
    state['state_version']+=1;state['scientific_status']=metrics['status']
    if TASK not in state['authorized_task_ids']:state['authorized_task_ids'].append(TASK)
    state['latest_return_path']='workflow/outbox/ULRICH_NLHE_T007S/report.md'
    state['per_task_consumption'][TASK].update(status=metrics['status'],repair_cycles_consumed=1,
        remaining_seconds=30-elapsed,repair_cycles_remaining=0,no_further_execution_authorized=True)
    state['current_ulrich_structured_task'].update(status=metrics['status'],completed_utc=datetime.now(timezone.utc).isoformat(),
        scientific_seconds=elapsed,summary=metrics,return_path=state['latest_return_path'],
        packet_path='workflow/outbox/ULRICH_NLHE_T007S_return.zip',stop_for_review=True)
    save(ROOT/'workflow/state.json',state)
    source_paths=['AGENTS.md','scripts/run_framework_checks.py','scripts/prepare_ulrich_t007s.py','scripts/package_ulrich_t007s.py',
        'src/qgeom/discovery/spectral_ir.py','src/qgeom/discovery/spectral_factors.py','src/qgeom/discovery/factored_reconstruction.py',
        'src/qgeom/benchmarks/ulrich_nlhe/structured_spectral_run.py','tests/test_spectral_ir.py','tests/test_factored_reconstruction.py',
        'docs/structured_spectral_reconstruction.md',f'configs/{TASK}.json']
    hashes={p:sha(ROOT/p) for p in source_paths}
    save(WORK/'current_source_hashes.json',hashes)
    # Copy current files, including new files not yet tracked by Git, into a real patch.
    patch=[]
    for name in source_paths:
        before_path=WORK/'before'/name
        oldtext=before_path.read_text(encoding='utf-8').splitlines(keepends=True) if before_path.exists() else []
        newtext=(ROOT/name).read_text(encoding='utf-8').splitlines(keepends=True)
        patch.extend(difflib.unified_diff(oldtext,newtext,fromfile='a/'+name if oldtext else '/dev/null',tofile='b/'+name))
    (WORK/'changes.patch').write_text(''.join(patch),encoding='utf-8')
    report=f'''# ULRICH_NLHE_T007S return — version 1.0

Full task ID: `{TASK}`.

**Verdict: NUMERICAL_IMPLEMENTATION_INCONCLUSIVE.** The generic construction-informed backend is implemented and its mandatory controls passed. Eight nonzero coefficient candidates pass TRAIN, exposed DEVELOPMENT, subset stability and raw-expression conversion; three channels pass the numerical-zero policy. Complete response closure is **unverified** because the response adapter requested a nonexistent aggregate cache file. No global candidate freeze was created.

## Phase outcomes

| Phase | Actual result |
|---|---|
| Preflight | No prior T007S attempt; all 14 supplied archive/member identities verified. Live remaining allocation was 25.187172399908263 seconds. |
| A: construction | Passed; raw ordered graph and separate affine inheritance certificate frozen before coefficient targets. |
| B: implementation | Eight fail-fast control bundles cover all nine required categories; all passed. |
| C: coefficients | Completed prescribed first-eligible-tier search: 989 primary fits, 16 subset fits, {rejections} rank/condition rejections retained. |
| D: exposed responses | FileNotFoundError before assembly; zero response blocks checked. |

Information regime: **construction_informed_no_final_answer**. The unchanged accepted raw trace supplies possible propagator factors; no published geometric coefficient answer or per-channel denominator was supplied. Historical source/chat exposure remains acknowledged. This is not a data-only or prospectively blind result.

## Actual failures and stopping

1. `prepare-01` used shell-default Python 3.10 and failed on `import numpy` before any controls, target access or source freeze. It consumed 0.13919740001438186 seconds. The one repair allowance corrected the invocation to the already installed Python 3.13 executable; no dependencies or scientific settings changed.
2. `responses-01` failed opening `workflow/outbox/ULRICH_NLHE_T006/measured_tensors.npz`. This aggregate does not exist in the accepted cache. The actual 256 files are `groups/000..127/{{calibration,validation}}_raw.npz`; their paths and hashes are recorded in `RAW_CACHE_LAYOUT_DIAGNOSIS.json`. This is an adapter layout error, not evidence of failed physical closure. It consumed 0.516667400021106 seconds. With the repair allowance used, no correction or rerun was made. The failing code and traceback are preserved.

`STOP.json`, both FAILED ledger events, original command output and all successful controls remain. The earlier T007 failed search, recognition deviation and timeout, and T007R recurrence failure/extra S3 continuation are unchanged. T007R's old fail-fast patch remains historically unverified; the new common fail-fast guard passed a mocked failure test.

## Frozen factor family and coefficient map

The compiler produces f0 = xi_minus^2 + 0.18^2 and f1 = xi_plus^2 + 0.18^2, each with conservative upper exponent four. Addition takes LCM bounds; products add occurrences along ordered band paths; energy derivatives increase resolvent multiplicity; real projection includes conjugate words. R/A powers map to squared-modulus exponent max(r,a), not r+a. The graph/ledger preserve both exchanged triangular words and the contact word. No geometric trace contraction was performed.

The separate certificate uses Phi(s)=Phi0 diag(lambda^d), lambda=gap/3.5>0. T006's full-rank unregularized column-scaled least-squares map yields C=diag(lambda^-d)L0 y with fixed L0. Raw triangular/contact words have affine powers three/two; max d=2. Thus this declared basis introduces no negative gap power. This certificate is specific to the supplied design, not a theorem for arbitrary bases.

The complete divisor family has 25 choices and 300 numerator/denominator pairs per channel, with p=0..11. The complete schedule is frozen and exact examined/unexamined IDs are supplied. Higher tiers stop after the first eligible complete tier. No favorable denominator prefix was chosen. All raw factors are strictly positive for real energies at fixed Gamma; the 41x41 screen is separately recorded as a numerical diagnostic.

## Channel results

| Channel | Status / selected ID | Fits | Parameters | TRAIN relative L2 | DEVELOPMENT relative L2 | Subset agreement |
|---|---|---:|---:|---:|---:|---:|
'''
    for r in rows:
        fmt=lambda v:'—' if v is None else f'{v:.4g}'
        report+=f"| {r['channel']} | {r['selected_id'] or 'numerical zero'} | {r['candidate_fits']} | {r['numerator_parameters'] or '—'} | {fmt(r['train_relative_l2'])} | {fmt(r['development_relative_l2'])} | {fmt(r['subset_agreement'])} |\n"
    report+=f'''
All eight nonzero candidates pass the original 1e-8 true relative L2 and 1e-6 stabilized pointwise gates. The worst DEVELOPMENT relative L2 is {metrics['maximum_development_relative_l2']:.12g}; worst pointwise error is {metrics['maximum_pointwise_relative']:.12g}. Subset fits recompute preprocessing on overlapping IDs 0..79 and 16..95; worst agreement is {metrics['maximum_subset_agreement']:.12g}, below 1e-6. These are overlapping stability checks, not independent tests. Selected models have 6–28 parameters, within the 72-parameter subset limit. No constants were snapped, recognized or inserted. The expression AST stores exact representations of fitted floating-point numbers; that is not exact physical constant recovery.

Each channel directory contains original-unit predictions for all 128 exposed rows. Nonzero directories include the stable model, normalization, numerator, singular values, subset models, and separately checked raw expression. Raw-expression conversion errors are measured on TRAIN, DEVELOPMENT and the unlabeled domain screen; worst is {metrics['maximum_raw_conversion_relative']:.12g}. Zero checks retain TRAIN contribution/uncertainty and subsequent DEVELOPMENT contribution. They are numerical-zero candidates, not exact-zero identities.

## Controls and comparison

Three unrelated 2x2 Hermitian fixtures give zero discrepancy against the accepted matrix word and Hall projection. Synthetic repeated-pole (denominator degree ten) and excluded-gap functions pass distinct-point recovery at approximately 8.53e-16 and 7.47e-15 relative L2. The controls cover sign change, positive factors, shifted energy, derivative multiplicities, arbitrary variable names, affine inversion, weighting, full-rank rejection, normalization, serialization, conversion, reserved-ID rejection before I/O, mocked fail-fast behavior and explicit unsupported thermal-integral handling. Exact fixtures were frozen before control execution. Eight control bundles are not eight new physical experiments.

`baseline_comparison.json` preserves cached T007 errors without rerunning them. T007 had eight failed nonzero channels and three numerical zeros; T007R made zero physical fits after its numerical failure. T007S changes allowed information, factor representation, numerator capacity and subset policy. Improvement cannot be attributed solely to a solver change. No response-level improvement is claimed until the cache adapter is repaired and that stage actually runs.

## Scope, provenance and accounting

Fixed T=0, Gamma=0.18, mu=0, q=0, provisional_S8_unit_integral normalization and pointwise Hall target are unchanged. There is no learned Gamma dependence, nonlinear-response recalculation, geometry generation, tomography, neural training or new data. TRAIN is IDs 0..95; DEVELOPMENT 96..127 was already exposed. All 32 reserved IDs remain closed: no targets, features, predictions or diagnostics.

The historical archive-hash discrepancy is resolved additively: `feea69...` is exactly the **T007R handoff** ZIP hash; `6cf58f...` is the verified **T007 return** ZIP hash. This is a distinction between artifacts, not evidence of repackaging or altered payloads. See `PRIOR_HASH_RECONCILIATION.json`; old metadata is untouched.

All {len(protected)} protected prior source/evidence files match their original hashes. The ledger prefix and previous task states are preserved. No commit or push was performed. The return includes actual source, patch, frozen configuration, hashes, input identities, saved output and exact executed commands. Python 3.13.1, NumPy 2.2.2 and SciPy 1.15.3 were used for successful numerical runs; per-run versions include BLAS configuration and platform.

Task use: **{elapsed:.12f} / 30 seconds**, including both failed commands. Cumulative use: **{state['cumulative_numerical_subprocess_seconds']:.12f} / 900 seconds**. Remaining cumulative budget: {state['remaining_project_seconds']:.12f} seconds. Two numerical threads and one worker were enforced; numerical subprocesses had 9-second timeouts. AI interaction usage is unavailable and is not represented by these subprocess timings. Administrative hashing/packaging performed no new numerical checks.

The task is closed for review despite remaining time. A future separately authorized repair can read the existing per-group raw caches and validate the saved candidates without refitting. No such continuation is authorized by this return. These coefficient candidates are not an exact identity or prospective recovery claim.
'''
    (WORK/'report.md').write_text(report,encoding='utf-8')
    save(WORK/'git_after.json',dict(head=git('rev-parse','HEAD').strip(),branch=git('branch','--show-current').strip(),status=git('status','--short'),push=False))
    shutil.copytree(WORK,OUT)
    for name in source_paths:copy(ROOT/name,OUT/'current_source'/name)
    for p in INBOX.iterdir():
        if p.is_file():copy(p,OUT/'handoff'/p.name)
    for name in ['coefficient_table.csv','feature_reconstruction.json','base_features.npz']:
        copy(ROOT/'workflow/outbox/ULRICH_NLHE_T006'/name,OUT/'T006_reference'/name)
    for name in ['workflow/state.json','workflow/budget_ledger.csv','AGENTS.md']:
        copy(ROOT/name,OUT/'live'/name)
    manifest={str(p.relative_to(OUT)).replace('\\','/'):sha(p) for p in OUT.rglob('*') if p.is_file()}
    save(OUT/'MANIFEST_SHA256.json',manifest)
    with zipfile.ZipFile(ARCHIVE,'x',compression=zipfile.ZIP_DEFLATED,compresslevel=6) as z:
        for p in sorted(OUT.rglob('*')):
            if p.is_file():z.write(p,str(p.relative_to(OUT)).replace('\\','/'))
    with zipfile.ZipFile(ARCHIVE) as z:
        assert z.testzip() is None
        for name,digest in manifest.items():assert hashlib.sha256(z.read(name)).hexdigest()==digest,name
        assert read(OUT/'metrics.json')['task_id']==TASK
        assert TASK in z.read('report.md').decode('utf-8')
        assert 'STRUCTURED_CANDIDATE_FREEZE.json' not in z.namelist()
    retained=sum(p.stat().st_size for root in [WORK,OUT,INBOX] for p in root.rglob('*') if p.is_file())+ARCHIVE.stat().st_size
    retained+=sum((ROOT/p).stat().st_size for p in source_paths)
    assert ARCHIVE.stat().st_size<=10*1024**2 and retained<=25*1024**2,(ARCHIVE.stat().st_size,retained)
    validation=dict(task_id=TASK,archive=str(ARCHIVE),sha256=sha(ARCHIVE),bytes=ARCHIVE.stat().st_size,
        files=len(manifest)+1,retained_new_task_bytes=retained,crc_and_payload_hashes_passed=True,
        prior_evidence_preserved=True,ledger_append_only=True,scientific_status=metrics['status'])
    save(ARCHIVE.with_suffix('.validation.json'),validation);print(json.dumps(validation,indent=2))


if __name__=='__main__':main()
