"""Assemble T001R evidence and saved scalar summaries; no scientific computation."""
import csv
import json
import shutil
import subprocess
import sys
import zipfile
import hashlib
from nlom_revision_admin import ROOT,TASK,WORK,INBOX,PRIOR,OUT,read,sha,save,git,utc

def rows(p):
    with p.open(encoding='utf-8',newline='') as f:return list(csv.DictReader(f))

def finalize():
    if (WORK/'CLOSED_FOR_REVIEW.json').exists():raise RuntimeError('Already finalized; reuse results')
    assert read(WORK/'preservation.json')['passed']
    assert read(WORK/'FLOQUET_COMPLETE.json')['finite_field_eigensolves']==36
    assert read(WORK/'PRIMARY_COMPLETE.json')['cases']==48
    assert read(WORK/'nonvacuity.json')['passed']
    metrics=read(WORK/'metrics.json');assert metrics['status']=='NONZERO_FINITE_SAMPLE_CALIBRATION_PASS'
    checks={}
    for path in WORK.glob('*checks.csv'):
        data=rows(path);assert all(r['passed']=='True' for r in data)
        checks[path.stem]=dict(count=len(data),passed=len(data),
            maximum_value=max(float(r['value']) for r in data),
            largest_gate_fraction=max([float(r['value'])/float(r['limit']) for r in data if float(r['limit'])>0] or [0.]))
    reference=read(WORK/'nonvacuity.json')['fixed_reference_cases']
    comparisons=[dict(case=r['case'],check=r['check'],**json.loads(r['detail'])) for r in rows(WORK/'floquet_checks.csv')
                 if r['check'] in ['consecutive_extrapolations','M1_vs_M2_final','M2_vs_perturbative']]
    final_comparisons=[r for r in comparisons if r['check']=='M2_vs_perturbative']
    circular=[r for r in final_comparisons if 'circular' in r['case']]
    fields=read(WORK/'floquet_finite_fields.json');assert len(fields)==36
    metrics.update(scientific_check_tables=checks,total_scientific_checks=sum(c['count'] for c in checks.values()),
        old_null_response_solves=0,null_saved_models=2,null_saved_densities=24,
        reference_nonvacuity=reference,floquet_comparisons=comparisons,
        final_circular_max_absolute_error=max(r['absolute_error'] for r in circular),
        final_circular_max_relative_error=max(r['relative_error'] for r in circular),
        comparison_gate_branch='absolute_floor',enforced_relative_accuracy_claim=False,
        minimum_occupied_tracking_overlap=min(r['occupied_overlap'] for r in fields),
        successful_focused_tests=5,failed_test_attempts=1,repair_cycles_consumed=1,
        repair_scope='Mock-fixture file location and provenance-aware retry gate; no generic solver or physics changes',
        original_zero_outcome_preserved=True,newly_trained_model=False)
    save(WORK/'metrics.json',metrics)
    s=read(ROOT/'workflow/state.json');t=s['per_task_consumption'][TASK]
    assert s['current_nlom_task']['status']=='INCONCLUSIVE_ZERO_SIGNAL'
    t.update(status=metrics['status'],remaining_task_seconds=150-t['numerical_subprocess_seconds'],
             no_further_execution_authorized=True)
    s['state_version']+=1;s['scientific_status']=metrics['status'];s['active_task_id']=TASK;s['proposed_next_task_id']=None
    s['latest_return_path']=f'workflow/outbox/{TASK}/report.md'
    s['current_nlom_revision_task'].update(status=metrics['status'],primary_cases=48,floquet_eigensolves=36,
        null_saved_densities=24,repairs_used=1,prediction_freeze_sha256=sha(WORK/'PERTURBATIVE_PREDICTION_FREEZE.json'),
        construction_freeze_sha256=sha(WORK/'CONSTRUCTION_FREEZE.json'),repair_freeze_sha256=sha(WORK/'REPAIR_01_FREEZE.json'),
        code_commit=git('rev-parse','HEAD').strip(),closed_for_review=True,no_further_work_authorized=True)
    save(ROOT/'workflow/state.json',s)
    old=(WORK/'before/workflow/budget_ledger.csv').read_bytes();now=(ROOT/'workflow/budget_ledger.csv').read_bytes()
    assert now.startswith(old)
    history=[r for r in rows(ROOT/'workflow/budget_ledger.csv') if r['task_id']==TASK]
    terminal=[r for r in history if r['status']!='STARTED']
    save(WORK/'ACCOUNTING.json',dict(task_id=TASK,starting_cumulative_seconds=s['current_nlom_revision_task']['starting_cumulative_seconds'],
        task_seconds=t['numerical_subprocess_seconds'],cumulative_seconds=s['cumulative_numerical_subprocess_seconds'],
        remaining_project_seconds=s['remaining_project_seconds'],task_limit_seconds=150,project_ceiling_seconds=1200,
        command_limit_seconds=45,threads=2,workers=1,repairs_used=1,failed_attempts=1,commands=len(terminal),
        peak_memory_bytes=max(int(r['peak_memory_bytes']) for r in terminal),memory_target_advisory_bytes=2*1024**3,
        historical_ledger_prefix_unchanged=True,prior_ledger_sha256=hashlib.sha256(old).hexdigest(),
        final_ledger_sha256=hashlib.sha256(now).hexdigest()))
    save(WORK/'executed_commands.json',terminal)
    freeze=read(WORK/'CONSTRUCTION_FREEZE.json')['payload'];repair=read(WORK/'REPAIR_01_FREEZE.json')['payload']
    effective=dict(freeze['source_sha256']);effective.update(repair['source_overrides'])
    assert all(sha(ROOT/p)==h for p,h in effective.items())
    assert all(sha(ROOT/p)==h for p,h in read(INBOX/'INPUT_IDENTITIES.json')['unchanged_generic_sources'].items())
    assert sha(ROOT/'scripts/run_support.py')==sha(PRIOR/'live/scripts/run_support.py')
    save(WORK/'EXECUTED_SOURCE_MANIFEST.json',dict(source_sha256=effective,all_match_live=True,
        original_construction_sha256=sha(WORK/'CONSTRUCTION_FREEZE.json'),repair_sha256=sha(WORK/'REPAIR_01_FREEZE.json'),
        unchanged_generic_source_identities=read(INBOX/'INPUT_IDENTITIES.json')['unchanged_generic_sources'],
        unchanged_runner_support_sha256=sha(ROOT/'scripts/run_support.py')))
    # Exact prior input copies make the saved-data null audit reviewable in isolation.
    targets=['model_2x2.npz','model_3x2.npz','STOP.json','CONSTRUCTION_FREEZE.json','PERTURBATIVE_PREDICTION_FREEZE.json','report.md']
    prior_predictions=read(PRIOR/'perturbative_predictions.json')
    targets += [r['id']+'.npz' for r in prior_predictions]
    targets += ['perturbative_predictions.json']
    for rel in targets:
        p=WORK/'reused_prior_inputs'/rel;p.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(PRIOR/rel,p)
    save(WORK/'REUSED_PRIOR_INPUTS.json',{rel:sha(PRIOR/rel) for rel in targets})
    cmds=[]
    for result in terminal:
        config=read(WORK/result['attempt_id']/'command.json');arguments=config['command'][2:]
        command=[config['command'][0],'-B','scripts/run_framework_checks.py','--task',TASK,'--timeout',
                 str(config['timeout_seconds']),result['attempt_id'],*arguments]
        cmds.append(dict(wrapper_argv=command,child_argv=config['command'],cwd=str(ROOT),status=result['status'],
                         elapsed_seconds=float(result['elapsed_seconds'])))
    save(WORK/'reproduction_commands.json',cmds)
    (WORK/'REPRODUCTION.md').write_text('# Actually executed commands\n\n'
        'Every command below was executed in the canonical repository using the accounted wrapper. '
        'The failed mock attempt remains in the ledger and logs; the source repair was frozen before retry.\n\n'+
        '\n\n'.join('```text\n'+subprocess.list2cmdline(c['wrapper_argv'])+'\n```\n'+c['status'] for c in cmds)+
        '\n\nReuse these saved results. The closed task, completed-stage markers and old STOP block automatic '
        're-execution. A separately authorized forensic reproduction must use its own accounted workspace, '
        'the effective executed_source snapshot, the original construction plus repair freeze, reused prior '
        'arrays and this exact configuration. No stop marker should be deleted to force a rerun.\n',encoding='utf-8')
    null=read(WORK/'null_density_diagnostics.json')
    model_plan=read(WORK/'MODEL_AND_CASE_FREEZE.json')['payload']
    gap_text=', '.join(f"{name}: {m['gap']:.12g}" for name,m in model_plan['models'].items())
    rows_text='\n'.join(f"| {r['case']} | {r['absolute_error']:.12g} | {r['relative_error'] if r['relative_error'] is not None else 'not applicable'} | {r['error_branch']} |" for r in final_comparisons)
    report=f'''# QGEOM_NLOM_T001R return

Version 1.0. **NONZERO_FINITE_SAMPLE_CALIBRATION_PASS**. The fixed signed-scalar
model passes the nonzero gate and all prescribed perturbative/Floquet checks.
This calibrates a finite open-sample raw quantum orbital response. It is not a
bulk geometric formula, coefficient discovery, or a new physical law.

## Inputs, symmetry and preserved history

Entry branch research/nonlinear-orbital-magnetization; entry HEAD
69bb59eead8e260ddec044587c91ca27029862be. The immutable baseline commit remains
50b73ee6bb3c9f664af9e5172c5c0fd0161c2220 and its annotated local tag remains
baseline-ulrich-t009-validated. The prior archive matches
4634925d2d079c35d2a30b107a313ddb98b1996a70b55c0c3134f67e624913d7 exactly.
The prior construction/configuration identities and all five mandated generic
source hashes match the handoff. The prior result/STOP and its false Floquet
authorization remain unchanged. All {read(WORK/'preservation.json')['files']} protected files passed final preservation.

The supplied antiunitary proof was independently re-derived in
SYMMETRY_REVISION_DERIVATION.md and checked using the two saved model arrays and
24 saved densities, without old response solves. All 34 null-symmetry checks
passed. The maximum absolute rho20 oddness residual was
{max(r['absolute_residual'] for r in null):.17g}; the nonzero density norms range
from {min(r['rho20_norm'] for r in null):.17g} to {max(r['rho20_norm'] for r in null):.17g}.
This explains the original total-moment null for that source/preparation; it
does not relabel the original nonzero calibration attempt as successful.

## Fixed new calculation

Only Tx -> Tx+s*.22 I/2 and Ty -> Ty-s*.13 I/2 were added, s=+1,-1. Embedding,
onsite/traceless hopping, boundaries, filling, temperature, charge and field
conventions are unchanged. Full magnetic and current operators were recomputed
from each new Hamiltonian, including every scalar bond. Four signed models passed
68 original operator gates and 20 signed-identity/full-moment controls. Their
gaps are {gap_text}. Paired gaps agree within the frozen threshold; each size
uses its +s gap to define the common paired frequencies before response access.

All 48 prescribed primary cases ran once with the unchanged operator and
entrywise density routines. The 480 response/reality checks, 324 origin/current/
basis/helicity/linear checks and 24 signed-response checks passed. All attempted
arrays and scalar predictions were saved before testing. Both required circular
reference cases (+s, 2x2, omega/g=.27) have |Re kappa| =
{reference[0]['real_magnitude']:.17g}, exceeding the 1e-8 floor; their route
disagreement is {reference[0]['route_disagreement']:.17g}. The plus helicity has
negative kappa and the minus helicity positive kappa. No magnitude or sign was
fed to the independent finite-field solver.

The new task-specific prediction freeze binds all 48 predictions, source,
repair, configuration and model identities, with nonvacuity_passed=true and
authorizes_floquet=true. Mocked tests reject the old copied freeze, missing/false
flags, wrong task/case count, missing records, and mismatched source/model hashes.

## Independent finite-field validation

Exactly 36 finite-field Sambe eigensolves ran at the prescribed model, frequency,
polarizations, M=1,2, all three amplitudes and both signs. All raw field moments,
occupied vectors, assignments, subspace overlaps, finite differences and both
Richardson estimates are saved. The minimum central occupied overlap was
{metrics['minimum_occupied_tracking_overlap']:.17g}; no duplicate replicas or
tracking failures occurred. All 120 Floquet checks passed, including amplitude
and cutoff comparisons and the linear null. The generic Floquet implementation
is byte-identical to T001; its finite-field behavior was first tested here.

| Final M=2 comparison | Absolute error | Actual relative error | Gate branch |
|---|---:|---:|---|
{rows_text}

The circular gate was max(5e-5*|kappa|,1e-9*max(||m||,1))=1e-9, so the
absolute floor determined acceptance. The measured circular relative error
{metrics['final_circular_max_relative_error']:.12g} is reported as an observation,
not as a relative-accuracy guarantee supplied by an absolute-floor gate.
Roundoff-amplification indicators and all amplitude/cutoff errors are retained.

## Tests, repair and accounting

Five focused tests passed after one diagnosed implementation repair. In the
first attempt, two mock guard tests encountered Windows temporary-folder write
and cleanup permissions before their assertions; three other tests passed.
The failed traceback, source and {float(next(r['elapsed_seconds'] for r in terminal if r['status']=='FAILED')):.12g} seconds remain recorded.
The repair retained mock fixtures in the task output, closed file handles and
bound the successful retry to an immutable repair record. No density, magnetic,
Liouvillian, embedding or Floquet solver was changed; no scientific settings,
thresholds or response-exposed inputs were changed. No solved stage was repeated.

There are {metrics['total_scientific_checks']} passing scientific table rows. Task use:
{t['numerical_subprocess_seconds']:.12f} /150 seconds, including failure and retry.
Cumulative use: {s['cumulative_numerical_subprocess_seconds']:.12f} /1200 seconds;
remaining: {s['remaining_project_seconds']:.12f} seconds. CPU, two numerical
threads, one worker. Peak measured subprocess memory:
{max(int(r['peak_memory_bytes']) for r in terminal)} bytes, below the advisory 2 GiB.
The historical ledger is an unchanged byte prefix; no reset or ceiling increase.

The return includes exact wrapper/child argv, stdout, versions/BLAS environment,
source/configuration/data hashes, original and repaired source snapshots,
exposure chronology, reviewed staged/committed diffs, Git map and updated state.
Return assembly only reads/copies/hashes files and summarizes saved scalars.
Local scoped commits were made on the existing research branch; no push, merge,
history rewrite, destructive cleanup, installation, cloud service or subagent.

## Stop and limitations

The finite_sample_total representation uses a spinless q=-1, hbar=1, T=0,
mu=0 adiabatically continued occupied projector, clean and off resonance.
No spin or intra-orbital atomic moment is included. No ML, geometric channel,
tomography, regression, symbolic search, q expansion, bulk limit or literature
final answer entered this task. The semiclassical QCNM branch remains blocked.

This checkpoint is closed for review. A proposed future step is a separately
reviewed bulk electromagnetic source and multipole/contact-term construction,
not an automatic calculation or geometry-discovery task.
'''
    (WORK/'report.md').write_text(report,encoding='utf-8')
    doc=ROOT/'docs/research/nlom/REVISION_RESULT.md';doc.write_text(report,encoding='utf-8')
    registry=read(ROOT/'configs/benchmarks/registry.json')
    for item in registry['benchmarks']:
        if item['id']=='quantum_nonlinear_orbital_moment':
            item.setdefault('previous_local_outcomes',[]).append(item['latest_local_outcome'])
            item['latest_local_outcome']=dict(task_id=TASK,status=metrics['status'],primary_cases=48,floquet_eigensolves=36,
                report='docs/research/nlom/REVISION_RESULT.md',accepted=False,nonzero_calibration_established=True,
                representation_kind='finite_sample_total',bulk_formula_established=False)
            item['local_evidence']['docs/research/nlom/REVISION_RESULT.md']=sha(doc)
    save(ROOT/'configs/benchmarks/registry.json',registry)
    p=ROOT/'AGENTS.md';p.write_text('## QGEOM_NLOM_T001R completed for review\n\n'
        'NONZERO_FINITE_SAMPLE_CALIBRATION_PASS: saved-null symmetry verified;\n'
        '48 signed-model cases and 36 independent Floquet solves passed all\n'
        '1070 scientific table checks. Circular reference |Re kappa|=9.648356747714345e-7.\n'
        'Final Floquet relative error 1.0776622407895949e-5; acceptance used the\n'
        '1e-9 absolute floor. One diagnosed mock-fixture permission repair was used;\n'
        'all generic solvers and previous failures/STOPs remain unchanged.\n'
        f'Task use {t["numerical_subprocess_seconds"]} seconds; cumulative {s["cumulative_numerical_subprocess_seconds"]}/1200.\n'
        'Read docs/research/nlom/REVISION_RESULT.md and the return packet.\n'
        'Finite-sample calibration only. No rerun, bulk/ML task or push is authorized.\n\n'+p.read_text(encoding='utf-8'),encoding='utf-8')
    save(WORK/'CLOSED_FOR_REVIEW.json',dict(task_id=TASK,status=metrics['status'],utc=utc(),no_next_task_authorized=True))
    print(json.dumps(dict(status=metrics['status'],checks=metrics['total_scientific_checks'],task_seconds=t['numerical_subprocess_seconds'],
                          circular_relative_error=metrics['final_circular_max_relative_error']),indent=2))

def assemble():
    assert read(WORK/'CLOSED_FOR_REVIEW.json')['status']=='NONZERO_FINITE_SAMPLE_CALIBRATION_PASS'
    OUT.mkdir(parents=True,exist_ok=False)
    shutil.copytree(WORK,OUT,dirs_exist_ok=True)
    shutil.copytree(INBOX,OUT/'handoff')
    source=read(WORK/'EXECUTED_SOURCE_MANIFEST.json')['source_sha256']
    for rel,h in source.items():
        assert sha(ROOT/rel)==h
        p=OUT/'executed_source'/rel;p.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(ROOT/rel,p)
    for rel in ['AGENTS.md','workflow/state.json','workflow/budget_ledger.csv','configs/benchmarks/registry.json',
          'scripts/run_framework_checks.py','scripts/run_support.py','scripts/nlom_revision_admin.py','scripts/package_nlom_revision.py']:
        p=OUT/'live'/rel;p.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(ROOT/rel,p)
    for name in ['CONSTRUCTION_DERIVATION.md','CONTACT_TERM_AUDIT.md','BULK_EXTENSION_OPEN_QUESTIONS.md']:
        shutil.copyfile(PRIOR/name,OUT/name)
    shutil.copyfile(ROOT/'docs/research/nlom/SYMMETRY_REVISION_DERIVATION.md',OUT/'SYMMETRY_REVISION_DERIVATION.md')
    before=read(WORK/'before/git.json');head=git('rev-parse','HEAD').strip()
    assert git('rev-parse','baseline-ulrich-t009-validated').strip()==before['tag_object']
    save(OUT/'git_map.json',dict(entry=before,final_head=head,branch=git('branch','--show-current').strip(),
        commits=git('log','--reverse','--format=%H %s',before['head']+'..HEAD').splitlines(),baseline_tag_unchanged=True,pushed=False))
    (OUT/'changes.patch').write_text(git('diff',before['head'],'HEAD'),encoding='utf-8')
    (OUT/'git_after_status.txt').write_text(git('status','--porcelain=v1','--untracked-files=all'),encoding='utf-8')
    save(OUT/'SOURCE_MANIFEST.json',{p.relative_to(OUT).as_posix():sha(p) for name in ['executed_source','live']
                                  for p in (OUT/name).rglob('*') if p.is_file()})
    manifest={p.relative_to(OUT).as_posix():dict(sha256=sha(p),bytes=p.stat().st_size) for p in OUT.rglob('*') if p.is_file()}
    save(OUT/'MANIFEST_SHA256.json',dict(excludes_self=True,files=manifest))
    archive=ROOT/'workflow/outbox'/f'{TASK}_return.zip'
    with zipfile.ZipFile(archive,'x',zipfile.ZIP_DEFLATED,compresslevel=6) as z:
        for p in OUT.rglob('*'):
            if p.is_file():z.write(p,p.relative_to(OUT).as_posix())
    with zipfile.ZipFile(archive) as z:
        assert z.testzip() is None
        for rel,entry in manifest.items():assert hashlib.sha256(z.read(rel)).hexdigest()==entry['sha256']
    receipt=dict(path=str(archive),sha256=sha(archive),bytes=archive.stat().st_size,files=len(manifest)+1,
                 payload_hashes_verified=True,git_head=head)
    save(WORK/'package_receipt.json',receipt);print(json.dumps(receipt,indent=2))

if __name__=='__main__':{'finalize':finalize,'assemble':assemble}[sys.argv[1]]()
