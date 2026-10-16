"""Seal saved T006 evidence without numerical imports, new solves or fits."""
import csv
import difflib
import hashlib
import json
from pathlib import Path
import shutil
import zipfile

ROOT=Path(__file__).resolve().parents[1];WORK=ROOT/'workflow/work/Q1_2B_T006';OUT=ROOT/'workflow/outbox/Q1_2B_T006'
REVIEW=ROOT/'workflow/inbox/Q1_2B_feature_finaltest';ARCHIVE=ROOT/'workflow/outbox/Q1_2B_T006_return.zip'

def read(p):return json.loads(p.read_text(encoding='utf-8'))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(p,v):p.parent.mkdir(parents=True,exist_ok=True);p.write_text(json.dumps(v,indent=2,allow_nan=False)+'\n',encoding='utf-8')
def copy(a,b):b.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(a,b)
def sizes():return {p.relative_to(ROOT).as_posix():p.stat().st_size for p in ROOT.rglob('*') if p.is_file() and '.git' not in p.parts}
def table(head,rows):return '| '+' | '.join(head)+' |\n| '+' | '.join('---' for _ in head)+' |\n'+''.join('| '+' | '.join(str(x) for x in r)+' |\n' for r in rows)
def csvfile(path,rows):
    if not rows:return
    with path.open('w',newline='',encoding='utf-8') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader()
        for row in rows:writer.writerow({k:json.dumps(v) if isinstance(v,(list,dict)) else v for k,v in row.items()})

def main():
    assert not ARCHIVE.exists() and not (OUT/'report.md').exists(),'Never overwrite a sealed return'
    plan=read(WORK/'evaluation_plan.json');cfg=plan['config'];old=read(WORK/'old_file_manifest.json')
    runs=sorted(WORK.glob('science-*'));controls=sorted(WORK.glob('controls-*'))
    assert len(runs)<=1 and len(controls)==1
    run=runs[0] if runs else None;control=controls[0]
    m=read(run/'metrics.json') if run and (run/'metrics.json').exists() else {}
    ex=read(run/'execution.json') if run else {};probe=read(control/'execution.json')
    test_log=(run/'test_output.txt').read_text(encoding='utf-8') if run else ''
    tests_ok='Ran 8 tests' in test_log and test_log.strip().endswith('OK') and ex.get('status')=='PASSED'
    unchanged=[p for p in old['files'] if p not in plan['mutable_old_paths']]
    for p in unchanged:assert sha(ROOT/p)==old['files'][p]['sha256'],p
    for rel,h in {**plan['input_sha256'],**plan['code_sha256'],**plan['protected_scientific_files']}.items():assert sha(ROOT/rel)==h,rel
    for r in m.get('primary_records',[]):assert sha(ROOT/r['path'])==r['sha256']
    for w in m.get('witnesses',[]):assert sha(ROOT/w['path'])==w['sha256']
    if m.get('primary_test_result_sha256'):assert sha(OUT/'PRIMARY_TEST_RESULT.json')==m['primary_test_result_sha256']
    ledger=ROOT/'workflow/budget_ledger.csv'
    assert ledger.read_bytes().startswith((WORK/'before/workflow/budget_ledger.csv').read_bytes())
    with ledger.open(newline='',encoding='utf-8') as f:events=list(csv.DictReader(f))
    starts={r['command_id'] for r in events if r['status']=='STARTED'};ends=[r for r in events if r['status']!='STARTED']
    assert starts=={r['command_id'] for r in ends} and len(starts)==len(ends)
    task_ends=[r for r in ends if r['task_id']=='Q1_2B_T006'];assert len(task_ends)==1+len(runs)
    state=read(ROOT/'workflow/state.json');before=read(WORK/'before/workflow/state.json')
    task=state['per_task_consumption']['Q1_2B_T006'];spent=task['numerical_subprocess_seconds'];total=state['cumulative_numerical_subprocess_seconds']
    assert abs(total-before['cumulative_numerical_subprocess_seconds']-spent)<1e-7
    assert abs(spent-sum(float(r['elapsed_seconds']) for r in task_ends))<1e-7
    chron=[json.loads(line) for line in (WORK/'exposure_events.jsonl').read_text(encoding='utf-8').splitlines()] if (WORK/'exposure_events.jsonl').exists() else []
    exposed=any(e['event']=='FINAL_TEST_EXPOSURE_START' for e in chron)
    status='READY_FOR_REVIEW' if tests_ok and m.get('complete') and m.get('numerical_quality') and probe['status']=='CONTROL_VERIFIED' else 'HOLD_FOR_REVIEW'
    if ex.get('status')=='TIMED_OUT' or spent>45 or total>600:status='BUDGET_STOP'
    if not runs and probe['status']!='CONTROL_VERIFIED':status='BLOCKED'
    digest=hashlib.sha256(json.dumps(plan['code_sha256'],sort_keys=True).encode()).hexdigest()
    exposure=dict(task_id='Q1_2B_T006',N=256,case_ids=['H7','H8'] if exposed else [],status='EXPOSED' if exposed else 'UNTOUCHED',
        event_log='workflow/work/Q1_2B_T006/exposure_events.jsonl',event_log_sha256=sha(WORK/'exposure_events.jsonl') if chron else None,
        selection_sha256=cfg['selection_sha256'],reserved_manifest_sha256=cfg['reserved_sha256'],
        future_use='Both H7/H8 are exposed forever after FINAL_TEST_EXPOSURE_START, even if a run is partial or fails.',
        historical_manifest_note='The unchanged T005 RESERVED_UNTOUCHED manifest is a pre-test snapshot. This event record and live state govern current exposure.')
    flags=dict(numerical_quality=m.get('numerical_quality',False),frozen_prediction_success=m.get('frozen_prediction_success'))
    checks=m.get('checks',[]);passed=sum(c['status']=='PASS' for c in checks)
    task.update(status=status,base_solves=m.get('solver_calls',0),matrix_samples=m.get('matrix_samples',0),shifted_solves=0,
        fits=0,svds=0,optimizations=0,test_methods_passed=8 if tests_ok else 0,checks_passed=passed,
        repair_scope='Administrative only; scientific rerun refused after exposure',**flags)
    summary=f'T006 frozen final test returned {status}; primary_success={flags["frozen_prediction_success"]}; H7/H8 {exposure["status"]}. No refits or later work.'
    state.update(state_version=23,scientific_status=status,latest_return_path='workflow/outbox/Q1_2B_T006/report.md',
        repository_version_or_hash='sha256:'+digest,current_summary=summary)
    state['branches']['Q1_2B'].update(status=status,active_task_id='Q1_2B_T006',accepted_stages=[1,2,3,4,5],
        latest_return_path=state['latest_return_path'],pending_review='Frozen final test on H7/H8 at N256',
        reserved_test_status=exposure['status'],final_test_exposure=exposure,
        final_test=dict(selection_sha256=cfg['selection_sha256'],aggregate_relative_l2=m.get('primary_aggregate_relative_l2'),
            primary_errors={r['case_id']:r['error']['relative_l2'] for r in m.get('primary_records',[])},**flags),
        later_steps_authorized=False,unresolved_issues=['T006 awaits online scientific review.',
            'Only two deterministic final-test Hamiltonians; no population-wide or unrestricted-discovery claim.',
            'H7/H8 cannot be fresh tests for later development after exposure.'])
    state['measured_evidence_by_task']['Q1_2B_T006']=dict(task_id='Q1_2B_T006',scientifically_accepted=False,
        tests_passed=8 if tests_ok else 0,checks_passed=passed,base_solves=m.get('solver_calls',0),fits=0,
        primary_errors={r['case_id']:r['error']['relative_l2'] for r in m.get('primary_records',[])},
        aggregate_relative_l2=m.get('primary_aggregate_relative_l2'),exposure=exposure,
        metrics_path='workflow/outbox/Q1_2B_T006/metrics.json',**flags)
    state['decision_history'].append(dict(date='2026-10-15',actor='local_executor',decision='RETURN_Q1_2B_T006_AND_STOP',
        status=status,scientific_batches=len(runs),repairs=task['repair_cycles_consumed'],scientifically_accepted=False,**flags))
    state['unresolved_questions']=[q for q in state['unresolved_questions'] if not q.startswith('Q1_2B_T006 final test')]
    state['unresolved_questions'].append('Online review of Q1_2B_T006 pending. H7/H8 exposure is permanent; no refitting or later task authorized.')
    save(ROOT/'workflow/state.json',state)
    completion=(f'\n\nQ1_2B_T006 returned {status}: {m.get("solver_calls",0)} N256 base solves, '
        f'{m.get("matrix_samples",0)} samples, zero fits or shifted solves. '
        f'{8 if tests_ok else 0} test methods and {passed} checks passed. '
        f'Frozen primary success: {flags["frozen_prediction_success"]}. H7/H8 are {exposure["status"]}. '
        'T005 retains scoped acceptance; T006 awaits online review. Reuse the return ZIP and frozen records. '
        'No scientific rerun, retuning, new test cases or later task is authorized.\n')
    for filename in ('AGENTS.md','README.md'):
        with (ROOT/filename).open('a',encoding='utf-8') as f:f.write(completion)
    OUT.mkdir(exist_ok=True)
    if run:
        for p in run.iterdir():
            if p.is_file():copy(p,OUT/p.name)
    for p in control.iterdir():
        if p.is_file():copy(p,OUT/'control_probe'/p.name)
    for name in ('evaluation_plan.json','evaluation_plan.sha256','exposure_events.jsonl','EXPOSURE_RECORD.json',
                 'old_file_manifest.json','incoming_manifest.json','authorized_state.json'):
        if (WORK/name).exists():copy(WORK/name,OUT/name)
    for a,b in ((WORK/'executed_source',OUT/'executed_source'),(WORK/'before',OUT/'before'),(REVIEW,OUT/'incoming_context')):
        shutil.copytree(a,b)
    copy(ROOT/cfg['freeze_path'],OUT/'T005_SELECTION_FREEZE.json')
    copy(ROOT/cfg['reserved_path'],OUT/'T005_RESERVED_MANIFEST.json')
    for name in ('SCOPE_AMENDMENT.md','SOURCE_CONTRACT.md','ANALYTIC_NOTES.md'):
        copy(ROOT/'workflow/inbox/Q1_2B_restart'/name,OUT/'source_context'/name)
    for rel in ('scripts/prepare_q1_finaltest.py','scripts/package_q1_finaltest.py','AGENTS.md','README.md'):
        copy(ROOT/rel,OUT/'administrative'/rel)
    copy(ROOT/'workflow/state.json',OUT/'state_after.json');copy(ledger,OUT/'budget_ledger_after.csv')
    save(OUT/'array_manifest.json',dict(grid_schema=cfg['grid_schema'],full_arrays=m.get('arrays',[]),witnesses=m.get('witnesses',[]),full_arrays_persisted=False))
    save(OUT/'exposure_summary.json',exposure)
    save(OUT/'immutability_checks.json',dict(old_files_verified=len(unchanged),all_unchanged=True,mutable_old_paths=plan['mutable_old_paths'],
        protected_scientific_files=plan['protected_scientific_files'],ledger_prefix_preserved=True,unmatched_starts=[],
        prior_reserved_manifest_unchanged=True,prior_T005_archive_unchanged=True))
    provenance=dict(task_id='Q1_2B_T006',ticket_sha256=sha(ROOT/'workflow/inbox/Q1_2B_T006.md'),source_digest=digest,
        source_pdf_sha256=sha(ROOT/'workflow/inbox/Q1_2B_restart/source/Non_uniform_Hall_conductivity_and_hydrodynamics.pdf'),
        plan_sha256=sha(WORK/'evaluation_plan.json'),selection_sha256=cfg['selection_sha256'],reserved_sha256=cfg['reserved_sha256'],
        code_sha256=plan['code_sha256'],input_sha256=plan['input_sha256'],source_awareness=plan['source_awareness'],
        git='Pre-existing untracked project, no commits; snapshots and exact small-source diff supplied.',AI_usage='unavailable')
    save(OUT/'provenance.json',provenance)
    changed=['src/qgeom/q1_finaltest.py','tests/test_q1_finaltest.py','configs/Q1_2B_T006.json','scripts/prepare_q1_finaltest.py',
        'scripts/package_q1_finaltest.py','scripts/run_task.py','AGENTS.md','README.md']
    diffs=[]
    for rel in changed:
        p=WORK/'before'/rel;prior=p.read_text(encoding='utf-8').splitlines(keepends=True) if p.exists() else []
        diffs.extend(difflib.unified_diff(prior,(ROOT/rel).read_text(encoding='utf-8').splitlines(keepends=True),
            fromfile='a/'+rel if prior else '/dev/null',tofile='b/'+rel))
    (OUT/'changes.diff').write_text(''.join(diffs),encoding='utf-8')
    csvfile(OUT/'primary_errors.csv',[dict(case_id=r['case_id'],**r['error']) for r in m.get('primary_records',[])])
    csvfile(OUT/'source_diagnostics.csv',[dict(case_id=d['case_id'],predictor=k,**d[k]) for d in m.get('source_diagnostics',[]) for k in ('analytic','numerical_FD','full_OLS','selected_Ridge')])
    csvfile(OUT/'geometry_errors.csv',[dict(case_id=b['case_id'],block=k,**v) for b in m.get('blocks',[]) for k,v in b['geometry_errors'].items()])
    csvfile(OUT/'checks.csv',[dict(case_id=c.get('case_id',''),N=c.get('N',''),**{k:v for k,v in c.items() if k not in ('case_id','N')}) for c in checks])
    exe=read(control/'command.json')['argv'][0]
    commands=[f"& '{exe}' -B scripts/run_task.py --task Q1_2B_T006 --phase {phase}" for phase in (['controls','science'] if runs else ['controls'])]
    (OUT/'reproduction_commands.txt').write_text('\n'.join(commands)+'\n\nActual completed commands; reuse saved evidence. Scientific reruns are refused after exposure.\n',encoding='utf-8')
    peak=max((int(r['peak_memory_bytes']) for r in task_ends if r['peak_memory_bytes']),default=None)
    resource=dict(task_seconds=spent,project_seconds=total,task_remaining_seconds=45-spent,project_remaining_seconds=600-total,
        control_seconds=float(probe['elapsed_seconds']),science_seconds=float(ex.get('elapsed_seconds',0)),
        repairs=task['repair_cycles_consumed'],base_solves=m.get('solver_calls',0),matrix_samples=m.get('matrix_samples',0),
        shifted_solves=0,fits=0,svds=0,optimizations=0,workers=1,threads=2,peak_memory_bytes=peak,
        memory_target_bytes=2147483648,memory_cap_enforced=False,AI_usage='unavailable',baseline_project_bytes=old['total_bytes'],
        limits=cfg['limits'],storage_cap_authority='T006 explicitly sets 128 MiB whole-project cap; prior evidence retained.',
        final_storage_sidecar='workflow/outbox/Q1_2B_T006_return.validation.json')
    save(OUT/'resource_accounting.json',resource)
    errors_table=table(['case','R (relative L2)','threshold','absolute RMS','max absolute','label L2','label RMS','mean residual (complex)','absolute integrated residual'],[
        [r['case_id'],f"{r['error']['relative_l2']:.12g}",'< 0.01']+[r['error'][k] for k in ('absolute_rms','max_abs','label_l2','label_rms','mean_residual','absolute_integrated_residual')]
        for r in m.get('primary_records',[])])
    geometry_table=table(['case','gxx R','gxy R','Dx(gxy) R','Dy(gxx) R','min gap','mu margin'],[
        [b['case_id']]+[b['geometry_errors'].get(k,{}).get('relative_l2','NOT_RUN') for k in ('gxx','gxy','dgxy','dygxx')]
        +[b['spectrum']['min_gap'],b['spectrum']['min_mu_margin']] for b in m.get('blocks',[])])
    diagnostics_table=table(['case','source analytic R','source FD R','stored full OLS R','stored selected Ridge R'],[
        [d['case_id']]+[d[k]['relative_l2'] for k in ('analytic','numerical_FD','full_OLS','selected_Ridge')] for d in m.get('source_diagnostics',[])])
    result_phrase='Both frozen predictions pass the prescribed 1% criterion.' if flags['frozen_prediction_success'] else 'The primary criterion did not pass or could not be interpreted; see stop record.'
    report=f'''# Return - Q1_2B_T006, version 1.0

Status: **{status}**. numerical_quality={flags['numerical_quality']}; frozen_prediction_success={flags['frozen_prediction_success']}.
{result_phrase} H7/H8 status: **{exposure['status']}**. T006 awaits online scientific review.
Scoped Q1_2B stages 1-5 are accepted; no local promotion of stage 6.
State: 21 before -> 22 authorized -> 23 returned.
Ticket SHA-256: `{provenance['ticket_sha256']}`.
Plan SHA-256: `{provenance['plan_sha256']}`.
Selection SHA-256: `{cfg['selection_sha256']}`.
Reserved-manifest SHA-256: `{cfg['reserved_sha256']}`.
Executed-source digest: `{digest}` (component hashes in provenance.json).

## 1. What actually ran - MEASURED

One control probe and {len(runs)} shared science/test batch. Exactly
{m.get('solver_calls',0)} base eigensolves/model blocks, {m.get('matrix_samples',0):,} momentum samples,
zero shifted-q solves, zero fits/SVDs/optimization problems. Only H7/H8 at N256
were authorized. No H1-H6 or prior suites were rerun. The call audit intercepts
all eigensolves, checks case IDs and parameters, and rejects fitting decompositions.
{8 if tests_ok else 0} test methods and {passed}/{len(checks)} numerical checks passed.
Attempt IDs, timestamps and execution status appear in execution.json, the
control_probe folder and the append-only budget ledger. No dependency was installed.

## 2. Scientific result - MEASURED, with limited scope

{result_phrase} The equal-Hamiltonian aggregate relative L2 is
{m.get('primary_aggregate_relative_l2')}. These are two deterministic, previously
untouched Hamiltonians from the frozen manifest, evaluated without fitting.
This supports only the prescribed fixed-library, first-q two-band experiment;
it does not establish basis-independent uniqueness, population-wide generalization,
unrestricted tensor discovery, higher-order response or novel physics.

The primary original-unit coefficient vector was loaded verbatim from the
unchanged T005 selection, including its zeros. Exact values and binary float64
hashes are in FROZEN_COEFFICIENTS.json. No normalization was estimated, and no
intercept, source-coefficient substitution or coefficient snapping was applied.

## 3. Evidence table - full periodic N256 grid

{errors_table}
Every one of 65,536 points per case contributes to the relative L2, RMS and max
errors. Complex labels are retained. The signed complex mean and absolute
integrated residual use dkx*dky/(2*pi)^2, so the integral is the arithmetic mean.
No per-point relative errors or omitted near-zero points are used.

{geometry_table}
Geometry relative errors must be strictly below 0.0075. The unchanged near-zero
rule applies when analytical RMS <=1e-12: absolute RMS and max must both be
<=1e-10. The observed direct gap must be >=0.5 and the global mu margin positive.
Hermiticity, eigenpair, orthonormality, projector/completeness and direct-label
algebra checks use the accepted 1e-10 normalized-max criterion. Raw residuals,
normalizers, complex means and PASS/FAIL are retained in metrics.json/checks.csv.

Post-primary diagnostics (cannot change the primary decision):

{diagnostics_table}
The analytical design lower bounds, specified before any solve, were H7 gap
3.04/mu margin 1.16 and H8 gap 3.633/mu margin 1.4665. These are analytical
expectations, distinct from the observed values above.

## 4. Independent verification and chronology

The independent Kubo label uses the accepted numerical eigenvectors, matrix
currents and direct q derivative. Numerical features use centered differences
of projectors with the exact T005 12-column ordering and E0=1. Analytical
normalized-d geometry enters only after both primary predictions have been saved
and hashed. It does not replace labels or prediction features.

The final exposure event precedes the first matrix evaluation and marks BOTH
cases exposed forever. Each PRIMARY_H*.json is immutable and initially labelled
pending numerical QA. Both geometry checks precede interpretation of the 1%
criterion. PRIMARY_TEST_RESULT.json is saved/hashed before importing the source
comparison module or applying the exact stored secondary OLS/Ridge predictors.
The chronology tests and exposure_events.jsonl record this ordering. Primary
failure is a valid negative result, with no retuning or replacement cases.

Sufficient statistics contain G, v, t, imaginary-label energy, row counts,
column norms/means and label norms/means. Tests reconstruct primary and stored
baseline squared errors and complex means. Four deterministic witness points per
case include k, complex labels, all 12 columns, the selected three columns and
predictions. Full grid arrays exist only transiently in RAM; shape/dtype/hash
metadata are retained. No full N256 arrays were cached. These tests do not add
new grid convergence, shifted-q or gauge experiments.

## 5. Resource accounting - MEASURED

Control subprocess: {resource['control_seconds']:.9f} s. Science/test subprocess:
{resource['science_seconds']:.9f} s. Total T006: {spent:.9f}/45 s.
Retained project total: {total:.9f}/600 s. Repairs: {resource['repairs']}.
Per-command cap 30 s (the control intentionally hits its 1 s timeout); measured
overhead is charged. One CPU worker, numerical thread environment capped at 2
before NumPy import, Windows Job process limit and kill-on-close timeout enabled.
Peak measured worker memory: {peak} bytes. The 2 GiB memory target is advisory.
AI usage/cost is unavailable. Editing and packaging are not numerical subprocess time.

Baseline project: {old['total_bytes']:,} bytes. Authorized targets: 6 MiB ZIP,
8 MiB incremental, 128 MiB whole retained project. Final exact sizes and ZIP
SHA-256 are in the adjacent Q1_2B_T006_return.validation.json, verified after
sealing. All prior evidence was retained; no old artifact was removed.

## 6. Reproduction and changes

Actual completed commands from the project root:

```powershell
{chr(10).join(commands)}
```

Versions: {json.dumps(m.get('versions',{}))}. Deterministic grid and witnesses;
no randomness. Reuse this evidence; the runner refuses another science attempt
after FINAL_TEST_EXPOSURE_START. New files provide the T006 evaluator, tests,
configuration and administrative preparation/packaging. The only in-memory
adaptation to accepted scientific modules is their case authorization globals,
temporarily restricted to H7/H8 and restored in finally. All old scientific
files/formulas remain unchanged. {len(unchanged)} prior immutable files were
verified unchanged. This project was already untracked with no commits;
executed-source snapshots, exact hashes and changes.diff document the code.

## 7. Failure analysis and integrity

Stop reason: {m.get('stop_reason')}. Worker exception: {m.get('exception')}.
Required failures: {json.dumps(m.get('required_failures',[]))}.
Tests passed: {tests_ok}. Control status: {probe['status']}.
No post-exposure scientific correction or rerun occurred. During pre-exposure
administration, a console display used the Windows default codec and failed
after successful archive extraction; explicit UTF-8 reads resolved that display.
It did not run science or change frozen input bytes.

The accepted T005 return, selection and reserved manifest were hash-verified
before authorization was recorded. Prior acceptance is scoped to T005 H1-H6
feature identification. The old RESERVED_UNTOUCHED manifest remains immutable
as historical evidence; the T006 exposure record and live state supersede its
status for current use. Logs establish local chronology, not activity outside
this project. Passing local tests is not online scientific acceptance.

## 8. State and proposed next step

State version 23 is {status}. Retain the ZIP, frozen T005 selection, primary
records, sufficient statistics, witnesses, chronology, code and cumulative ledger.
Remaining T006 numerical allowance: {45-spent:.9f} s; project allowance:
{600-total:.9f} s. Balances authorize no additional work.
Proposed next step: online review of this final-test evidence and a decision
on how to report the bounded fixed-library recovery result. No further experiment
is proposed for execution here. No neural work, refitting, q^2 calculation,
new models, new grid or later ticket was implemented. Stop after this return.
'''
    (OUT/'report.md').write_text(report,encoding='utf-8')
    files={p.relative_to(OUT).as_posix():dict(bytes=p.stat().st_size,sha256=sha(p)) for p in sorted(OUT.rglob('*')) if p.is_file()}
    save(OUT/'MANIFEST.json',dict(task_id='Q1_2B_T006',files=files,manifest_excludes_itself=True))
    with zipfile.ZipFile(ARCHIVE,'x',compression=zipfile.ZIP_DEFLATED,compresslevel=6) as z:
        for p in sorted(OUT.rglob('*')):
            if p.is_file():z.write(p,'Q1_2B_T006/'+p.relative_to(OUT).as_posix())
    assert ARCHIVE.stat().st_size<=cfg['limits']['archive_bytes']
    with zipfile.ZipFile(ARCHIVE) as z:
        assert z.testzip() is None
        for rel,meta in files.items():
            data=z.read('Q1_2B_T006/'+rel)
            assert len(data)==meta['bytes'] and hashlib.sha256(data).hexdigest()==meta['sha256'],rel
        assert z.read('Q1_2B_T006/state_after.json')==(ROOT/'workflow/state.json').read_bytes()
        assert z.read('Q1_2B_T006/budget_ledger_after.csv')==ledger.read_bytes()
    assert not list((ROOT/'workflow/work').rglob('runner.lock'))
    for p in unchanged:assert sha(ROOT/p)==old['files'][p]['sha256'],p
    validation=dict(task_id='Q1_2B_T006',status=status,archive_sha256=sha(ARCHIVE),archive_bytes=ARCHIVE.stat().st_size,
        manifested_payloads=len(files),all_hashes_and_sizes_valid=True,crc_valid=True,live_state_ledger_match=True,
        old_ledger_prefix_preserved=True,unchanged_old_files=len(unchanged),runner_lock_absent=True,
        exposure_status=exposure['status'],tests_passed=8 if tests_ok else 0,checks_passed=passed,limits=cfg['limits'],**flags)
    sidecar=ARCHIVE.with_suffix('.validation.json');save(sidecar,validation)
    for _ in range(3):
        current=sizes();validation.update(final_project_bytes=sum(current.values()),incremental_task_bytes=sum(current.values())-old['total_bytes']);save(sidecar,validation)
    assert sum(sizes().values())==validation['final_project_bytes']
    assert validation['final_project_bytes']<=cfg['limits']['project_bytes'] and validation['incremental_task_bytes']<=cfg['limits']['incremental_bytes']
    print(json.dumps(validation,indent=2))

if __name__=='__main__':main()
