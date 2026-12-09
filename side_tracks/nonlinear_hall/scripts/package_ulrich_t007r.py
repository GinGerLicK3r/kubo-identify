"""Administrative I/O-only return packaging; never import numerical modules."""
import csv
import difflib
import gzip
import hashlib
import json
from pathlib import Path
import shutil
import sys
import zipfile
from datetime import datetime,timezone

ROOT=Path(__file__).resolve().parents[1]
TASK='ULRICH_NLHE_T007R_SOLVER_AUDIT'
WORK=ROOT/'workflow/work'/TASK
OUT=ROOT/'workflow/outbox'/TASK
ARCHIVE=OUT.with_name(TASK+'_return.zip')


def read(p):return json.loads(p.read_text(encoding='utf-8'))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(p,v):
    p.parent.mkdir(parents=True,exist_ok=True);p.write_text(json.dumps(v,indent=2,allow_nan=False)+'\n',encoding='utf-8')
def copy(a,b):
    b.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(a,b)


def verify():
    with zipfile.ZipFile(ARCHIVE) as z:
        bad=z.testzip();assert bad is None,bad
        manifest=json.loads(z.read('MANIFEST_SHA256.json'))
        for name,h in manifest.items():assert hashlib.sha256(z.read(name)).hexdigest()==h,name
        assert len(z.namelist())==len(manifest)+1
        assert json.loads(z.read('metrics.json'))['task_id']==TASK
        assert 'ULRICH_NLHE_T007R' in z.read('report.md').decode()
    protected=json.loads(gzip.decompress((WORK/'protected_t007.json.gz').read_bytes()))
    assert all(sha(ROOT/p)==h for p,h in protected.items())
    assert sha(ROOT/'workflow/outbox/ULRICH_NLHE_T007_return.zip')=='6cf58fb7ddba182897ce058b28da72de0929937ef54f2fca93f0731fe3f619a3'
    with (ROOT/'workflow/budget_ledger.csv').open(newline='',encoding='utf-8') as f:ledger=list(csv.DictReader(f))
    assert {r['command_id'] for r in ledger if r['status']=='STARTED'}<={r['command_id'] for r in ledger if r['status']!='STARTED'}
    before=read(WORK/'before/workflow/state.json');after=read(ROOT/'workflow/state.json')
    assert all(after['per_task_consumption'][k]==v for k,v in before['per_task_consumption'].items())
    for key in ('current_ulrich_symbolic_task','current_ulrich_spectral_table_task','current_ulrich_response_span_task','current_ulrich_identifiability_task','current_ulrich_bz_task'):
        if key in before:assert after[key]==before[key],key
    assert (ROOT/'workflow/budget_ledger.csv').read_bytes().startswith((WORK/'before/workflow/budget_ledger.csv').read_bytes())
    roots=[WORK,OUT,ROOT/'workflow/inbox/ULRICH_NLHE_T007R_SOLVER_AUDIT_HANDOFF']
    retained=sum(p.stat().st_size for root in roots for p in root.rglob('*') if p.is_file())+ARCHIVE.stat().st_size
    added=['src/qgeom/discovery/stabilized_rational.py','src/qgeom/benchmarks/ulrich_nlhe/solver_audit_run.py','tests/test_stabilized_rational.py','docs/ULRICH_NLHE_SOLVER_AUDIT.md','scripts/package_ulrich_t007r.py','configs/'+TASK+'.json']
    retained+=sum((ROOT/p).stat().st_size for p in added)
    assert ARCHIVE.stat().st_size<=10*1024**2
    assert retained<=25*1024**2
    result=dict(task_id=TASK,archive=str(ARCHIVE),archive_sha256=sha(ARCHIVE),archive_bytes=ARCHIVE.stat().st_size,
                files=len(manifest)+1,incremental_retained_bytes=retained,protected_t007_files_verified=len(protected),
                prior_task_state_unchanged=True,ledger_prefix_preserved=True,unmatched_started_events=0,passed=True)
    save(ARCHIVE.with_suffix('.validation.json'),result);print(json.dumps(result,indent=2))


def package():
    if OUT.exists() or ARCHIVE.exists():raise RuntimeError('Reuse existing return; never overwrite it')
    controls=read(WORK/'controls.json');assert not controls['passed']
    assert not list((WORK/'real').glob('*')) if (WORK/'real').exists() else True
    protected=json.loads(gzip.decompress((WORK/'protected_t007.json.gz').read_bytes()))
    assert all(sha(ROOT/p)==h for p,h in protected.items())
    with (ROOT/'workflow/budget_ledger.csv').open(newline='',encoding='utf-8') as f:ledger=list(csv.DictReader(f))
    task_rows=[x for x in ledger if x['task_id']==TASK and x['status']!='STARTED'];assert len(task_rows)==1
    elapsed=sum(float(x['elapsed_seconds']) for x in task_rows)
    state=read(ROOT/'workflow/state.json');before=read(WORK/'before/workflow/state.json')
    assert state['cumulative_numerical_subprocess_seconds']==before['cumulative_numerical_subprocess_seconds']+elapsed
    status='NUMERICAL_IMPLEMENTATION_INCONCLUSIVE';utc=datetime.now(timezone.utc).isoformat()
    failure=next(x for x in controls['controls'] if x['backend']=='B' and not x['passed'])
    deviation=dict(task_id=TASK,kind='control_batch_continued_after_required_control_failure',
                   trigger='B S2 recurrence reconstruction 4.146605218086191e-10 exceeded frozen 1e-10',
                   subsequent_work='B S3 synthetic control executed in the same predeclared batch',
                   subsequent_fit_seconds=next(x['elapsed_seconds'] for x in controls['controls'] if x['backend']=='B' and x['control']=='S3'),
                   physical_fits_after_failure=0,budget_fully_accounted=True,settings_changed=False,
                   repair='Immediate break after first failed B control, added after execution; not rerun because failure closes task and six-fit cap is consumed',
                   new_scientific_runs_after_failure=0,repair_cycles_consumed=1,scientific_failure_not_repaired=True)
    save(WORK/'PROTOCOL_DEVIATION.json',deviation)
    adapter='src/qgeom/benchmarks/ulrich_nlhe/solver_audit_run.py'
    repair=dict(task_id=TASK,utc=utc,reason='Fail-fast orchestration guard only',
                executed_source_sha256=sha(WORK/'executed_source'/adapter),current_source_sha256=sha(ROOT/adapter),
                numerical_source_changed=False,numerical_thresholds_changed=False,post_repair_tests_run=0,
                verification='Static diff reviewed; runtime behavior of this guard remains untested',
                original_results_preserved=True,original_source_freeze_sha256=sha(WORK/'SOURCE_FREEZE.json'))
    save(WORK/'REPAIR_01_RECORD.json',repair)
    steps=0
    for p in (WORK/'synthetic').glob('*.json'):
        steps+=sum('singular_values' in h for h in read(p)['solver'])
    steps+=sum('singular_values' in h for h in failure['solver'])
    metrics=dict(task_id=TASK,ticket_alias='ULRICH_NLHE_T007R',version='1.0',status=status,
                 synthetic_fits_attempted=controls['synthetic_fits'],synthetic_fit_cap=6,
                 synthetic_controls_passed=sum(x['passed'] for x in controls['controls']),
                 synthetic_controls_failed=sum(not x['passed'] for x in controls['controls']),
                 linear_solves=steps,basis_rejections_before_solve=1,physical_fits=0,shortlisted_pairs=24,
                 cached_baseline_fits_reused=24,cached_baseline_fits_rerun=0,maximum_steps_per_fit=20,
                 input_rows_train=96,input_rows_exposed_development=32,reserved_rows_accessed=0,
                 reserved_predictions=0,new_raw_evaluations=0,new_geometry_evaluations=0,new_tomography_solves=0,
                 constant_recognition_attempts=0,assembled_responses=0,formula_promotions=0,
                 basis_fixture_degrees=[x['degree'] for x in controls['basis']],basis_fixture_all_passed=True,
                 prior_repair_assertions_reused=3,prior_timeout_preserved=True,
                 repair_cycles_consumed=1,repair_scope='fail-fast orchestration only; untested after edit',
                 protocol_deviations=1,failed_commands=sum(x['status']!='PASSED' for x in task_rows),
                 scientific_test_control_seconds=elapsed,task_limit_seconds=30,task_remaining_seconds=30-elapsed,
                 project_cumulative_seconds=state['cumulative_numerical_subprocess_seconds'],project_limit_seconds=900,
                 project_remaining_seconds=900-state['cumulative_numerical_subprocess_seconds'],
                 no_more_calculation_authorized=True,next_task_authorized=False,push_performed=False,
                 decisive_error=failure['solver'][0],protected_t007_files=len(protected))
    save(WORK/'metrics.json',metrics)
    state['state_version']+=1;state['scientific_status']=status
    state['latest_return_path']=str((OUT/'report.md').relative_to(ROOT)).replace('\\','/')
    state['proposed_next_task_id']=None
    state['per_task_consumption'][TASK].update(status=status,numerical_subprocess_seconds=elapsed,remaining_seconds=30-elapsed,
        repair_cycles_consumed=1,repair_cycles_remaining=0,stopped_for_review=True,synthetic_fits=6,physical_fits=0,
        failed_commands=1,return_path=state['latest_return_path'])
    state['current_ulrich_solver_audit_task'].update(status=status,completed_utc=utc,scientific_seconds=elapsed,
        summary=metrics,return_path=state['latest_return_path'],packet_path=str(ARCHIVE.relative_to(ROOT)).replace('\\','/'))
    save(ROOT/'workflow/state.json',state)
    agents=ROOT/'AGENTS.md';text=agents.read_text(encoding='utf-8')
    prefix='T007R is closed as NUMERICAL_IMPLEMENTATION_INCONCLUSIVE: S2 recurrence reconstruction failed (4.146605218086191e-10 > 1e-10); zero real-table fits ran. Six synthetic attempts consumed 6.681132300000172 seconds. Preserve the extra S3 continuation and untested fail-fast repair in the return. No remaining allowance is available for automatic continuation.\n\n'
    text=text.replace('## Subsequently authorized ULRICH_NLHE_T007R solver audit\n\n','## Subsequently authorized ULRICH_NLHE_T007R solver audit\n\n'+prefix,1)
    agents.write_text(text,encoding='utf-8')
    p=ROOT/'README.md';text=p.read_text(encoding='utf-8')
    text+='\nThe [T007R solver audit](docs/ULRICH_NLHE_SOLVER_AUDIT.md) stopped at a failed\nsynthetic recurrence check before any physical-table comparison. Its outcome is\n`NUMERICAL_IMPLEMENTATION_INCONCLUSIVE`; all earlier T007 evidence is preserved.\n'
    p.write_text(text,encoding='utf-8')
    OUT.mkdir(parents=True)
    for p in WORK.rglob('*'):
        if p.is_file():copy(p,OUT/p.relative_to(WORK))
    changed=['src/qgeom/discovery/rational_reconstruction.py','src/qgeom/discovery/stabilized_rational.py',adapter,
             'tests/test_stabilized_rational.py','scripts/run_framework_checks.py','scripts/package_ulrich_t007r.py',
             'configs/'+TASK+'.json','docs/ULRICH_NLHE_SOLVER_AUDIT.md']
    for name in changed:copy(ROOT/name,OUT/'current_source'/name)
    # Small dependency closure for inspecting/reproducing the supplied source, not the historical repository.
    support=['scripts/run_support.py','src/qgeom/__init__.py','src/qgeom/discovery/__init__.py',
             'src/qgeom/discovery/expression_trees.py','src/qgeom/validation/__init__.py','src/qgeom/validation/provenance.py']
    for name in support:
        if (ROOT/name).exists():copy(ROOT/name,OUT/'source_support'/name)
    for name in ['AGENTS.md','README.md','workflow/state.json','workflow/budget_ledger.csv']:
        copy(ROOT/name,OUT/'live'/name)
    inbox=ROOT/'workflow/inbox/ULRICH_NLHE_T007R_SOLVER_AUDIT_HANDOFF'
    for p in inbox.rglob('*'):
        if p.is_file():copy(p,OUT/'handoff'/p.relative_to(inbox))
    old=ROOT/'workflow/outbox/ULRICH_NLHE_T007'
    for name in ['exposed_table.npz','domain_probes.npz','PLAN.json','PROTOCOL_DEVIATION.json','EXECUTION_FAILURE_REVIEW.json','REPAIR_01_FREEZE.json','report.md',
                 'execution/symbolic-guard-repair-01/test_output.txt','execution/symbolic-guard-repair-01/repair_test_result.json','execution/symbolic-guard-repair-01/result.json']:
        copy(old/name,OUT/'T007_reference'/name)
    shortlist=read(WORK/'SHORTLIST_FREEZE.json')['payload']['pairs'];comparison=[]
    for x in shortlist:
        for backend in ('A','B'):
            comparison.append(dict(channel=x['channel'],p=x['p'],q=x['q'],backend=backend,
                baseline_train_relative_l2=x['cached_train_metrics']['relative_l2'],
                baseline_development_relative_l2=x['cached_development_metrics']['relative_l2'],
                new_fit_status='NOT_RUN_SYNTHETIC_GATE_FAILED',baseline_sha256=x['baseline_sha256']))
    save(OUT/'baseline_comparison.json',comparison)
    with (OUT/'baseline_comparison.csv').open('w',newline='',encoding='utf-8') as f:
        writer=csv.DictWriter(f,fieldnames=list(comparison[0]));writer.writeheader();writer.writerows(comparison)
    diff=[]
    for name in changed:
        previous=WORK/'before'/name
        a=previous.read_text(encoding='utf-8').splitlines(True) if previous.exists() else []
        diff.extend(difflib.unified_diff(a,(ROOT/name).read_text(encoding='utf-8').splitlines(True),fromfile='a/'+name if previous.exists() else '/dev/null',tofile='b/'+name))
    (OUT/'scientific_code_and_runner.diff').write_text(''.join(diff),encoding='utf-8')
    original=(WORK/'executed_source'/adapter).read_text(encoding='utf-8').splitlines(True)
    (OUT/'fail_fast_repair.diff').write_text(''.join(difflib.unified_diff(original,(ROOT/adapter).read_text(encoding='utf-8').splitlines(True),fromfile='executed/'+adapter,tofile='current/'+adapter)),encoding='utf-8')
    command='C:/Users/goose/AppData/Local/Programs/Python/Python313/python.exe -B scripts/run_framework_checks.py --task ULRICH_NLHE_T007R_SOLVER_AUDIT --timeout 12 controls-01 -m qgeom.benchmarks.ulrich_nlhe.solver_audit_run controls'
    commands=dict(cwd=str(ROOT),actually_executed_accounted_command=command,terminal_status=task_rows[0]['status'],
                  exit_code=1,command_record='controls-01/command.json',saved_stdout_stderr='controls-01/test_output.txt',
                  executed_source='executed_source/',current_guard_repair_not_executed=True,
                  scientific_reexecution='Closed task; requires separate authorization and fresh accounted work location. Do not overwrite or rerun this task.',
                  read_only_packet_verification_command='C:/Users/goose/AppData/Local/Programs/Python/Python313/python.exe -B scripts/package_ulrich_t007r.py --verify')
    save(OUT/'reproduction_commands.json',commands)
    table='\n'.join('| '+r['backend']+' | '+r['control']+' | '+(f"{r['development_metrics']['relative_l2']:.6g}" if 'development_metrics' in r else 'not evaluated')+' | '+('PASS' if r['passed'] else 'FAIL: recurrence invariant')+' |' for r in controls['controls'])
    report=f'''# ULRICH_NLHE_T007R — solver audit return

Task: `{TASK}`, ticket version 1.0. Outcome: **{status}**.

The weighted orthogonal backend failed the prescribed S2 synthetic control before its
first homogeneous solve: recurrence reconstruction relative error was
**4.146605218086191e-10**, exceeding the frozen **1e-10** safeguard.
Orthogonality remained 3.726922740976461e-16. No S2 stabilized prediction,
DEVELOPMENT score, or pole screen exists. No physical-table shortlist fit ran.
This does not establish a degree-capacity limit or an error in the physical coefficients.

## What changed and what was checked

The existing monomial solver gained opt-in best-TRAIN-iterate retention and audit
diagnostics while keeping its defaults. A generic weighted Arnoldi / stabilized SK
backend stores parent multi-indices and both reorthogonalization contributions, uses
recurrence evaluation at new points, and reports homogeneous null-space diagnostics.
A separate adapter freezes TRAIN-only selection, rejects reserved IDs before file I/O,
and applies the unchanged coefficient and pole gates. The numerical method and source
mapping are in `current_source/docs/ULRICH_NLHE_SOLVER_AUDIT.md`.
The allowed reference was [Hokanson, arXiv:2009.10803v1](https://arxiv.org/pdf/2009.10803v1),
sections 1–2. No physics-answer lookup was performed.

All two- and eight-degree full-rank basis fixture checks passed. The largest recorded
fixture error was 1.0844412432283101e-14 (monomial-span projection); distinct-coordinate
evaluation also passed. Five returned models passed JSON roundtrip, arbitrary-name
and TRAIN-only affine checks. Stabilized model invalid-domain rejection passed.
The adapter rejected four reserved/invalid-ID requests before loading values.
Three prior repair assertions were reused from saved evidence. Their old process
timeout remains preserved; it was not rerun. The recognition function's AST and
eligibility caller were unchanged. No constant recognition was invoked.

| Backend | Synthetic control | Distinct-point relative L2 | Result |
|---|---|---:|---|
{table}

These are implementation controls using the fixed TRAIN/DEVELOPMENT coordinate
locations, not physical targets. A is the longer monomial iteration; B is the
stabilized basis. The three A controls and B S1/S3 each completed 20 steps.
B S2 failed before its first solve: 100 linear solves total, six attempted controls,
five saved selected models. Full histories, singular spectra, true/cross-multiplied
residuals, denominator sensitivity and numerical pole screens accompany the models.
The coefficient pointwise gates remain separately reported; synthetic passage uses
the required distinct-point relative-L2 gate and finite pole screen.

## Failure and one orchestration repair

The original control loop continued to B S3 after B S2 failed. This violated the
instruction to stop using allowance after a decisive blocker. B S3 took
{deviation['subsequent_fit_seconds']:.12g} seconds inside the fully accounted command.
It is retained as post-failure evidence, not justification to continue. There were
no subsequent scientific commands and no physical fits. `PROTOCOL_DEVIATION.json`
preserves the chronology and actual error.

One diagnosed repair added an immediate break after a failed B control. It changes
no solver or numerical threshold. This guard was reviewed as a source diff but was
**not runtime-tested**: the decisive failure closes the task, and all six allowed
synthetic fits were consumed. `executed_source/` is the exact source that produced
the saved results; `current_source/` includes that untested fail-fast guard. The
original source freeze remains unchanged and `REPAIR_01_RECORD.json` links both.

## Scope, budget and existing evidence

The original archive and exposed-table hashes matched the handoff. No earlier T007R
attempt existed. The 24 fixed pairs were selected solely by saved true TRAIN relative
L2, parameter count, p+q, p, q, excluding the original rank rejections and numerical
zero channels. `SHORTLIST_FREEZE.json` records the selection; cached baseline models
are included. `baseline_comparison.csv` explicitly marks all 48 comparator slots
**NOT_RUN_SYNTHETIC_GATE_FAILED**. Their DEVELOPMENT scores never selected a degree.
The three original numerical-zero classifications are unchanged.

Scientific/test/control subprocess usage: **{elapsed:.12f} / 30 seconds**.
The one command failed with exit code 1, without timeout, within its 12-second request
and the 15-second command cap. Peak recorded worker RSS: {task_rows[0]['peak_memory_bytes']} bytes.
Project cumulative usage: **{metrics['project_cumulative_seconds']:.12f} / 900 seconds**;
remaining {metrics['project_remaining_seconds']:.12f} seconds. All failure time is charged.
The unused task allowance is not permission to continue. The ledger was appended,
never reset. Administrative hashing, copying and report generation did no new
scientific calculation. Two numerical threads and one CPU worker were used.

No Kubo/geometry/tomography generation, combined-128 refit, new zero classification,
reserved target/feature/prediction access, full response assembly, constant recognition,
neural training, installation, agent, commit or push occurred. The 907 protected T007
files and original archive were verified unchanged, including rejected models,
the original recognition deviation and repair-timeout record. Earlier task state
entries and statuses were preserved.

## Reproduction and review

Actually executed from `{ROOT}`:

```powershell
{command}
```

The saved exit status, stdout/stderr, command environment, Python/NumPy/SciPy versions
and configuration are in `controls-01/`. This is an execution record, not an instruction
to bypass the now-closed task. Repeating it in this live repository is deliberately
blocked. Code, frozen inputs, cached models and diffs allow review of the execution.
`reproduction_commands.json` also gives the read-only archive verification command.
No claim of same-degree physical recovery, a global optimum, or an analytical identity
is made. Return for online review; no next scientific task is authorized.
'''
    (OUT/'report.md').write_text(report,encoding='utf-8')
    hashes={str(p.relative_to(OUT)).replace('\\','/'):sha(p) for p in OUT.rglob('*') if p.is_file()}
    save(OUT/'MANIFEST_SHA256.json',hashes)
    with zipfile.ZipFile(ARCHIVE,'x',compression=zipfile.ZIP_DEFLATED,compresslevel=9) as z:
        for p in sorted(OUT.rglob('*')):
            if p.is_file():z.write(p,str(p.relative_to(OUT)))
    verify()


if __name__=='__main__':
    verify() if '--verify' in sys.argv else package()
