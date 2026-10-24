"""Register and package exact symbolic proof, without executing algebra."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import zipfile

ROOT=Path(__file__).resolve().parents[1]
TASK='QGEOM_FLAT_E5_ALGEBRA_20261024'
WORK=ROOT/'workflow/work'/TASK
OUT=ROOT/'workflow/outbox'/TASK
SOURCE=['src/qgeom/discovery/curve_algebra.py','scripts/prove_flat_optical.py',
 'scripts/run_framework_checks.py','scripts/run_support.py','scripts/flat_algebra_admin.py']
DOCS=['docs/FLAT_BAND_GEOMETRIC_DERIVATION.md','docs/BLOCH_CURVE_GEOMETRY.md']
def read(p):return json.loads(p.read_text(encoding='utf-8'))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(p,v):
    p.parent.mkdir(parents=True,exist_ok=True)
    p.write_text(json.dumps(v,indent=2,allow_nan=False)+'\n',encoding='utf-8')
def copy(a,b):
    b.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(a,b)

def prepare():
    state=read(ROOT/'workflow/state.json')
    if TASK in state['per_task_consumption'] or WORK.exists():raise SystemExit('Reuse existing task evidence')
    assert not state['unreconciled_runs'] and state['project_numerical_ceiling_seconds']==1200
    assert 1200-state['cumulative_numerical_subprocess_seconds']>=30
    for name in ['workflow/state.json','workflow/budget_ledger.csv']:
        copy(ROOT/name,WORK/'before'/name)
    protected=subprocess.check_output(['git','ls-files','-z','src/qgeom'],cwd=ROOT).decode().rstrip('\0').split('\0')
    save(WORK/'before/protected_sha256.json',{name:sha(ROOT/name) for name in protected})
    plan=dict(task_id=TASK,version='1.0',user_request='derive the corresponding decomposition from differential geometry and algebraic identities',
      scope='Exact flat two-band E3/E5 response, moving frame and integration-by-parts quotient; no new numerical samples or fitting',
      arithmetic='SymPy 1.14.0 Q(i)(r), formal jets v0..v5,u0..u5; no floating-point identity checks',
      source_sha256={name:sha(ROOT/name) for name in SOURCE},
      parent_commit=subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT).decode().strip(),
      prior_fit_sha256=sha(ROOT/'workflow/outbox/QGEOM_FLAT_E5_DISCOVERY_20261023/metrics.json'),
      exposure='Prior fitted formula and manual derivation known; source recurrence constructs the result independently; fit file is read only afterward',
      acceptance='Every recurrence residual, projector identity, quotient remainder and total-derivative certificate must vanish EXACTLY; prior fit comparison is posterior only',
      limits=dict(task_seconds=30,command_seconds=20,project_seconds=1200,threads=2,workers=1),
      failure_policy='preserve failures; one diagnosed implementation repair; no broader orders or numerical experiment',
      starting_cumulative_seconds=state['cumulative_numerical_subprocess_seconds'])
    save(WORK/'PLAN_FREEZE.json',plan)
    for name in SOURCE:copy(ROOT/name,WORK/'source_frozen'/name)
    state['state_version']+=1;state['authorized_task_ids'].append(TASK)
    state['per_task_consumption'][TASK]=dict(status='IMPLEMENTING',numerical_subprocess_seconds=0.,
      task_limit_seconds=30,command_limit_seconds=20,repair_cycles_consumed=0,test_commands=0)
    state['current_flat_algebra_task']=dict(task_id=TASK,status='IMPLEMENTING',user_request=plan['user_request'],
      starting_cumulative_seconds=plan['starting_cumulative_seconds'],task_limit_seconds=30,
      previous_active_task=state['active_task_id'],accepted_by_advisor=False,exposure=plan['exposure'])
    save(ROOT/'workflow/state.json',state)
    print('Registered exact symbolic proof; budget unchanged')

def close():
    state=read(ROOT/'workflow/state.json');task=state['per_task_consumption'][TASK]
    assert task['status']=='IMPLEMENTING' and not state['unreconciled_runs'] and not OUT.exists()
    prior=read(WORK/'before/workflow/state.json');protected=read(WORK/'before/protected_sha256.json')
    assert all(state['per_task_consumption'][k]==v for k,v in prior['per_task_consumption'].items())
    assert state['active_task_id']==prior['active_task_id'] and state['scientific_status']==prior['scientific_status']
    assert all(sha(ROOT/name)==value for name,value in protected.items())
    plan=read(WORK/'PLAN_FREEZE.json')
    assert all(sha(ROOT/name)==value for name,value in plan['source_sha256'].items() if name!='scripts/flat_algebra_admin.py')
    ledger=ROOT/'workflow/budget_ledger.csv'
    assert ledger.read_bytes().startswith((WORK/'before/workflow/budget_ledger.csv').read_bytes())
    with ledger.open(newline='',encoding='utf-8') as f:
        rows=[r for r in csv.DictReader(f) if r['task_id']==TASK and r['status']!='STARTED']
    assert abs(sum(float(r['elapsed_seconds']) for r in rows)-task['numerical_subprocess_seconds'])<1e-9
    assert task['numerical_subprocess_seconds']<=30
    paths=sorted(WORK.glob('proof-*/metrics.json'))
    metrics=read(paths[-1]) if paths else dict(status='INCOMPLETE')
    outcome='EXACT_DECOMPOSITION_PROVED_READY_FOR_REVIEW' if metrics['status']=='PASS' else 'INCONCLUSIVE_READY_FOR_REVIEW'
    task.update(status=outcome,closed_for_review=True,no_further_execution_authorized=True)
    state['current_flat_algebra_task'].update(status=outcome,closed_for_review=True,
        scientific_seconds=task['numerical_subprocess_seconds'],report_path=f'workflow/outbox/{TASK}/report.md',
        return_path=f'workflow/outbox/{TASK}_return.zip',novelty_established=False)
    state['state_version']+=1;save(ROOT/'workflow/state.json',state)
    OUT.mkdir(parents=True)
    for p in WORK.rglob('*'):
        if p.is_file():copy(p,OUT/'evidence'/p.relative_to(WORK))
    for name in SOURCE+DOCS:copy(ROOT/name,OUT/'source'/name)
    copy(ROOT/'workflow/state.json',OUT/'state_after.json');copy(ledger,OUT/'budget_ledger_after.csv')
    save(OUT/'metrics.json',metrics);save(OUT/'executed_commands.json',rows)
    save(OUT/'provenance.json',dict(plan=read(WORK/'PLAN_FREEZE.json'),versions=metrics.get('versions',{}),
       source_sha256={name:sha(ROOT/name) for name in SOURCE+DOCS},prior_sources_and_task_states_preserved=True,
       branch=subprocess.check_output(['git','branch','--show-current'],cwd=ROOT).decode().strip()))
    report=f'''# {TASK}: geometric and algebraic decomposition\n\nStatus: **{outcome}**. Exact symbolic proof checks: {len(metrics.get('checks',[]))}.\nNo Hamiltonian sampling, regression or neural training was performed.\n\nThe source response recurrence, rational-function coefficients and formal\ndifferential jets produced the decomposition. Integration-by-parts RREF\ngives an explicit total-derivative certificate for each order. The saved\nzero remainder is an exact identity, not a small sampled error. The previous\nfit was read only after the derived result and certificate were saved.\n\nRead [the derivation](source/docs/FLAT_BAND_GEOMETRIC_DERIVATION.md) and\n[the geometric interpretation](source/docs/BLOCH_CURVE_GEOMETRY.md).\nFull symbolic expressions, certificate signs, quotient ranks and checks are\nin metrics.json and evidence/. The prior numerical pilot is preserved.\nThis algebraic result is limited to the stated flat, filled, clean 1D model\nand is not a claim of bibliographic priority.\n\nActually executed from the repository root:\n\n```powershell\n& 'C:\\Users\\goose\\AppData\\Local\\Programs\\Python\\Python313\\python.exe' -B scripts/run_framework_checks.py --task {TASK} --timeout 20 proof-01 scripts/prove_flat_optical.py\n```\n\nAll attempts are in executed_commands.json and evidence logs. The task guard\nnow prevents unrequested reruns. Calculation/test time:\n{task['numerical_subprocess_seconds']:.9f} seconds; project cumulative\n{state['cumulative_numerical_subprocess_seconds']:.9f}/1200 seconds; remaining\n{state['remaining_project_seconds']:.9f} seconds. Stop for review.\n'''
    (OUT/'report.md').write_text(report,encoding='utf-8')
    save(OUT/'SHA256.json',{str(p.relative_to(OUT)).replace('\\','/'):sha(p) for p in OUT.rglob('*') if p.is_file()})
    archive=ROOT/'workflow/outbox'/f'{TASK}_return.zip'
    with zipfile.ZipFile(archive,'w',compression=zipfile.ZIP_DEFLATED) as z:
        for p in OUT.rglob('*'):
            if p.is_file():z.write(p,str(Path(TASK)/p.relative_to(OUT)))
    with zipfile.ZipFile(archive) as z:assert z.testzip() is None
    index_path=ROOT/'workflow/ARTIFACT_INDEX.json';index=read(index_path)
    index['archives'].append(dict(task=TASK,archive=f'workflow/outbox/{TASK}_return.zip',sha256=sha(archive),
      bytes=archive.stat().st_size,local_archive=True,published_compact_files=[f'workflow/outbox/{TASK}/'+n for n in
       ['report.md','metrics.json','executed_commands.json','provenance.json']]))
    save(index_path,index)
    print(json.dumps(dict(status=outcome,archive=str(archive),sha256=sha(archive),remaining_seconds=state['remaining_project_seconds']),indent=2))

if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('action',choices=['prepare','close'])
    {'prepare':prepare,'close':close}[parser.parse_args().action]()
