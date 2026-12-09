"""Standard-library-only prospective plan and packet; never runs physics."""
import argparse
import csv
import hashlib
import importlib.metadata
import json
from pathlib import Path
import shutil
import subprocess
import zipfile

ROOT=Path(__file__).resolve().parents[1]
TASK='QGEOM_FLAT_E5_DISCOVERY_20261023'
WORK=ROOT/'workflow/work'/TASK
OUT=ROOT/'workflow/outbox'/TASK
SOURCE=['src/qgeom/benchmarks/flat_optical_geometry.py','src/qgeom/observables/harmonic_current.py',
 'src/qgeom/observables/liouville.py','src/qgeom/geometry/projector_jets.py','src/qgeom/core/bands.py','src/qgeom/validation/harmonic_floquet.py',
 'scripts/check_flat_optical.py','scripts/run_flat_optical.py','scripts/flat_optical_admin.py',
 'scripts/run_framework_checks.py','scripts/run_support.py','tests/test_flat_optical.py',
 'docs/FLAT_BAND_HARMONIC_DISCOVERY.md','docs/HIGH_ORDER_OPTICAL_CURRENT.md','pyproject.toml']
def read(p):return json.loads(p.read_text(encoding='utf-8'))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(p,v):
    p.parent.mkdir(parents=True,exist_ok=True)
    p.write_text(json.dumps(v,indent=2,allow_nan=False)+'\n',encoding='utf-8')
def copy(a,b):
    b.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(a,b)

def prepare():
    state=read(ROOT/'workflow/state.json')
    if TASK in state['per_task_consumption'] or WORK.exists():
        raise SystemExit('Existing attempt: inspect and reuse results')
    if state['unreconciled_runs'] or state['project_numerical_ceiling_seconds']!=1200:
        raise SystemExit('Reconcile accounting first')
    remaining=1200-state['cumulative_numerical_subprocess_seconds']
    if remaining<50:raise SystemExit('Frozen 50-second task does not fit remaining cap')
    raw=[
      ('T1',.9,1,[.12,.03],[.05],[.1],[0,.04]),
      ('T2',1.3,2,[],[.18,.05],[.03,-.06],[]),
      ('T3',.65,0,[.25,.08],[],[],[.7,.2]),
      ('T4',1.7,-1,[],[.08,-.12],[.24,.09],[.14,0,.04]),
      ('T5',1.1,3,[.07,.05,.04],[],[],[.1,.06]),
      ('T6',.4,1,[.2],[0,.1],[],[.3,0,.06]),
      ('T7',1.45,2,[.1,0,.04],[.05,-.09],[.03,.08],[.14]),
      ('T8',.8,-2,[.12,.05],[-.06,.04,.03],[.09,-.1],[.07,.04]),
      ('V1',1.2,1,[.18,-.06],[.09],[.15],[.08,-.09]),
      ('V2',.7,2,[.07],[.13,.06],[.07,.04],[.04,-.05,.03]),
      ('H1',1.0,-1,[.13,-.08,.10],[.06,.03],[.09,-.07],[.10,.05,.04]),
      ('H2',1.6,2,[.07,.12],[-.10,.05,.07],[.14,.06,-.03],[.08,-.11])]
    models=[]
    for name,theta,winding,tc,ts,pc,ps in raw:
        split='train' if name[0]=='T' else 'validation' if name[0]=='V' else 'test'
        models.append(dict(id=name,split=split,theta0=theta,phi0=.17,winding=winding,
          theta_cos=tc,theta_sin=ts,phi_cos=pc,phi_sin=ps,
          gap=1. if split=='train' else 1.3 if split=='validation' else .8 if name=='H1' else 1.7))
    config=dict(task_id=TASK,version='1.0',models=models,
      ratios=dict(train=[.10,.13,.16],validation=[.115,.15],test=[.105,.145,.175]),
      grids=[64,128],refinement_models=['H1','H2'],
      floquet=dict(k=.37,ratio=.145,amplitudes=[.04,.03,.02],cutoff=9,time_samples=192,refined_cutoff=11,refined_time_samples=256),
      limits=dict(task_seconds=50,command_seconds=25,project_seconds=1200,threads=2,workers=1),
      gates=dict(response=1e-6,grid=1e-7,condition=1e9,equation=1e-10,purity=1e-9,trace=1e-9,
        floquet=3e-3,rational_distance=1e-3),
      dictionary=dict(E3_even=['mean(g^2)','mean(Q)'],E5_even=['mean(g^3)','mean(g Q)','mean(gprime^2)','mean(R)'],
        E5_odd=['mean(ImTr(P1 P2 P3))'],spectral_even='r^(2p+1)/product(1-j^2 r^2); p=0..(n-1)/2',
        spectral_odd='r^(2p)/product(1-j^2 r^2), j=1..5,p=0..2; constant numerator is a distractor'),
      fitting='column-RMS scaled least squares, rcond=1e-12, train only; fixed rationalization max denominator16, validated before heldout',
      selection='two frozen arms: full geometry and ablation omitting Q(E3) or gprime^2(E5); no adaptive support search',
      exposure='Helix-only analytic coefficients derived/read before run, not in driver or labels; construction-informed not blind discovery',
      scope='1D clean filled two-band flat spectrum; co-located orbital embedding; H(k+A),J=-Hprime,E+=i omega a; BZ dk/(2pi)',
      novelty='Candidate compact specialization of known all-order optical theory; limited literature screen is not priority proof',
      failure_policy='Preserve failed gates; no setting changes. One diagnosed implementation repair allowed within original limits.')
    for name in ['workflow/state.json','workflow/budget_ledger.csv','AGENTS.md']:
        copy(ROOT/name,WORK/'before'/name)
    tracked=subprocess.check_output(['git','ls-files','-z','src/qgeom'],cwd=ROOT).decode().rstrip('\0').split('\0')
    save(WORK/'before/protected_sha256.json',{name:sha(ROOT/name) for name in tracked})
    save(ROOT/'configs'/f'{TASK}.json',config)
    for name in SOURCE:copy(ROOT/name,WORK/'source_frozen'/name)
    save(WORK/'PLAN_FREEZE.json',dict(task_id=TASK,base_state_version=state['state_version'],
      parent_commit=subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT).decode().strip(),
      config_sha256=sha(ROOT/'configs'/f'{TASK}.json'),source_sha256={name:sha(ROOT/name) for name in SOURCE},
      starting_cumulative_seconds=state['cumulative_numerical_subprocess_seconds'],
      calculation_started=False,existing_attempt_found=False,
      reused='E3/E5 response engine calibration; no old response dataset recalculated',
      exposure=config['exposure']))
    state['state_version']+=1;state['authorized_task_ids'].append(TASK)
    state['per_task_consumption'][TASK]=dict(status='IMPLEMENTING',numerical_subprocess_seconds=0.,
      task_limit_seconds=50,command_limit_seconds=25,repair_cycles_consumed=0,test_commands=0)
    state['current_flat_optical_task']=dict(task_id=TASK,status='IMPLEMENTING',
      user_request='find some interesting work, not calculated, and in our framework, then do it',
      task_limit_seconds=50,command_limit_seconds=25,config_sha256=sha(ROOT/'configs'/f'{TASK}.json'),
      starting_cumulative_seconds=state['cumulative_numerical_subprocess_seconds'],
      previous_active_task=state['active_task_id'],accepted_by_advisor=False,novelty_established=False)
    save(ROOT/'workflow/state.json',state)
    print('Frozen and registered',TASK,'; project seconds remaining:',remaining)

def close():
    state=read(ROOT/'workflow/state.json');task=state['per_task_consumption'][TASK]
    if task['status']!='IMPLEMENTING' or state['unreconciled_runs'] or OUT.exists():
        raise SystemExit('Closed/unreconciled task or existing packet: inspect first')
    prior=read(WORK/'before/workflow/state.json')
    assert all(state['per_task_consumption'][k]==v for k,v in prior['per_task_consumption'].items())
    assert state['active_task_id']==prior['active_task_id'] and state['scientific_status']==prior['scientific_status']
    protected=read(WORK/'before/protected_sha256.json')
    assert all(sha(ROOT/k)==v for k,v in protected.items())
    freeze=read(WORK/'PLAN_FREEZE.json')
    scientific_names=[name for name in freeze['source_sha256'] if name.endswith('.py') and name!='scripts/flat_optical_admin.py']
    assert all(sha(ROOT/name)==freeze['source_sha256'][name] for name in scientific_names)
    assert sha(ROOT/'configs'/f'{TASK}.json')==freeze['config_sha256']
    ledger=ROOT/'workflow/budget_ledger.csv'
    assert ledger.read_bytes().startswith((WORK/'before/workflow/budget_ledger.csv').read_bytes())
    with ledger.open(newline='',encoding='utf-8') as f:
        rows=[r for r in csv.DictReader(f) if r['task_id']==TASK and r['status']!='STARTED']
    used=sum(float(r['elapsed_seconds']) for r in rows)
    assert abs(used-task['numerical_subprocess_seconds'])<1e-9 and used<=50
    metrics_paths=sorted(WORK.glob('pilot-*/metrics.json'))
    metrics=read(metrics_paths[-1]) if metrics_paths else dict(status='INCOMPLETE',checks=[],fits={})
    tests_paths=sorted(WORK.glob('tests-*/metrics.json'))
    tests=read(tests_paths[-1]) if tests_paths else dict(passed=False)
    passed=metrics['status']=='PASS' and tests['passed']
    outcome='CANDIDATE_FORMULA_PASS_READY_FOR_REVIEW' if passed else 'INCONCLUSIVE_READY_FOR_REVIEW'
    task.update(status=outcome,closed_for_review=True,no_further_execution_authorized=True)
    state['current_flat_optical_task'].update(status=outcome,closed_for_review=True,scientific_seconds=used,
      report_path=f'workflow/outbox/{TASK}/report.md',return_path=f'workflow/outbox/{TASK}_return.zip',
      heldout_models_now_exposed=['H1','H2'],novelty_established=False)
    state['state_version']+=1;save(ROOT/'workflow/state.json',state)
    OUT.mkdir(parents=True)
    for p in WORK.rglob('*'):
        if p.is_file():copy(p,OUT/'evidence'/p.relative_to(WORK))
    for name in SOURCE:copy(ROOT/name,OUT/'source'/name)
    copy(ROOT/'configs'/f'{TASK}.json',OUT/'config.json')
    copy(ROOT/'workflow/state.json',OUT/'state_after.json');copy(ledger,OUT/'budget_ledger_after.csv')
    save(OUT/'metrics.json',metrics);save(OUT/'tests.json',tests);save(OUT/'executed_commands.json',rows)
    save(OUT/'provenance.json',dict(base_commit=read(WORK/'PLAN_FREEZE.json')['parent_commit'],
      branch=subprocess.check_output(['git','branch','--show-current'],cwd=ROOT).decode().strip(),
      source_sha256={name:sha(ROOT/name) for name in SOURCE},config_sha256=sha(OUT/'config.json'),
      versions=dict(metrics.get('versions',{}),matplotlib=importlib.metadata.version('matplotlib')),
      frozen_scientific_sources_unchanged=True,old_sources_and_task_statuses_preserved=True,
      protected_source_count=len(protected),ledger_prefix_preserved=True))
    (OUT/'source/existing_file_changes.diff').write_bytes(subprocess.check_output(
      ['git','diff','--','scripts/run_framework_checks.py','AGENTS.md'],cwd=ROOT))
    report=(ROOT/'docs/FLAT_BAND_HARMONIC_DISCOVERY.md').read_text(encoding='utf-8')
    report=report.replace('(HIGH_ORDER_OPTICAL_CURRENT.md)','(source/docs/HIGH_ORDER_OPTICAL_CURRENT.md)')
    report=report.replace('(../src/','(source/src/').replace('(../scripts/','(source/scripts/').replace('(../tests/','(source/tests/')
    report=report.replace('../workflow/work/'+TASK+'/', 'evidence/')
    report+=f'''\n\n## Executed pilot: {TASK}\n\nStatus: **{outcome}**. Focused tests: {json.dumps(tests)}.\n\nFit and held-out diagnostics:\n\n```json\n{json.dumps(metrics.get('fits',{}),indent=2)}\n```\n\nFailed checks (retained without threshold changes):\n\n```json\n{json.dumps(metrics.get('failed_checks',[]),indent=2)}\n```\n\nThe model manifest, raw complex responses, numerical projector geometry,\npre-heldout coefficient freeze, finite-field Floquet records, all checks and\nlogs are under evidence/. Actual source and source hashes are included.\nHeld-out H1/H2 and their frequencies are now exposed; do not call them fresh again.\n\n## Reproduction and accounting\n\nThese parent commands were actually executed from the canonical repository:\n\n```powershell\n& 'C:\\Users\\goose\\AppData\\Local\\Programs\\Python\\Python313\\python.exe' -B scripts/run_framework_checks.py --task {TASK} --timeout 10 tests-01 scripts/check_flat_optical.py\n& 'C:\\Users\\goose\\AppData\\Local\\Programs\\Python\\Python313\\python.exe' -B scripts/run_framework_checks.py --task {TASK} --timeout 25 pilot-01 scripts/run_flat_optical.py\n```\n\nEvery child command and attempt is recorded in executed_commands.json and\ncommand.json/test_output.txt/result.json. Failed attempts, if any, remain\nin the packet. The closed-task guard prevents accidental repeat computation.\n\nNew scientific/test time: {used:.9f} seconds. Project cumulative:\n{state['cumulative_numerical_subprocess_seconds']:.9f}/1200 seconds;\nremaining {state['remaining_project_seconds']:.9f} seconds. No budget reset.\nAll prior source and task states and the prior ledger prefix were preserved.\n\nThis finite pilot supports or rejects the frozen candidate span within this\nmodel class; it is not an analytic universal proof or a priority certification.\nStop for review. No new task, expanded calculation, or GitHub push followed.\n'''
    (OUT/'report.md').write_text(report,encoding='utf-8')
    save(OUT/'SHA256.json',{str(p.relative_to(OUT)).replace('\\','/'):sha(p) for p in OUT.rglob('*') if p.is_file()})
    archive=ROOT/'workflow/outbox'/f'{TASK}_return.zip'
    with zipfile.ZipFile(archive,'w',compression=zipfile.ZIP_DEFLATED) as z:
        for p in OUT.rglob('*'):
            if p.is_file():z.write(p,str(Path(TASK)/p.relative_to(OUT)))
    with zipfile.ZipFile(archive) as z:assert z.testzip() is None
    index_path=ROOT/'workflow/ARTIFACT_INDEX.json';index=read(index_path)
    index['archives'].append(dict(task=TASK,archive=f'workflow/outbox/{TASK}_return.zip',bytes=archive.stat().st_size,
      sha256=sha(archive),local_archive=True,published_compact_files=[f'workflow/outbox/{TASK}/'+x
        for x in ['report.md','metrics.json','tests.json','provenance.json','executed_commands.json','config.json']]))
    save(index_path,index)
    print(json.dumps(dict(status=outcome,archive=str(archive),sha256=sha(archive),task_seconds=used,
      remaining_seconds=state['remaining_project_seconds']),indent=2))

if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('action',choices=['prepare','close'])
    {'prepare':prepare,'close':close}[parser.parse_args().action]()
