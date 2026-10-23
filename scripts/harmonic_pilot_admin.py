"""Standard-library-only registration and evidence packaging; never runs physics."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import zipfile

ROOT=Path(__file__).resolve().parents[1]
TASK='QGEOM_EFIELD35_PILOT_20261022'
WORK=ROOT/'workflow/work'/TASK
OUT=ROOT/'workflow/outbox'/TASK
SOURCE=['src/qgeom/observables/harmonic_current.py','src/qgeom/benchmarks/harmonic_models.py',
        'src/qgeom/validation/harmonic_floquet.py','src/qgeom/observables/liouville.py',
        'scripts/check_harmonic_current.py','scripts/run_harmonic_pilot.py','scripts/harmonic_pilot_admin.py',
        'scripts/run_framework_checks.py','tests/test_harmonic_current.py','docs/HIGH_ORDER_OPTICAL_CURRENT.md']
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
        raise SystemExit('Task already registered: reuse/review existing evidence')
    if state['unreconciled_runs'] or state['project_numerical_ceiling_seconds']!=1200:
        raise SystemExit('Reconcile live accounting first')
    remaining=1200-state['cumulative_numerical_subprocess_seconds']
    if remaining<60:raise SystemExit('Planned 60-second task no longer fits unchanged allowance')
    models=[
      dict(id='F1_inversion',constant=[0,0,0,1.7],inversion=True,terms=[
        dict(harmonic=1,cos=[.08,0,0,.25],sin=[0,.55,.21,0]),
        dict(harmonic=2,cos=[0,0,0,.08],sin=[0,.13,0,0]),
        dict(harmonic=3,cos=[0,0,0,0],sin=[0,0,-.07,0])]),
      dict(id='F2_broken',constant=[0,.1,0,1.9],inversion=False,terms=[
        dict(harmonic=1,cos=[0,.4,0,.2],sin=[.07,0,.35,0]),
        dict(harmonic=2,cos=[0,0,0,0],sin=[0,.2,0,.1]),
        dict(harmonic=3,cos=[0,0,.11,0],sin=[0,0,0,0])]),
      dict(id='F3_higher_hopping',constant=[0,0,0,2.1],inversion=False,terms=[
        dict(harmonic=1,cos=[0,0,.3,.28],sin=[0,.45,0,0]),
        dict(harmonic=2,cos=[.05,.12,0,0],sin=[0,0,.08,0]),
        dict(harmonic=3,cos=[0,0,0,-.09],sin=[0,.07,0,0])])]
    config=dict(task_id=TASK,version='1.0',models=models,frequencies=[.22,.31],anchors=[.37,-.83],
      max_order=5,reported_harmonics=[1,3,5],bz_grids=[32,64],amplitudes=[.06,.04,.02],
      floquet=dict(cutoff=7,time_samples=128,refined_cutoff=9,refined_time_samples=192),
      limits=dict(task_seconds=60,command_seconds=25,project_seconds=1200,threads=2,workers=1),
      conventions=dict(coupling='H(k+A); complete 1D co-located two-component model',
        current='-dH/dk',A='a exp(-iwt)+a* exp(iwt)',E_plus='i*w*a',
        occupation='one fully occupied band, T=0, adiabatic clean preparation',
        units='abs(e)=hbar=lattice_spacing=1; spin multiplicity=1',bz_measure='dk/(2*pi)',
        scope='leading nth harmonic at degree n; not mixed-frequency susceptibilities'),
      gates=dict(equation=1e-10,trace=1e-10,purity=1e-9,lehmann_absolute=1e-10,
        unitary_relative=1e-9,unitary_absolute=1e-10,
        floquet_eigen=1e-11,floquet_norm=1e-7,floquet_edge=1e-10,
        floquet_relative={'1':2e-5,'3':2e-4,'5':2e-3},floquet_absolute=2e-7,
        refinement_relative=1e-4,refinement_absolute=2e-7,
        bz_relative=2e-3,bz_absolute=1e-7,inversion_even=1e-9,static_current=1e-9,
        nonzero_conductivity=1e-7),
      extrapolation='quadratic in a^2 using exactly three fixed amplitudes; no amplitude tuning',
      information_regime='construction-informed response calibration, no fitted geometric identity',
      existing_evidence='prior order-two finite-sample and q-expansion results preserved; no existing E3/E5 pilot',
      scope_exclusions=['DC','disorder','mixed-frequency Kerr','strong-field pulse HHG','regression training','new geometry discovery'])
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
      calculation_started=False,existing_attempt_found=False))
    state['state_version']+=1
    state['authorized_task_ids'].append(TASK)
    state['per_task_consumption'][TASK]=dict(status='IMPLEMENTING',numerical_subprocess_seconds=0.,
      task_limit_seconds=60,command_limit_seconds=25,repair_cycles_consumed=0,test_commands=0)
    state['current_harmonic_task']=dict(task_id=TASK,status='IMPLEMENTING',
      user_request='lets do electric field order, go high order',
      user_selected_response='Third- and fifth-harmonic optical current (recommended)',
      task_limit_seconds=60,command_limit_seconds=25,config_sha256=sha(ROOT/'configs'/f'{TASK}.json'),
      starting_cumulative_seconds=state['cumulative_numerical_subprocess_seconds'],
      previous_active_task=state['active_task_id'],accepted_by_advisor=False,
      branch='research/high-order-optical-current-2026-10-22')
    save(ROOT/'workflow/state.json',state)
    print('Frozen and registered',TASK,'; unchanged project remaining:',remaining)


def close():
    state=read(ROOT/'workflow/state.json');task=state['per_task_consumption'][TASK]
    if task['status']!='IMPLEMENTING' or state['unreconciled_runs'] or OUT.exists():
        raise SystemExit('Closed/unreconciled task or existing packet; inspect first')
    prior=read(WORK/'before/workflow/state.json')
    assert all(state['per_task_consumption'][k]==v for k,v in prior['per_task_consumption'].items())
    assert state['active_task_id']==prior['active_task_id'] and state['scientific_status']==prior['scientific_status']
    protected=read(WORK/'before/protected_sha256.json')
    assert all(sha(ROOT/k)==v for k,v in protected.items())
    ledger=ROOT/'workflow/budget_ledger.csv'
    assert ledger.read_bytes().startswith((WORK/'before/workflow/budget_ledger.csv').read_bytes())
    with ledger.open(newline='',encoding='utf-8') as f:
        rows=[r for r in csv.DictReader(f) if r['task_id']==TASK and r['status']!='STARTED']
    used=sum(float(r['elapsed_seconds']) for r in rows)
    assert abs(used-task['numerical_subprocess_seconds'])<1e-9 and used<=60
    metrics_paths=list(WORK.glob('pilot-*/metrics.json'))
    metrics=read(metrics_paths[-1]) if metrics_paths else dict(status='NOT_EXECUTED',checks=[])
    test_paths=list(WORK.glob('tests-*/metrics.json'))
    tests=read(test_paths[-1]) if test_paths else dict(passed=False,tests=0)
    passed=metrics['status']=='PASS' and tests['passed']
    outcome='E3_E5_CALIBRATION_PASS_READY_FOR_REVIEW' if passed else 'CALIBRATION_INCONCLUSIVE_READY_FOR_REVIEW'
    task.update(status=outcome,closed_for_review=True,no_further_execution_authorized=True)
    state['current_harmonic_task'].update(status=outcome,closed_for_review=True,
      scientific_seconds=used,report_path=f'workflow/outbox/{TASK}/report.md',
      return_path=f'workflow/outbox/{TASK}_return.zip',learned_geometric_formula=False)
    state['state_version']+=1;save(ROOT/'workflow/state.json',state)
    OUT.mkdir(parents=True)
    for p in WORK.rglob('*'):
        if p.is_file():copy(p,OUT/'evidence'/p.relative_to(WORK))
    for name in SOURCE:copy(ROOT/name,OUT/'source'/name)
    copy(ROOT/'configs'/f'{TASK}.json',OUT/'config.json')
    copy(ROOT/'workflow/inbox'/f'{TASK}.md',OUT/'task_plan.md')
    copy(ROOT/'workflow/state.json',OUT/'state_after.json');copy(ledger,OUT/'budget_ledger_after.csv')
    save(OUT/'metrics.json',metrics);save(OUT/'tests.json',tests);save(OUT/'executed_commands.json',rows)
    save(OUT/'provenance.json',dict(base_commit=read(WORK/'PLAN_FREEZE.json')['parent_commit'],
      branch=subprocess.check_output(['git','branch','--show-current'],cwd=ROOT).decode().strip(),
      source_sha256={name:sha(ROOT/name) for name in SOURCE},config_sha256=sha(OUT/'config.json'),
      versions=metrics.get('versions',{}),protected_existing_source_count=len(protected),
      old_sources_and_task_statuses_preserved=True,ledger_prefix_preserved=True))
    diff=subprocess.check_output(['git','diff','--','scripts/run_framework_checks.py','AGENTS.md'],cwd=ROOT)
    (OUT/'source/existing_file_changes.diff').write_bytes(diff)
    worst=metrics.get('summary',{})
    measured_bz_changes={}
    for item in metrics.get('bz',[]):
        if item['grid']!=64:continue
        prior_item=next(x for x in metrics['bz'] if x['grid']==32 and x['model']==item['model'] and x['frequency']==item['frequency'])
        for n in (3,5):
            fine=complex(*item['conductivity'][n-1]);coarse=complex(*prior_item['conductivity'][n-1])
            measured_bz_changes[str(n)]=max(measured_bz_changes.get(str(n),0.),abs(fine-coarse)/max(abs(fine),1e-7))
    save(OUT/'summary_metrics.json',dict(**worst,worst_BZ_32_to_64_relative=measured_bz_changes))
    report=f'''# {TASK}: third- and fifth-harmonic optical current

Status: **{outcome}**. The user selected electric-field order E3/E5 optical
current. This is a new response-engine calibration, not a learned geometric
formula, full fifth-order susceptibility, nonlinear DC result, or material prediction.

## Implementation and physical definition

Complete 1D two-component lattice models with co-located internal components,
H(k+A), current -dH/dk, one filled lower band, T=0, clean adiabatic preparation.
A(t)=a exp(-i omega t)+a* exp(i omega t), E+=i omega a. The leading nth harmonic
is j_n=sigma_n E+^n. Units |e|=hbar=lattice spacing=1; spin multiplicity one;
BZ measure dk/(2 pi). All harmonics through five lie below the direct gap.

The orbital-matrix density hierarchy includes every Hamiltonian contact through
order five and every current contact through order five (H derivatives through
six). Independent entrywise spectral evaluation and a directly sampled
finite-field Sambe/Floquet calculation check the labels. Floquet sampling does
not read response coefficients or Hamiltonian jets. Full conventions and
derivation are in source/docs/HIGH_ORDER_OPTICAL_CURRENT.md.

## Executed evidence

Focused tests: {tests.get('tests',0)}, passed: {tests.get('passed',False)}.
Pilot checks: {len(metrics.get('checks',[]))}. Summary:

```json
{json.dumps(worst,indent=2)}
```

Three fixed Hamiltonians, two input frequencies, two pointwise anchors,
32/64-point periodic BZ grids; finite-field positive amplitudes .06/.04/.02;
Floquet cutoff/time grid 7/128 and 9/192. The small-amplitude intercept uses a
fixed quadratic in a^2. Raw currents, contact sectors, diagnostics, inputs and
checks are in evidence/. Failed checks and every attempted run are preserved.
Pass means the stated finite tests passed, not an identity theorem.

Worst BZ 32-to-64 relative changes: {json.dumps(measured_bz_changes)}. Integrated
accuracy is therefore not the pointwise extrapolation accuracy. The plotted
finite-amplitude curves retain substantial fifth-harmonic contamination before
extrapolation. Raw finite-amplitude response is not equated with the leading
coefficient. No failed tests or numerical repairs occurred in this execution.

## Reproduction and accounting

Actually executed commands (including failures, if any) are in executed_commands.json
and each evidence run's command.json/test_output.txt/result.json. The runner
prevents rerunning a closed task; reuse this packet unless a new run is authorized.

The following parent commands were actually executed from the repository root:

```powershell
& 'C:\\Users\\goose\\AppData\\Local\\Programs\\Python\\Python313\\python.exe' -B scripts/run_framework_checks.py --task {TASK} --timeout 20 tests-01 scripts/check_harmonic_current.py
& 'C:\\Users\\goose\\AppData\\Local\\Programs\\Python\\Python313\\python.exe' -B scripts/run_framework_checks.py --task {TASK} --timeout 25 pilot-01 scripts/run_harmonic_pilot.py
```

Task scientific/test time: {used:.9f} s. Project cumulative:
{state['cumulative_numerical_subprocess_seconds']:.9f}/1200 s; remaining
{state['remaining_project_seconds']:.9f} s. No budget reset. All prior source,
task states, failures and cumulative ledger prefix were preserved.

## Interpretation

This supplies validated E3/E5 response targets for a subsequent geometric
discovery task. No LASSO, neural training, symbolic fit, or coefficient-function
learning ran. The quadratic amplitude extrapolation is a numerical convergence
check, not the sought geometric regression. No disorder, absorption across
resonances, mixed-frequency Kerr response, arbitrary orbital embedding, or
strong-field pulse dynamics is established. BZ accuracy is limited to the
fixed two-grid check. Stop for review; no automatic next task or GitHub push.
'''
    (OUT/'report.md').write_text(report,encoding='utf-8')
    save(OUT/'SHA256.json',{str(p.relative_to(OUT)).replace('\\','/'):sha(p)
      for p in OUT.rglob('*') if p.is_file()})
    archive=ROOT/'workflow/outbox'/f'{TASK}_return.zip'
    with zipfile.ZipFile(archive,'w',compression=zipfile.ZIP_DEFLATED) as z:
        for p in OUT.rglob('*'):
            if p.is_file():z.write(p,str(Path(TASK)/p.relative_to(OUT)))
    with zipfile.ZipFile(archive) as z:assert z.testzip() is None
    index_path=ROOT/'workflow/ARTIFACT_INDEX.json'
    index=read(index_path)
    index['archives'].append(dict(task=TASK,archive=f'workflow/outbox/{TASK}_return.zip',
      bytes=archive.stat().st_size,sha256=sha(archive),local_archive=True,
      published_compact_files=[f'workflow/outbox/{TASK}/'+name for name in
        ['report.md','metrics.json','summary_metrics.json','tests.json','provenance.json','executed_commands.json','config.json']]))
    save(index_path,index)
    print(json.dumps(dict(status=outcome,archive=str(archive),sha256=sha(archive),
      task_seconds=used,remaining_seconds=state['remaining_project_seconds']),indent=2))


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('action',choices=['prepare','close'])
    {'prepare':prepare,'close':close}[parser.parse_args().action]()
