"""Authorize T003R2 and verify reusable evidence; standard-library only."""
import csv
import hashlib
import importlib.metadata as md
import json
from pathlib import Path
import platform
import shutil
import subprocess
import sys
import zipfile

ROOT=Path(__file__).resolve().parents[1]; TASK='MITS_DC_T003R2'; WORK=ROOT/'workflow/work'/TASK
ARCHIVE=Path('D:/downloads D/mits_dc_t003r2_handoff.zip')
MUTABLE=['AGENTS.md','README.md','scripts/run_task.py','workflow/state.json','workflow/budget_ledger.csv']
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p): return json.loads(p.read_text(encoding='utf-8'))
def write(p,v):
    p.parent.mkdir(parents=True,exist_ok=True); p.write_text(json.dumps(v,indent=2,allow_nan=False)+'\n',encoding='utf-8')

def main():
    state=read(ROOT/'workflow/state.json')
    assert TASK not in state['authorized_task_ids'] and not WORK.exists(),'Reuse existing attempt'
    with (ROOT/'workflow/budget_ledger.csv').open(newline='',encoding='utf-8') as f: ledger=list(csv.DictReader(f))
    starts=[r['command_id'] for r in ledger if r['status']=='STARTED']; ends=[r for r in ledger if r['status']!='STARTED']
    assert sorted(starts)==sorted(r['command_id'] for r in ends) and len(starts)==len(set(starts))
    assert not state['unreconciled_runs'] and not any(r['task_id']==TASK for r in ledger)
    prior=state['cumulative_numerical_subprocess_seconds']
    assert abs(sum(float(r['elapsed_seconds']) for r in ends)-prior)<1e-8
    assert state['project_numerical_ceiling_seconds']==600 and 600-prior>=65
    assert not (ROOT/'workflow/work/runner.lock').exists()
    parent=ROOT/'workflow/outbox/MITS_DC_T003R'; manifest=read(parent/'MANIFEST.sha256.json')
    for name,digest in manifest.items(): assert sha(parent/name)==digest,name
    parent_zip=ROOT/'workflow/outbox/MITS_DC_T003R_return.zip'
    assert sha(parent_zip)=='b560c825ffc0ed2b04e4d4a40f24966e8e759c0089bee8032736f38edd6705e2'
    source=read(parent/'source_manifest.json')
    for name,digest in source.items():
        if name!='scripts/run_task.py': assert sha(ROOT/name)==digest,name
    branch=state['branches']['MITS_DC']
    assert not branch['final_response_feature_exposure'] and not branch['spectral_final_exposure']
    assert branch['reserved_final_models']==['M7','M8']
    oldcfg=read(parent/'configuration.json')
    with zipfile.ZipFile(ARCHIVE) as archive:
        files={Path(n).name:archive.read(n) for n in archive.namelist() if not n.endswith('/')}
    incoming_manifest=json.loads(files['MANIFEST_SHA256.json'])
    for name,digest in incoming_manifest.items(): assert hashlib.sha256(files[name]).hexdigest()==digest,name
    cfg=json.loads(files['MITS_DC_T003R2_config.json'])
    assert cfg['lambda_s']==oldcfg['spline']['lambda_s']
    assert [cfg['domains'][n] for n in oldcfg['spectral_coordinates']]==[oldcfg['spectral_filter'][n] for n in oldcfg['spectral_coordinates']]
    cfg.update(spectral_names=oldcfg['spectral_coordinates'],coefficient_names=oldcfg['coefficient_names'],
        class_names=['CONST','XI_PLUS','XI_MINUS','FULL_2D'],structures=oldcfg['structures'],
        temperature=.15,gamma=.18,grid_N=64,quadrature=oldcfg['quadrature'],
        models=[p for p in oldcfg['models'] if p['id'] in ('M7','M8')],
        jet_templates=oldcfg['jet_templates'],jet_subsets=oldcfg['jet_subsets'],
        tomography=oldcfg['tomography'],tomography_near_zero_norm=oldcfg['tomography_near_zero_norm'],
        solver=oldcfg['solver'],epsilon_C=oldcfg['epsilon_C'],near_zero_absolute_rms_max=1e-6,
        selection_hierarchy=['fewest raw coordinates','minimum validation relative L2','fewest parameters','larger lambda for exact ties'],
        class_selection='Minimum validation relative L2 among finite candidates with retained augmented-design condition <=1e4 and KKT<1e-10; exact ties prefer larger lambda',
        invariance='All exposed train/validation rows; group by exact coordinate; population std; unweighted RMS over groups with >=2 rows; normalized by global coefficient RMS (floor 1e-30)',
        full_2d_reuse='Reuse all 21 provenance-matched T003R full-2D path records and 7 physical coefficient tensors; apply new eligibility and class-selection rules without refitting',
        phases=['preflight','selection','spectral_test','test_m7','test_m8'],
        final_check_timing='Evaluate the prescribed five blocks per model, retain all errors, and check all ten final thresholds at the end of M8; no selection or refit after exposure',
        surface_samples=oldcfg['surface_samples'])
    cfg['surface_samples']=dict(cfg['surface_samples'],timing='Only after coefficient-function freeze',interpretation='Frozen functions with gap>1 physical mask')
    versions=dict(python=sys.version,platform=platform.platform(),**{n:md.version(n) for n in ('numpy','scipy','matplotlib')})
    WORK.mkdir(parents=True)
    paths=subprocess.check_output(['git','ls-files','--cached','--others','--exclude-standard','-z'],cwd=ROOT).decode().split('\0')
    baseline={p:sha(ROOT/p) for p in paths if p and (ROOT/p).is_file()}; write(WORK/'baseline_hashes.json',baseline)
    for name in MUTABLE:
        dst=WORK/'before'/name; dst.parent.mkdir(parents=True,exist_ok=True); shutil.copy2(ROOT/name,dst)
    (WORK/'git_status_before.txt').write_text(subprocess.check_output(['git','status','--short'],cwd=ROOT,text=True),encoding='utf-8')
    incoming=ROOT/'workflow/inbox/mits_dc_t003r2_handoff'; incoming.mkdir(exist_ok=False)
    for name,data in files.items(): (incoming/name).write_bytes(data)
    ticket=ROOT/f'workflow/inbox/{TASK}.md'; ticket.write_bytes(files['TASK_MITS_DC_T003R2_DEPENDENCY_SELECTION.md'])
    write(ROOT/f'configs/{TASK}.json',cfg)
    shutil.copy2(parent/'SPECTRAL_SPLIT_FREEZE.json',WORK/'SPECTRAL_SPLIT_FREEZE.json')
    runner=ROOT/'scripts/run_task.py'; code=runner.read_text(encoding='utf-8'); assert f"'{TASK}':" not in code
    entry=f"    '{TASK}': dict(task_seconds=65, command_seconds=30, project_seconds=600,\n                     repair_cycles=2, ticket_hash='{sha(ticket)}',\n                     test_pattern='test_mits_dc_dependencies.py', plot_script=None, stages={cfg['phases']!r}),\n"
    runner.write_text(code.replace('TASKS = {\n','TASKS = {\n'+entry,1),encoding='utf-8')
    reused_names=['tomography_train_validation.npz','tomography_points.csv','SPECTRAL_SPLIT_FREEZE.json',
        'all_candidate_coefficients.npz','coefficient_fit_path.csv','candidate_model.json','scientific_state.json',
        'source_manifest.json','configuration.json','resource_accounting.json','tomography_checks.csv']
    plan=dict(task_id=TASK,config=cfg,config_sha256=sha(ROOT/f'configs/{TASK}.json'),ticket_sha256=sha(ticket),
        archive_sha256=sha(ARCHIVE),parent_archive_sha256=sha(parent_zip),prior_budget=prior,versions=versions,
        reused_files={name:dict(path=(parent/name).relative_to(ROOT).as_posix(),sha256=sha(parent/name)) for name in reused_names},
        split_sha256=sha(WORK/'SPECTRAL_SPLIT_FREEZE.json'),
        protected_sha256={p:h for p,h in baseline.items() if p not in MUTABLE and p.startswith(('src/qgeom/','tests/','configs/','workflow/outbox/'))},
        base_commit=subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip(),
        existing_attempt=False,authorization='User implement this authorizes forwarded T003R2 only; no checkpoint promotion.',
        instruction_precedence='Current DC/spectral ticket supersedes historical absorption/finite-difference restrictions for this task only.',
        source_boundary='No source formula or prior sparse coefficients used; no source-blind claim because historical exposure exists.')
    write(WORK/'prepared_plan.json',plan)
    state['state_version']+=1; state['active_task_id']=TASK; state['authorized_task_ids'].append(TASK)
    state['scientific_status']='AUTHORIZED_NOT_EXECUTED'
    state['per_task_consumption'][TASK]=dict(numerical_subprocess_seconds=0,scientific_attempts=0,repair_cycles_consumed=0,
        task_limit_seconds=65,command_limit_seconds=30,repair_cycle_limit=2,remaining_seconds=65,status='AUTHORIZED_NOT_EXECUTED')
    state['decision_history'].append(dict(date='2026-10-17',actor='Wen',task_id=TASK,decision='AUTHORIZE_FORWARDED_T003R2_ONLY',
        ticket_sha256=sha(ticket),archive_sha256=plan['archive_sha256']))
    write(ROOT/'workflow/state.json',state)
    print(json.dumps(dict(task_id=TASK,prior_seconds=prior,task_limit=65,verified_parent_files=len(manifest),
                         reused_tomography_points=178,reused_full_2d_coefficient_path_results=21),indent=2))

if __name__=='__main__': main()
