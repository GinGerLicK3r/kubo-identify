"""Prepare the forwarded T003 ticket without executing numerical code."""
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

ROOT=Path(__file__).resolve().parents[1];TASK='MITS_DC_T003';WORK=ROOT/'workflow/work'/TASK
ARCHIVE=Path('D:/downloads D/mits_dc_smooth_coeff_handoff.zip')
MUTABLE=['AGENTS.md','README.md','pyproject.toml','scripts/run_task.py','src/qgeom/q1_function_model.py',
    'workflow/state.json','workflow/budget_ledger.csv']
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def write(p,v):
    p.parent.mkdir(parents=True,exist_ok=True);p.write_text(json.dumps(v,indent=2,allow_nan=False)+'\n',encoding='utf-8')

def main():
    state=json.loads((ROOT/'workflow/state.json').read_text(encoding='utf-8'))
    assert TASK not in state['authorized_task_ids'] and not WORK.exists(),'Reuse existing attempt; never reset'
    versions=dict(python=sys.version,platform=platform.platform(),**{n:md.version(n) for n in ('numpy','scipy','matplotlib')})
    with (ROOT/'workflow/budget_ledger.csv').open(newline='',encoding='utf-8') as f:ledger=list(csv.DictReader(f))
    starts=[r['command_id'] for r in ledger if r['status']=='STARTED'];ends=[r for r in ledger if r['status']!='STARTED']
    assert sorted(starts)==sorted(r['command_id'] for r in ends) and len(starts)==len(set(starts))
    assert not any(r['task_id']==TASK for r in ledger)
    prior=state['cumulative_numerical_subprocess_seconds']
    assert abs(sum(float(r['elapsed_seconds']) for r in ends)-prior)<1e-8
    assert state['project_numerical_ceiling_seconds']==600 and 600-prior>=120
    assert not (ROOT/'workflow/work/runner.lock').exists()
    parent=ROOT/'workflow/outbox/MITS_DC_T001';manifest=json.loads((parent/'MANIFEST.sha256.json').read_text())
    for n in ('configuration.json','metrics.json','cache_manifest.json','source_manifest.json'):
        assert sha(parent/n)==manifest[n],n
    old=json.loads((parent/'configuration.json').read_text());oldmetrics=json.loads((parent/'metrics.json').read_text())
    caches=[]
    for r in json.loads((parent/'cache_manifest.json').read_text()):
        name=Path(r['path']).name
        if '_G0.18_' not in name or not name.endswith('_N64.npz'):continue
        p=parent/'datasets'/name;assert sha(p)==r['sha256']==manifest['datasets/'+name]
        caches.append(dict(path=p.relative_to(ROOT).as_posix(),sha256=r['sha256'],arrays=r['arrays'],
            qa=oldmetrics['blocks'][p.stem]['qa']))
    assert len(caches)==18
    parent2=ROOT/'workflow/outbox/MITS_DC_T002';source2=json.loads((parent2/'source_manifest.json').read_text())
    for rel in ('src/qgeom/kubo.py','src/qgeom/geometry.py','src/qgeom/dc_features.py','src/qgeom/mits_dc_model.py'):
        assert sha(ROOT/rel)==source2[rel],rel
    with zipfile.ZipFile(ARCHIVE) as z:
        files={Path(n).name:z.read(n) for n in z.namelist() if not n.endswith('/')}
    incoming_manifest=json.loads(files['MANIFEST_SHA256.json'])
    for n,h in incoming_manifest.items():assert hashlib.sha256(files[n]).hexdigest()==h,n
    cfg=json.loads(files['MITS_DC_T003_config.json'])
    cfg['models']=old['models']+cfg['fresh_models']
    for p in cfg['models']:
        if p['id'] in ('M5','M6'):p['role']='previously_exposed_diagnostic'
    cfg.update(quadrature=dict(order=160,interval=[-4.,4.]),metric_backend='spectral_projector',
        knots='uniform clamped, physical fixed domains; no extrapolation or clipping',
        solver=dict(method='deterministic FISTA with monotone restart and active-group Newton polishing',
            kkt_tolerance=1e-8,max_iterations=20000,newton_every=50,backtracking_max=40,
            kkt_normalization='Euclidean norm of all block KKT residuals / max(norm(Z.T@y/M),lambda_g*norm(weights),1e-30)',
            active_rule='Exact nonzero proximal blocks, certified by global KKT; zero structural columns inactive',
            quadratic_method='Symmetric positive solve; minimum-norm lstsq fallback without extra ridge'),
        numerical_tolerances=dict(metric=1e-10,gauge=1e-10,label_imaginary=1e-10,label_negative=1e-11,gap_min=1.,
            gap_tol=1e-10,refit_reproduction=1e-10),
        phases=['preflight','data','fit','groups_0','groups_1','groups_2','freeze','diagnostics','test_m7','test_m8'],
        group_batches=[[0,6],[6,12],[12,17]],gauge_seed=20261018,
        surface_grid=dict(xi_bar=[-2.4,2.4,81],gap=[1.2,12.,81]))
    WORK.mkdir(parents=True)
    paths=subprocess.check_output(['git','ls-files','--cached','--others','--exclude-standard','-z'],cwd=ROOT).decode().split('\0')
    baseline={p:sha(ROOT/p) for p in paths if p and (ROOT/p).is_file()};write(WORK/'baseline_hashes.json',baseline)
    for rel in MUTABLE:
        dst=WORK/'before'/rel;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(ROOT/rel,dst)
    (WORK/'git_status_before.txt').write_text(subprocess.check_output(['git','status','--short'],cwd=ROOT,text=True),encoding='utf-8')
    incoming=ROOT/'workflow/inbox/mits_dc_smooth_coeff_handoff';assert not incoming.exists();incoming.mkdir()
    for n,data in files.items():(incoming/n).write_bytes(data)
    (ROOT/f'workflow/inbox/{TASK}.md').write_bytes(files['TASK_MITS_DC_T003_SMOOTH_COEFF.md'])
    write(ROOT/f'configs/{TASK}.json',cfg);ticket_hash=sha(ROOT/f'workflow/inbox/{TASK}.md')
    runner=ROOT/'scripts/run_task.py';text=runner.read_text(encoding='utf-8')
    entry=f"    '{TASK}': dict(task_seconds=120, command_seconds=35, project_seconds=600,\n                     repair_cycles=2, ticket_hash=\"{ticket_hash}\",\n                     test_pattern=\"test_mits_dc_smooth.py\", plot_script=None, stages={cfg['phases']!r}),\n"
    assert f"'{TASK}':" not in text
    text=text.replace('TASKS = {\n','TASKS = {\n'+entry,1)
    text=text.replace('choices=["controls", "science", "plots", "audit", "preflight", "data", "fit", "final"]',
        'choices=sorted(set(["controls", "science", "plots", "audit"] + [s for t in TASKS.values() for s in t.get("stages", [])]))')
    runner.write_text(text,encoding='utf-8')
    protected={p:h for p,h in baseline.items() if p not in MUTABLE and p.startswith(('src/qgeom/','tests/','configs/','workflow/outbox/'))}
    plan=dict(task_id=TASK,config=cfg,config_sha256=sha(ROOT/f'configs/{TASK}.json'),ticket_sha256=ticket_hash,
        archive_sha256=sha(ARCHIVE),supplied_config_sha256=incoming_manifest['MITS_DC_T003_config.json'],
        versions=versions,prior_budget=prior,protected_sha256=protected,reused_labels=caches,
        parent_return_sha256={n:sha(ROOT/'workflow/outbox'/n) for n in ('MITS_DC_T001_return.zip','MITS_DC_T002_return.zip')},
        base_commit=subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip(),
        existing_attempt=False,authorization='User implement this authorizes forwarded MITS_DC_T003 only.',
        instruction_precedence='Current ticket explicitly supersedes historical observable/FD and no-next-task limits for T003. Attachment acceptance wording does not promote checkpoints.',
        reuse='18 provenance-matched exposed-model labels; unchanged matrix label/spectral geometry. Generic knot and roughness utilities extracted from NN002 without importing its neural code.')
    write(WORK/'prepared_plan.json',plan)
    state['state_version']+=1;state['active_task_id']=TASK;state['authorized_task_ids'].append(TASK)
    state['scientific_status']='AUTHORIZED_NOT_EXECUTED'
    state['per_task_consumption'][TASK]=dict(numerical_subprocess_seconds=0,scientific_attempts=0,repair_cycles_consumed=0,
        task_limit_seconds=120,command_limit_seconds=35,repair_cycle_limit=2,remaining_seconds=120,status='AUTHORIZED_NOT_EXECUTED')
    state['decision_history'].append(dict(date='2026-10-17',actor='Wen',task_id=TASK,decision='AUTHORIZE_FORWARDED_SMOOTH_COEFFICIENT_TASK',
        archive_sha256=plan['archive_sha256'],ticket_sha256=ticket_hash))
    write(ROOT/'workflow/state.json',state)
    print(json.dumps(dict(task_id=TASK,prior_seconds=prior,available_seconds=min(120,600-prior),verified_cache_blocks=len(caches),versions=versions),indent=2))

if __name__=='__main__':main()
