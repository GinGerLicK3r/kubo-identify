"""Verify parent evidence and prepare only MITS_DC_T002; standard library only."""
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

ROOT = Path(__file__).resolve().parents[1]
TASK = 'MITS_DC_T002'
WORK = ROOT/'workflow/work'/TASK
PARENT = ROOT/'workflow/outbox/MITS_DC_T001'
ARCHIVE = Path('D:/downloads D/mits_dc_bias_handoff.zip')
MUTABLE = ('AGENTS.md', 'README.md', 'scripts/run_task.py', 'src/qgeom/geometry.py',
           'src/qgeom/dc_features.py', 'src/qgeom/mits_dc_run.py',
           'workflow/state.json', 'workflow/budget_ledger.csv')

def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def write(p, v):
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(v, indent=2, allow_nan=False)+'\n', encoding='utf-8')

def main():
    state = json.loads((ROOT/'workflow/state.json').read_text(encoding='utf-8'))
    assert TASK not in state['authorized_task_ids'], 'Reuse existing attempt, never reset'
    assert not (WORK/'prepared_plan.json').exists(), 'Reuse existing prepared plan'
    versions=dict(python=sys.version,numpy=md.version('numpy'),platform=platform.platform())
    with (ROOT/'workflow/budget_ledger.csv').open(newline='', encoding='utf-8') as f:
        rows = list(csv.DictReader(f))
    starts = [r['command_id'] for r in rows if r['status']=='STARTED']
    ends = [r for r in rows if r['status']!='STARTED']
    assert sorted(starts)==sorted(r['command_id'] for r in ends) and len(starts)==len(set(starts))
    assert not any(r['task_id']==TASK for r in rows)
    prior = state['cumulative_numerical_subprocess_seconds']
    assert abs(sum(float(r['elapsed_seconds']) for r in ends)-prior)<1e-8
    assert abs(prior-393.2535814001004)<1e-8
    assert state['project_numerical_ceiling_seconds']==600 and 600-prior>=90
    references = {
        'workflow/outbox/MITS_DC_T001_return.zip': 'b9a3f3621b2e9c149745124aa77fde151b5ed9509cc30fae081f2e07f8ea19f8',
        'workflow/outbox/MITS_DC_T001/configuration.json': '5ebb027b55d83daf0551001396592758641fb322c079c47081be1f3c29e88820',
        'workflow/outbox/MITS_DC_T001/SELECTION_FREEZE.json': '4e7e8070300e16775e6da7f931ad634212b2788f06004e09a1f4d5006d8f2246',
        'workflow/outbox/MITS_DC_T001/QUADRATURE_FREEZE.json': '589cc0388ebe83244be25d4395ad415b40f3347e6cef1dec6087f638d4258fa1'}
    for p, h in references.items():
        assert sha(ROOT/p)==h, 'BLOCKED: parent mismatch '+p
    manifest = json.loads((PARENT/'MANIFEST.sha256.json').read_text())
    for name in ('cache_manifest.json', 'selection_table.json', 'source_manifest.json'):
        assert sha(PARENT/name)==manifest[name], 'BLOCKED: provenance mismatch '+name
    caches = []
    for rec in json.loads((PARENT/'cache_manifest.json').read_text()):
        name = Path(rec['path']).name
        if not name.endswith('_N64.npz') or '_bands' in name:
            continue
        path = PARENT/'datasets'/name
        assert rec['included_in_packet'] and sha(path)==rec['sha256']==manifest['datasets/'+name]
        caches.append(dict(path=path.relative_to(ROOT).as_posix(), sha256=rec['sha256'], arrays=rec['arrays']))
    assert len(caches)==36, 'BLOCKED: missing N64 labels'
    assert not (ROOT/'workflow/work/runner.lock').exists()
    WORK.mkdir(parents=True,exist_ok=True)
    paths = subprocess.check_output(['git','ls-files','--cached','--others','--exclude-standard','-z'],cwd=ROOT).decode().split('\0')
    if (WORK/'baseline_hashes.json').exists():
        baseline=json.loads((WORK/'baseline_hashes.json').read_text())
    else:
        baseline = {p:sha(ROOT/p) for p in paths if p and (ROOT/p).is_file()}
        write(WORK/'baseline_hashes.json', baseline)
        for rel in MUTABLE:
            dst=WORK/'before'/rel;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(ROOT/rel,dst)
        (WORK/'git_status_before.txt').write_text(subprocess.check_output(['git','status','--short'],cwd=ROOT,text=True),encoding='utf-8')
    incoming = ROOT/'workflow/inbox/mits_dc_bias_handoff'
    incoming.mkdir(exist_ok=True)
    with zipfile.ZipFile(ARCHIVE) as z:
        for name in ('HANDOFF.txt','README_FOR_WEN.md','IMPLEMENTATION_NOTE.md','TASK_MITS_DC_T002_GEOMETRY_BACKEND.md'):
            data=z.read('mits_dc_bias_handoff/'+name)
            if (incoming/name).exists(): assert (incoming/name).read_bytes()==data
            else: (incoming/name).write_bytes(data)
    shutil.copy2(incoming/'TASK_MITS_DC_T002_GEOMETRY_BACKEND.md',ROOT/f'workflow/inbox/{TASK}.md')
    old = json.loads((PARENT/'configuration.json').read_text())
    keys = ('models','conditions','candidates','E0','units','embedding','N','ridge','lasso','lasso_points','lasso_decades','selection')
    cfg = {k:old[k] for k in keys}
    for model in cfg['models']:
        if model['id'] in ('M5','M6'): model['role']='previously_exposed_diagnostic'
    cfg.update(task_id=TASK, version='1.0', metric_backend='spectral_projector', geometry_version='spectral_projector_v1',
        quadrature=dict(order=160,interval=[-4.,4.]),
        tolerance=dict(spectral_metric=1e-10,gauge=1e-10,analytic=1e-10,nonmetric=1e-12,gap_tol=1e-10),
        diagnostic=dict(D1_reference_denominator=0.229426107109,strong_ratio=.1,suggestive_upper=.5,
            gauge_seed=20261017,previously_exposed_diagnostics=True),
        limits=dict(task_seconds=90,command_seconds=30,project_seconds=600,threads=2,workers=1,repair_cycles=2),
        phases=['preflight','data','fit','final'],source_answer_comparison=False,raw_labels='reuse_parent_only')
    write(ROOT/f'configs/{TASK}.json',cfg)
    ticket_hash=sha(ROOT/f'workflow/inbox/{TASK}.md')
    runner=ROOT/'scripts/run_task.py';txt=runner.read_text(encoding='utf-8')
    entry=f"    '{TASK}': dict(task_seconds=90, command_seconds=30, project_seconds=600,\n                     repair_cycles=2, ticket_hash=\"{ticket_hash}\",\n                     test_pattern=\"test_mits_dc_bias.py\", plot_script=None, stages=['preflight','data','fit','final']),\n"
    if f"'{TASK}':" in txt: assert entry in txt
    else: runner.write_text(txt.replace('TASKS = {\n','TASKS = {\n'+entry,1),encoding='utf-8')
    protected={p:h for p,h in baseline.items() if p not in MUTABLE and p.startswith(('src/qgeom/','tests/','configs/','workflow/outbox/'))}
    plan=dict(task_id=TASK,config=cfg,config_sha256=sha(ROOT/f'configs/{TASK}.json'),ticket_sha256=ticket_hash,
        archive_sha256=sha(ARCHIVE),references=references,reused_caches=caches,protected_sha256=protected,
        prior_budget=prior,base_commit=subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip(),
        versions=versions,
        no_existing_attempt=True,authorization='User implement this refers to supplied handoff: MITS_DC_T002 only.',
        instruction_precedence='Attachment defines the scoped implementation; its acceptance wording does not promote prior scientific state.',
        prior_result_reuse='All 36 N64 labels and old FD selected/forced-support fit reused with verified hashes; no raw label regeneration.')
    write(WORK/'prepared_plan.json',plan)
    state['state_version']+=1;state['active_task_id']=TASK;state['authorized_task_ids'].append(TASK)
    state['scientific_status']='AUTHORIZED_NOT_EXECUTED'
    state['per_task_consumption'][TASK]=dict(numerical_subprocess_seconds=0,scientific_attempts=0,repair_cycles_consumed=0,
        task_limit_seconds=90,command_limit_seconds=30,repair_cycle_limit=2,remaining_seconds=90,status='AUTHORIZED_NOT_EXECUTED')
    state['decision_history'].append(dict(date='2026-10-17',actor='Wen',task_id=TASK,decision='AUTHORIZE_SUPPLIED_GEOMETRY_BACKEND_HANDOFF',
        archive_sha256=plan['archive_sha256'],ticket_sha256=ticket_hash))
    write(ROOT/'workflow/state.json',state)
    print(json.dumps(dict(task_id=TASK,verified_parent_references=len(references),verified_cached_blocks=len(caches),prior_seconds=prior),indent=2))

if __name__=='__main__': main()
