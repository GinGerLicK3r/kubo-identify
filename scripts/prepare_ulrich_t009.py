"""T009 administrative preflight and additive budget amendment; no arrays opened."""
import csv
from datetime import datetime, timezone
import gzip
import hashlib
import importlib.metadata
import json
from pathlib import Path
import shutil
import subprocess
import sys
import zipfile

ROOT=Path(__file__).resolve().parents[1]
TASK='ULRICH_NLHE_T009'
WORK=ROOT/'workflow/work'/TASK
INBOX=ROOT/'workflow/inbox'/TASK
def read(p):return json.loads(p.read_text(encoding='utf-8'))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(p,v):
    p.parent.mkdir(parents=True,exist_ok=True)
    p.write_text(json.dumps(v,indent=2,allow_nan=False)+'\n',encoding='utf-8')
def frozen(p):
    v=read(p)
    assert v['kind']=='frozen_design' and v['schema_version']==1
    assert hashlib.sha256(json.dumps(v['payload'],sort_keys=True,separators=(',',':'),allow_nan=False).encode()).hexdigest()==v['sha256']
    return v


def main():
    state=read(ROOT/'workflow/state.json')
    assert not WORK.exists() and not INBOX.exists() and TASK not in state['per_task_consumption']
    assert not state['unreconciled_runs']
    with (ROOT/'workflow/budget_ledger.csv').open(newline='',encoding='utf-8') as f:ledger=list(csv.DictReader(f))
    assert not any(r['task_id']==TASK for r in ledger)
    assert {r['command_id'] for r in ledger if r['status']=='STARTED'}=={r['command_id'] for r in ledger if r['status']!='STARTED'}
    assert abs(sum(float(r['elapsed_seconds']) for r in ledger if r['status']!='STARTED')-state['cumulative_numerical_subprocess_seconds'])<1e-9
    search=subprocess.run(['rg','-n','2026102009|UG9_A|UG9_B|ULRICH_NLHE_T009','workflow','src','tests','configs',
        '-g','*.json','-g','*.jsonl','-g','*.md','-g','*.py','-g','*.csv'],cwd=ROOT,capture_output=True,text=True,encoding='utf-8')
    assert search.returncode==1 and not search.stdout,'Prior proposed geometry evidence needs review'
    supplied=Path('D:/downloads D/ULRICH_NLHE_T009_NEW_GEOMETRY_HANDOFF.zip')
    prefix='ULRICH_NLHE_T009_NEW_GEOMETRY_HANDOFF/'
    with zipfile.ZipFile(supplied) as z:
        manifest=json.loads(z.read(prefix+'MANIFEST_SHA256.json'))
        for name,record in manifest.items():
            data=z.read(prefix+name);assert len(data)==record['bytes'] and hashlib.sha256(data).hexdigest()==record['sha256'],name
        for name in z.namelist():
            if name.endswith('/'):continue
            assert name.startswith(prefix) and '/' not in name[len(prefix):]
            p=INBOX/name[len(prefix):];p.parent.mkdir(parents=True,exist_ok=True);p.write_bytes(z.read(name))
    identity=read(INBOX/'INPUT_IDENTITIES.json');cfg=read(INBOX/'CONFIG_ULRICH_NLHE_T009.json')
    hashes=dict(identity['selected_candidate_files'])|identity['protected_backend_files']
    for name,value in identity['unchanged_geometry_and_grammar'].items():hashes[name]=value['sha256']
    hashes[identity['stable_candidate_evaluator']['path']]=identity['stable_candidate_evaluator']['sha256']
    for key in ('candidate_freeze','accepted_T008_result','basis_map'):
        v=identity[key];hashes[v['path']]=v['file_sha256']
        if 'payload_sha256' in v:assert frozen(ROOT/v['path'])['sha256']==v['payload_sha256']
    for name,digest in identity['prior_return_archives'].items():assert sha(ROOT/'workflow/outbox'/name)==digest,name
    for name,digest in hashes.items():assert sha(ROOT/name)==digest,name
    assert read(ROOT/identity['basis_map']['path'])['canonical_order']==cfg['canonical_order']==identity['canonical_order']
    selected=[]
    for i in range(11):
        p=ROOT/'workflow/outbox/ULRICH_NLHE_T007S/channels'/f'{i:02d}';result=read(p/'result.json')
        assert result['eligible'];frozen(p/'ZERO_TRAIN_FREEZE.json')
        if result['zero']:assert result['status']=='NUMERICALLY_ZERO_CANDIDATE'
        else:assert read(p/'model.json')==frozen(p/'NUMERIC_SELECTION.json')['payload']['model']
        selected.append(dict(index=i,name=cfg['canonical_order'][i],zero=result['zero']))
    assert sum(v['zero'] for v in selected)==3
    old=ROOT/'workflow/outbox/ULRICH_NLHE_T008';manifest=read(old/'MANIFEST_SHA256.json')
    # Only the already exposed ID128 control reads these arrays.
    for name in ('batches/00/predictions.npz','batches/00/raw_reference.npz','batches/00/PREDICTION_FREEZE.json'):
        assert sha(old/name)==manifest[name];hashes[str((old/name).relative_to(ROOT)).replace('\\','/')]=manifest[name]
    old_inputs=read(old/'input_hashes.json')
    for name in ('base_features.npz','feature_reconstruction.json','spectral_parameters.csv'):
        path='workflow/outbox/ULRICH_NLHE_T006/'+name
        assert sha(ROOT/path)==old_inputs[path];hashes[path]=old_inputs[path]
    for name in ('src/qgeom/core/model.py','src/qgeom/results/tensor_cache.py','src/qgeom/validation/freeze.py',
                 'src/qgeom/validation/provenance.py','src/qgeom/validation/symbolic_validation.py'):
        hashes[name]=sha(ROOT/name)
    protected={}
    roots=[ROOT/'workflow/outbox',ROOT/'src']+list((ROOT/'workflow/work').glob('ULRICH*'))
    for root in roots:
        if root.is_dir():
            for p in root.rglob('*'):
                if p.is_file() and '__pycache__' not in p.parts:protected[str(p.relative_to(ROOT)).replace('\\','/')]=sha(p)
    WORK.mkdir(parents=True)
    (WORK/'protected_evidence.json.gz').write_bytes(gzip.compress(json.dumps(protected).encode()))
    for name in ('AGENTS.md','scripts/run_framework_checks.py','workflow/state.json','workflow/budget_ledger.csv'):
        p=WORK/'before'/name;p.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(ROOT/name,p)
    save(WORK/'input_hashes.json',hashes)
    save(WORK/'exposure_preflight.json',dict(existing_T009=False,search_terms=['2026102009','UG9_A','UG9_B','ULRICH_NLHE_T009'],
        searched=['workflow','src','tests','configs'],rg_exit_code=search.returncode,matches=[],
        previously_exposed_spectral_ids=list(range(160)),geometry_previously_exposed=False))
    save(WORK/'preflight.json',dict(task_id=TASK,verified_inputs=len(hashes),selected_channels=selected,
        handoff_sha256=sha(supplied),candidate=identity['candidate_freeze'],accepted_T008=identity['accepted_T008_result'],
        executable=sys.executable,python=sys.version,versions={k:importlib.metadata.version(k) for k in ('numpy','scipy')},
        arrays_opened=False,protected_files=len(protected)))
    save(WORK/'git_before.json',dict(head=subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT).decode().strip(),
        status=subprocess.check_output(['git','status','--short'],cwd=ROOT).decode()))
    assert state['project_numerical_ceiling_seconds']==900 and state['cumulative_numerical_subprocess_seconds']<1200
    amendment=dict(task_id=TASK,utc=datetime.now(timezone.utc).isoformat(),previous_project_limit_seconds=900,
        preserved_consumed_seconds=state['cumulative_numerical_subprocess_seconds'],new_project_limit_seconds=1200,
        task_seconds_max=180,command_seconds_max=45,threads=2,workers=1,repairs=1,
        authorization='User forwarded T009 handoff and requested: proceed on test this',
        handoff_sha256=sha(supplied),budget_document_sha256=sha(INBOX/'BUDGET_AMENDMENT.md'),
        prior_ledger_sha256=sha(ROOT/'workflow/budget_ledger.csv'))
    save(WORK/'BUDGET_AMENDMENT.json',amendment)
    with (ROOT/'workflow/budget_amendments.jsonl').open('a',encoding='utf-8') as f:f.write(json.dumps(amendment)+'\n')
    shutil.copyfile(INBOX/'CONFIG_ULRICH_NLHE_T009.json',ROOT/'configs'/f'{TASK}.json')
    state['state_version']+=1;state['previous_active_task_before_T009']=state['active_task_id'];state['active_task_id']=TASK
    state['authorized_task_ids'].append(TASK);state['project_numerical_ceiling_seconds']=1200
    state['remaining_project_seconds']=1200-state['cumulative_numerical_subprocess_seconds']
    state['remaining_numerical_subprocess_seconds']=state['remaining_project_seconds']
    state['current_ulrich_geometry_task']=dict(task_id=TASK,version='1.0',status='IMPLEMENTING',
        task_limit_seconds=180,per_command_seconds=45,threads=2,workers=1,repairs_allowed=1,
        no_refitting=True,next_task_authorized=False,push_authorized=False,
        budget_amendment='workflow/work/'+TASK+'/BUDGET_AMENDMENT.json')
    state['per_task_consumption'][TASK]=dict(status='IMPLEMENTING',task_limit_seconds=180,numerical_subprocess_seconds=0,
        repair_cycles_consumed=0,test_commands=0)
    save(ROOT/'workflow/state.json',state)
    print(json.dumps(dict(task_id=TASK,verified_inputs=len(hashes),protected_files=len(protected),
        new_project_ceiling=1200,preserved_consumed_seconds=amendment['preserved_consumed_seconds'],prior_geometry_matches=[])))


if __name__=='__main__':main()
