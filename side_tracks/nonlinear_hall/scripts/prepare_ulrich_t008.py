"""Administrative preflight only: identities, exposure history, task activation."""
import csv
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
TASK='ULRICH_NLHE_T008'
WORK=ROOT/'workflow/work'/TASK
INBOX=ROOT/'workflow/inbox'/TASK


def read(p):return json.loads(p.read_text(encoding='utf-8'))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(p,v):
    p.parent.mkdir(parents=True,exist_ok=True)
    p.write_text(json.dumps(v,indent=2,allow_nan=False)+'\n',encoding='utf-8')
def frozen(p):
    r=read(p)
    digest=hashlib.sha256(json.dumps(r['payload'],sort_keys=True,separators=(',',':'),allow_nan=False).encode()).hexdigest()
    assert r['schema_version']==1 and r['kind']=='frozen_design' and digest==r['sha256'],str(p)
    return r


def main():
    if WORK.exists() or INBOX.exists():raise RuntimeError('Existing T008: inspect and reuse, never restart')
    state=read(ROOT/'workflow/state.json')
    assert TASK not in state['per_task_consumption'] and not state['unreconciled_runs']
    with (ROOT/'workflow/budget_ledger.csv').open(newline='',encoding='utf-8') as f:ledger=list(csv.DictReader(f))
    assert not [r for r in ledger if r['task_id']==TASK]
    assert {r['command_id'] for r in ledger if r['status']=='STARTED'}<={r['command_id'] for r in ledger if r['status']!='STARTED'}
    supplied=Path('D:/downloads D/ULRICH_NLHE_T008_RESERVED_SPECTRA_HANDOFF.zip')
    with zipfile.ZipFile(supplied) as z:
        prefix='ULRICH_NLHE_T008_RESERVED_SPECTRA_HANDOFF/'
        manifest=json.loads(z.read(prefix+'MANIFEST_SHA256.json'))
        for name,digest in manifest.items():assert hashlib.sha256(z.read(prefix+name)).hexdigest()==digest,name
        for name in z.namelist():
            if name.endswith('/'):continue
            assert name.startswith(prefix) and '/' not in name[len(prefix):]
            p=INBOX/name[len(prefix):];p.parent.mkdir(parents=True,exist_ok=True);p.write_bytes(z.read(name))
    cfg=read(INBOX/'INPUT_IDENTITIES.json')
    archives={'ULRICH_NLHE_T007S_CACHE_REPAIR_return.zip':'reviewed_repair_archive_sha256',
              'ULRICH_NLHE_T007S_return.zip':'original_T007S_archive_sha256',
              'ULRICH_NLHE_T006_return.zip':'original_T006_archive_sha256'}
    for name,key in archives.items():assert sha(ROOT/'workflow/outbox'/name)==cfg[key],name
    hashes=cfg['original_frozen_candidate_inputs']|cfg['T006_inputs']|cfg['protected_raw_backend_sources']
    hashes[cfg['stable_candidate_evaluator']['path']]=cfg['stable_candidate_evaluator']['sha256']
    identity=cfg['candidate_freeze'];hashes[identity['canonical_local_path']]=identity['file_sha256']
    for name,digest in hashes.items():assert sha(ROOT/name)==digest,name
    candidate=frozen(ROOT/identity['canonical_local_path'])
    assert candidate['sha256']==identity['payload_sha256']
    assert candidate['payload']['status']=='construction_informed_candidate_on_exposed_data'
    design=frozen(ROOT/'workflow/outbox/ULRICH_NLHE_T006/T006_SPECTRAL_DESIGN_FREEZE.json')
    for name in hashes:
        if name.endswith(('NUMERIC_SELECTION.json','ZERO_TRAIN_FREEZE.json')):frozen(ROOT/name)
    # Model files are directly pinned, as are the immutable internal numeric selections.
    old=ROOT/'workflow/outbox/ULRICH_NLHE_T007S';nonzero=[];zero=[]
    for a in range(11):
        group=old/'channels'/f'{a:02d}';result=read(group/'result.json')
        assert result['eligible']
        if result['zero']:
            assert result['status']=='NUMERICALLY_ZERO_CANDIDATE';zero.append(a)
        else:
            assert read(group/'model.json')==frozen(group/'NUMERIC_SELECTION.json')['payload']['model'];nonzero.append(a)
    assert len(nonzero)==8 and len(zero)==3
    with (ROOT/'workflow/outbox/ULRICH_NLHE_T006/spectral_parameters.csv').open(newline='',encoding='utf-8') as f:rows=list(csv.DictReader(f))
    assert [int(r['point_id']) for r in rows]==list(range(160))
    reserved=rows[128:]
    assert all(r['role']=='reserved_spectral_final_UNEVALUATED' for r in reserved)
    assert [r['point_id'] for r in design['payload']['spectral_rows']]==list(range(160))
    for row in reserved:
        original=design['payload']['spectral_rows'][int(row['point_id'])]
        assert row['role']==original['role']
        for name in ('xi_minus','xi_plus','center','gap','lambda','Gamma','temperature'):
            assert float(row[name])==original[name],name
    history={}
    for task in ('ULRICH_NLHE_T006','ULRICH_NLHE_T007','ULRICH_NLHE_T007S','ULRICH_NLHE_T007S_CACHE_REPAIR'):
        directory=ROOT/'workflow/outbox'/task
        for name in ('metrics.json','exposure_register.json','exposure_record.json'):
            p=directory/name
            if p.exists():history[str(p.relative_to(ROOT)).replace('\\','/')]=dict(sha256=sha(p),record=read(p))
    assert read(ROOT/'workflow/outbox/ULRICH_NLHE_T007S_CACHE_REPAIR/exposure_record.json')['reserved_predictions']==0
    assert read(ROOT/'workflow/outbox/ULRICH_NLHE_T007S/exposure_register.json')['reserved_targets_loaded']==0
    found=[]
    for root in (ROOT/'workflow/work',ROOT/'workflow/outbox'):
        for task in root.glob('ULRICH*'):
            if task.is_dir():
                for point_id in range(128,160):
                    if (task/'groups'/f'{point_id:03d}').exists():found.append(str(task/'groups'/f'{point_id:03d}'))
    assert not found,'Previously evaluated reserved group found'
    # ID 0 is the only exposed wiring control. Its input identities are included
    # before any arrays are opened, as are unchanged loader/provenance helpers.
    prior=read(ROOT/'workflow/outbox/ULRICH_NLHE_T006/MANIFEST_SHA256.json')
    for stage in ('calibration','validation'):
        rel=f'groups/000/{stage}_raw.npz';path='workflow/outbox/ULRICH_NLHE_T006/'+rel
        assert sha(ROOT/path)==prior[rel];hashes[path]=prior[rel]
    for path in ('src/qgeom/results/tensor_cache.py','src/qgeom/validation/freeze.py',
                 'src/qgeom/validation/provenance.py','src/qgeom/validation/symbolic_validation.py'):
        hashes[path]=sha(ROOT/path)
    old_tests=ROOT/'workflow/outbox/ULRICH_NLHE_T007S_CACHE_REPAIR'
    assert read(old_tests/'controls.json')['passed']
    prior_source=frozen(old_tests/'REPLAY_SOURCE_FREEZE.json')['payload']['hashes']
    assert hashes['src/qgeom/results/tensor_cache.py']==prior_source['src/qgeom/results/tensor_cache.py']
    protected={}
    for root in (ROOT/'workflow/outbox',ROOT/'src'):
        for p in root.rglob('*'):
            if p.is_file() and '__pycache__' not in p.parts:
                protected[str(p.relative_to(ROOT)).replace('\\','/')]=sha(p)
    # Preserve all prior Ulrich work events, guards, STOPs and freezes too.
    for directory in (ROOT/'workflow/work').glob('ULRICH*'):
        if directory.is_dir():
            for p in directory.rglob('*'):
                if p.is_file():protected[str(p.relative_to(ROOT)).replace('\\','/')]=sha(p)
    WORK.mkdir(parents=True)
    (WORK/'protected_evidence.json.gz').write_bytes(gzip.compress(json.dumps(protected).encode()))
    for name in ('AGENTS.md','scripts/run_framework_checks.py','workflow/state.json','workflow/budget_ledger.csv'):
        p=WORK/'before'/name;p.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(ROOT/name,p)
    save(WORK/'input_hashes.json',hashes)
    save(WORK/'exposure_preflight.json',dict(existing_T008_attempt=False,previously_exposed_reserved_ids=[],
        reserved_parameter_role='reserved_spectral_final_UNEVALUATED',unexpected_group_paths=found,
        reviewed_history=history,claim='No reserved prediction/response events or data found in supplied live task history; historical records preserved.'))
    save(WORK/'preflight.json',dict(task_id=TASK,verified_inputs=len(hashes),handoff_sha256=sha(supplied),
        candidate_file_sha256=identity['file_sha256'],candidate_payload_sha256=identity['payload_sha256'],
        model_count=len(nonzero),zero_count=len(zero),starting_cumulative_seconds=state['cumulative_numerical_subprocess_seconds'],
        remaining_project_seconds=state['remaining_project_seconds'],task_limit_seconds=15,
        executable=sys.executable,python=sys.version,versions={n:importlib.metadata.version(n) for n in ('numpy','scipy')},
        previous_schema_controls_reused=dict(path=str(old_tests/'controls.json'),sha256=sha(old_tests/'controls.json')),
        arrays_opened=False))
    save(WORK/'git_before.json',dict(head=subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT).decode().strip(),
        status=subprocess.check_output(['git','status','--short'],cwd=ROOT).decode()))
    shutil.copyfile(INBOX/'INPUT_IDENTITIES.json',ROOT/'configs'/f'{TASK}.json')
    state['state_version']+=1;state['previous_active_task_before_T008']=state['active_task_id'];state['active_task_id']=TASK
    state['authorized_task_ids'].append(TASK)
    state['current_ulrich_reserved_task']=dict(task_id=TASK,version='1.0',status='IMPLEMENTING',
        task_limit_seconds=15,per_command_seconds=8,threads=2,workers=1,repairs_allowed=1,
        permitted_ids=list(range(128,160)),no_refitting=True,push_authorized=False,next_task_authorized=False,
        source_acceptance=str(INBOX.relative_to(ROOT)).replace('\\','/')+'/PRIOR_ACCEPTANCE.md')
    state['per_task_consumption'][TASK]=dict(status='IMPLEMENTING',task_limit_seconds=15,numerical_subprocess_seconds=0,repair_cycles_consumed=0,test_commands=0)
    save(ROOT/'workflow/state.json',state)
    print(json.dumps(dict(verified_inputs=len(hashes),protected_files=len(protected),task_limit=15,reserved_previously_exposed=[])))


if __name__=='__main__':main()
