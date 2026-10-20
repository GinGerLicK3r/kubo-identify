"""Read-only identity checks and new-task activation; no numerical imports."""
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
TASK='ULRICH_NLHE_T007S_CACHE_REPAIR'
WORK=ROOT/'workflow/work'/TASK
INBOX=ROOT/'workflow/inbox'/TASK
OLD=ROOT/'workflow/outbox/ULRICH_NLHE_T007S'
TABLE=ROOT/'workflow/outbox/ULRICH_NLHE_T006'


def read(p):return json.loads(p.read_text(encoding='utf-8'))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(p,v):
    p.parent.mkdir(parents=True,exist_ok=True)
    p.write_text(json.dumps(v,indent=2,allow_nan=False)+'\n',encoding='utf-8')


def main():
    if WORK.exists() or INBOX.exists():raise RuntimeError('Existing attempt: inspect and reuse')
    state=read(ROOT/'workflow/state.json')
    assert TASK not in state['per_task_consumption'] and not state['unreconciled_runs']
    with (ROOT/'workflow/budget_ledger.csv').open(newline='',encoding='utf-8') as f:rows=list(csv.DictReader(f))
    assert {r['command_id'] for r in rows if r['status']=='STARTED'}<={r['command_id'] for r in rows if r['status']!='STARTED'}
    supplied=Path('D:/downloads D/ULRICH_NLHE_T007S_CACHE_REPAIR_HANDOFF.zip')
    with zipfile.ZipFile(supplied) as z:
        prefix=TASK+'_HANDOFF/'
        manifest=json.loads(z.read(prefix+'MANIFEST_SHA256.json'))
        for name,digest in manifest.items():assert hashlib.sha256(z.read(prefix+name)).hexdigest()==digest,name
        for name in z.namelist():
            if name.endswith('/'):continue
            assert name.startswith(prefix) and '/' not in name[len(prefix):]
            p=INBOX/name[len(prefix):];p.parent.mkdir(parents=True,exist_ok=True);p.write_bytes(z.read(name))
    cfg=read(INBOX/'INPUT_IDENTITIES_AND_CONFIG.json')
    assert cfg['original_exposed_ids']==list(range(128)) and cfg['reserved_ids_remain_closed']==list(range(128,160))
    assert sha(OLD.with_name('ULRICH_NLHE_T007S_return.zip'))==cfg['source_return_sha256']
    assert sha(TABLE.with_name('ULRICH_NLHE_T006_return.zip'))==cfg['t006_archive_sha256']
    with zipfile.ZipFile(TABLE.with_name('ULRICH_NLHE_T006_return.zip')) as z:
        assert z.read('MANIFEST_SHA256.json')==(TABLE/'MANIFEST_SHA256.json').read_bytes()
    with zipfile.ZipFile(OLD.with_name('ULRICH_NLHE_T007S_return.zip')) as z:
        assert z.read('MANIFEST_SHA256.json')==(OLD/'MANIFEST_SHA256.json').read_bytes()
    tmanifest=read(TABLE/'MANIFEST_SHA256.json');smanifest=read(OLD/'MANIFEST_SHA256.json')
    hashes={}
    def identity(p,expected):
        digest=sha(p);assert digest==expected,str(p)
        hashes[str(p.relative_to(ROOT)).replace('\\','/')]=digest
    for name,digest in cfg['candidate_file_sha256'].items():
        assert smanifest[name]==digest
        identity(OLD/name,digest)
    for name,key in [('SPECTRAL_FACTOR_FREEZE.json','original_factor_freeze_file_sha256'),('SEARCH_SCHEDULE_FREEZE.json','original_search_schedule_file_sha256')]:
        identity(OLD/name,cfg[key])
    for name in ('SOURCE_FREEZE.json','RAW_CONSTRUCTION_DECLARATION.json','INFORMATION_REGIME.json','controls.json','metrics.json'):
        identity(OLD/name,smanifest[name])
    for name in ('coefficient_table.csv','feature_reconstruction.json','base_features.npz'):
        identity(TABLE/name,tmanifest[name])
    diagnosis=read(OLD/'RAW_CACHE_LAYOUT_DIAGNOSIS.json')['actual_saved_inputs']
    assert diagnosis==cfg['raw_cache_identities']
    for row in cfg['raw_cache_identities']:
        assert type(row['point_id']) is int and 0<=row['point_id']<128 and row['stage'] in ('calibration','validation')
        expected=f"workflow/outbox/ULRICH_NLHE_T006/groups/{row['point_id']:03d}/{row['stage']}_raw.npz"
        assert row['path']==expected
        member=f"groups/{row['point_id']:03d}/{row['stage']}_raw.npz"
        assert tmanifest[member]==row['sha256'] and (ROOT/expected).stat().st_size==row['bytes']
        identity(ROOT/expected,row['sha256'])
    assert len({(r['point_id'],r['stage']) for r in cfg['raw_cache_identities']})==256
    # Snapshot all prior evidence and all existing scientific source. New files
    # will be additions; the stopped original adapter is deliberately untouched.
    protected={}
    for root in [ROOT/'workflow/outbox',ROOT/'workflow/work/ULRICH_NLHE_T007S_STRUCTURED_SPECTRAL',ROOT/'src']:
        for p in root.rglob('*'):
            if p.is_file() and '__pycache__' not in p.parts:
                protected[str(p.relative_to(ROOT)).replace('\\','/')]=sha(p)
    WORK.mkdir(parents=True)
    (WORK/'protected_evidence.json.gz').write_bytes(gzip.compress(json.dumps(protected).encode()))
    for name in ('AGENTS.md','scripts/run_framework_checks.py','workflow/state.json','workflow/budget_ledger.csv'):
        p=WORK/'before'/name;p.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(ROOT/name,p)
    save(WORK/'input_hashes.json',hashes)
    save(WORK/'raw_cache_identities.json',cfg['raw_cache_identities'])
    save(WORK/'preflight.json',dict(task_id=TASK,existing_attempt=False,hashes_verified=len(hashes),
        archive_hashes=dict(T007S=cfg['source_return_sha256'],T006=cfg['t006_archive_sha256'],handoff=sha(supplied)),
        cumulative_seconds=state['cumulative_numerical_subprocess_seconds'],project_remaining_seconds=state['remaining_project_seconds'],
        effective_task_limit_seconds=min(12,state['remaining_project_seconds']),arrays_opened=False,
        executable=sys.executable,python=sys.version,installed_versions={n:importlib.metadata.version(n) for n in ('numpy','scipy')},
        immutable_old_stop=sha(ROOT/'workflow/work/ULRICH_NLHE_T007S_STRUCTURED_SPECTRAL/STOP.json')))
    save(WORK/'git_before.json',dict(head=subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT).decode().strip(),
        status=subprocess.check_output(['git','status','--short'],cwd=ROOT).decode()))
    shutil.copyfile(INBOX/'INPUT_IDENTITIES_AND_CONFIG.json',ROOT/'configs'/f'{TASK}.json')
    state['state_version']+=1;state['previous_active_task_before_cache_repair']=state['active_task_id'];state['active_task_id']=TASK
    state['authorized_task_ids'].append(TASK)
    state['current_ulrich_cache_repair_task']=dict(task_id=TASK,version='1.0',status='IMPLEMENTING',
        task_limit_seconds=12,per_command_seconds=8,threads=2,workers=1,repairs_allowed=1,
        no_refitting=True,no_new_physics=True,reserved_closed=True,push_authorized=False,next_task_authorized=False)
    state['per_task_consumption'][TASK]=dict(status='IMPLEMENTING',task_limit_seconds=12,numerical_subprocess_seconds=0,repair_cycles_consumed=0,test_commands=0)
    save(ROOT/'workflow/state.json',state)
    print(json.dumps(dict(verified_inputs=len(hashes),protected_files=len(protected),task_limit=12)))


if __name__=='__main__':main()
