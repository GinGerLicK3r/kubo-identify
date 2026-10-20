"""T001R administrative I/O, immutable provenance, and return packaging only."""
from pathlib import Path
import csv
import gzip
import hashlib
import json
import shutil
import subprocess
import sys
import zipfile
from datetime import datetime,timezone

ROOT=Path(__file__).resolve().parents[1]
TASK='QGEOM_NLOM_T001R'
WORK=ROOT/'workflow/work'/TASK
INBOX=ROOT/'workflow/inbox'/TASK
PRIOR=ROOT/'workflow/outbox/QGEOM_BASELINE_NLOM_T001'
OUT=ROOT/'workflow/outbox'/TASK
def utc():return datetime.now(timezone.utc).isoformat()
def read(p):return json.loads(p.read_text(encoding='utf-8'))
def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def save(p,v):
    p.parent.mkdir(parents=True,exist_ok=True);p.write_text(json.dumps(v,indent=2)+'\n',encoding='utf-8')
def git(*args):return subprocess.check_output(['git',*args],cwd=ROOT).decode('utf-8')

def preflight():
    s=read(ROOT/'workflow/state.json')
    if TASK in s['per_task_consumption'] or WORK.exists() or OUT.exists():raise RuntimeError('Existing attempt; reuse and reconcile instead')
    WORK.mkdir(parents=True);INBOX.mkdir(parents=True)
    path=Path('D:/downloads D/QGEOM_NLOM_T001R_SYMMETRY_HANDOFF.zip')
    with zipfile.ZipFile(path) as z:
        for name in z.namelist():
            if name.endswith('/'):continue
            rel=Path(*Path(name).parts[1:]);dest=(INBOX/rel).resolve()
            if not dest.is_relative_to(INBOX.resolve()):raise ValueError('Unsafe archive path')
            dest.parent.mkdir(parents=True,exist_ok=True);dest.write_bytes(z.read(name))
    for name,identity in read(INBOX/'REVIEW_MANIFEST.json').items():
        assert sha(INBOX/name)==identity['sha256'] and (INBOX/name).stat().st_size==identity['bytes']
    identities=read(INBOX/'INPUT_IDENTITIES.json');checked={}
    archive=ROOT/'workflow/outbox/QGEOM_BASELINE_NLOM_T001_return.zip'
    assert sha(archive)==identities['prior_return_sha256']
    assert read(PRIOR/'CONSTRUCTION_FREEZE.json')['sha256']==identities['prior_construction_payload_hash']
    assert sha(ROOT/'configs/QGEOM_BASELINE_NLOM_T001.json')==identities['prior_configuration_sha256']
    for rel,digest in identities['unchanged_generic_sources'].items():
        assert sha(ROOT/rel)==digest,rel;checked[rel]=digest
    for rel,identity in read(PRIOR/'MANIFEST_SHA256.json')['files'].items():
        assert sha(PRIOR/rel)==identity['sha256'],rel
    assert git('branch','--show-current').strip()=='research/nonlinear-orbital-magnetization'
    assert git('rev-parse','baseline-ulrich-t009-validated^{}').strip()=='50b73ee6bb3c9f664af9e5172c5c0fd0161c2220'
    assert not git('diff','--name-only') and not git('diff','--cached','--name-only')
    untracked=git('ls-files','--others','--exclude-standard').splitlines()
    unexpected=[p for p in untracked if p.startswith(('src/','tests/','scripts/','configs/','docs/')) and p!='scripts/nlom_revision_admin.py']
    if unexpected:raise RuntimeError('Unexplained source paths: '+repr(unexpected))
    for name,args in [('status.txt',('status','--porcelain=v1','--untracked-files=all')),
                      ('unstaged.patch',('diff',)),('staged.patch',('diff','--cached'))]:
        p=WORK/'before'/name;p.parent.mkdir(parents=True,exist_ok=True);p.write_text(git(*args),encoding='utf-8')
    save(WORK/'before/git.json',dict(branch=git('branch','--show-current').strip(),head=git('rev-parse','HEAD').strip(),
         tag_object=git('rev-parse','baseline-ulrich-t009-validated').strip(),remote=git('remote','-v'),utc=utc()))
    for rel in ['AGENTS.md','workflow/state.json','workflow/budget_ledger.csv','scripts/run_framework_checks.py',
                'src/qgeom/benchmarks/nonlinear_orbital_magnetization/models.py','src/qgeom/benchmarks/nonlinear_orbital_magnetization/run.py']:
        p=WORK/'before'/rel;p.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(ROOT/rel,p)
    protected={p.relative_to(ROOT).as_posix():sha(p) for base in [PRIOR,ROOT/'workflow/work/QGEOM_BASELINE_NLOM_T001',ROOT/'src']
               for p in base.rglob('*') if p.is_file() and '__pycache__' not in p.parts}
    # Only benchmark orchestration/model parameters may change; preserve their exact before snapshots.
    for p in ['src/qgeom/benchmarks/nonlinear_orbital_magnetization/models.py','src/qgeom/benchmarks/nonlinear_orbital_magnetization/run.py']:
        protected.pop(p)
    protected[archive.relative_to(ROOT).as_posix()]=sha(archive)
    with gzip.open(WORK/'protected_before.json.gz','wt',encoding='utf-8') as f:json.dump(protected,f,sort_keys=True)
    save(WORK/'preflight.json',dict(status='PASS',utc=utc(),handoff_sha256=sha(path),prior_zip_sha256=sha(archive),
         prior_STOP=read(PRIOR/'STOP.json'),prior_prediction_authorizes_floquet=False,protected_files=len(protected),
         generic_identities=checked,prior_results_reused=True,existing_revision_attempt=False))
    shutil.copyfile(INBOX/'CALIBRATION_NLOM_T001R.json',ROOT/'configs'/f'{TASK}.json')
    s['authorized_task_ids'].append(TASK);s['active_task_id']=TASK;s['scientific_status']='IMPLEMENTING';s['state_version']+=1
    s['per_task_consumption'][TASK]=dict(status='IMPLEMENTING',numerical_subprocess_seconds=0.,task_limit_seconds=150,
        command_limit_seconds=45,repair_cycles_consumed=0,repair_cycles_limit=1,test_commands=0)
    s['current_nlom_revision_task']=dict(task_id=TASK,version='1.0',starting_cumulative_seconds=s['cumulative_numerical_subprocess_seconds'],
        handoff_sha256=sha(path),prior_task_status_preserved='INCONCLUSIVE_ZERO_SIGNAL',
        information_regime='source_symmetry_diagnosis_no_final_geometric_answer',accepted_by_advisor=False)
    save(ROOT/'workflow/state.json',s)
    p=ROOT/'AGENTS.md';p.write_text('## Authorized QGEOM_NLOM_T001R symmetry calibration\n\n'
       'The user forwarded T001R v1.0. Stay on research/nonlinear-orbital-magnetization.\n'
       'Use saved original arrays for the null-symmetry audit, then only the fixed\n'
       'signed scalar hopping, 48 cases, and gated 36-solve Floquet schedule.\n'
       'Read current_nlom_revision_task and workflow/inbox/QGEOM_NLOM_T001R.\n'
       'Use the accounted runner: 150 task seconds, 45 per command, unchanged\n'
       '1200 project ceiling; starting use 949.9917683001678 seconds. Two threads,\n'
       'one worker, one diagnosed repair. Preserve old STOPs, baseline tag and\n'
       'generic solvers. No agents, installs, parameter search, ML, bulk response,\n'
       'push or next task. Local scoped commits are authorized.\n\n'+p.read_text(encoding='utf-8'),encoding='utf-8')
    print('Prior identities verified; revision activated without resetting budgets')

def freeze():
    sys.path.insert(0,str(ROOT/'src'))
    from qgeom.validation.freeze import freeze_record
    paths=list((ROOT/'src').rglob('*.py'))+[ROOT/'scripts/run_framework_checks.py',ROOT/'tests/test_nlom_revision.py',
        ROOT/'configs'/f'{TASK}.json',ROOT/'docs/research/nlom/SYMMETRY_REVISION_DERIVATION.md']
    hashes={p.relative_to(ROOT).as_posix():sha(p) for p in paths}
    for rel in hashes:
        dest=WORK/'source_frozen'/rel;dest.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(ROOT/rel,dest)
    freeze_record(WORK/'CONSTRUCTION_FREEZE.json',dict(task_id=TASK,created_utc=utc(),source_sha256=hashes,
        configuration_sha256=sha(ROOT/'configs'/f'{TASK}.json'),git_commit=git('rev-parse','HEAD').strip(),
        handoff_sha256=read(WORK/'preflight.json')['handoff_sha256'],
        original_saved_inputs={p.relative_to(PRIOR).as_posix():sha(p) for p in PRIOR.glob('*.npz')},
        stages=['null_saved_array_symmetry','four_signed_models_operator_controls','focused_mock_and_saved_controls',
                '48_primary_and_signed_symmetry','nonvacuity_at_fixed_reference_setting','36_floquet_if_authorized'],
        scientific_settings='Exactly forwarded v1.0; no new geometric answer; original generic solvers unchanged'))
    print('Revision construction frozen before saved-data checks and new calculations')

def preservation():
    with gzip.open(WORK/'protected_before.json.gz','rt',encoding='utf-8') as f:protected=json.load(f)
    changed=[p for p,h in protected.items() if not (ROOT/p).is_file() or sha(ROOT/p)!=h]
    save(WORK/'preservation.json',dict(passed=not changed,changed=changed,files=len(protected),utc=utc()))
    assert not changed,changed
    print('Protected prior evidence and generic scientific sources unchanged:',len(protected))

if __name__=='__main__':
    {'preflight':preflight,'freeze':freeze,'preservation':preservation}[sys.argv[1]]()
