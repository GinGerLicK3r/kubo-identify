"""Administrative integrity checks and immutable T006 execution plan; stdlib only."""
import ast
import csv
import hashlib
import json
from pathlib import Path
import shutil
import zipfile
from datetime import datetime, timezone

ROOT=Path(__file__).resolve().parents[1]
WORK=ROOT/'workflow/work/Q1_2B_T006'
REVIEW=ROOT/'workflow/inbox/Q1_2B_feature_finaltest'
PREVIOUS=ROOT/'workflow/outbox/Q1_2B_T005'
ARCHIVE_HASH='ddf73a5f42da270d88255201022bd118f6604099b81f2217705e628e7adf838e'
SELECTION_HASH='8c04c93c1523cf8f651d6ea887e4efd66116d21ff2bf04a6a8b368fd8ceab4b4'
RESERVED_HASH='18d23f74f91297a2014a330f8389d2929864f0c8c5025a15bf589716d1f2f93a'

def read(p):return json.loads(p.read_text(encoding='utf-8'))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(p,v):p.write_text(json.dumps(v,indent=2,allow_nan=False)+'\n',encoding='utf-8')

def main():
    assert not (WORK/'evaluation_plan.json').exists(), 'Never replace a frozen plan'
    state=read(ROOT/'workflow/state.json');old=read(WORK/'old_file_manifest.json')
    assert state['state_version']==21 and state['active_task_id']=='Q1_2B_T005'
    assert sha(ROOT/'workflow/outbox/Q1_2B_T005_return.zip')==ARCHIVE_HASH
    assert 'ACCEPT CHECKPOINT' in (REVIEW/'Q1_2B_T005_REVIEW.md').read_text(encoding='utf-8')
    assert ARCHIVE_HASH in (REVIEW/'Q1_2B_T006.md').read_text(encoding='utf-8')
    assert sha(PREVIOUS/'SELECTION_FREEZE.json')==SELECTION_HASH
    assert sha(ROOT/'workflow/work/Q1_2B_T005/reserved_test_manifest.json')==RESERVED_HASH
    assert sha(PREVIOUS/'reserved_test_manifest.json')==RESERVED_HASH
    for incoming,local in [('SELECTION_FREEZE.json','SELECTION_FREEZE.json'),
                           ('reserved_test_manifest.json','reserved_test_manifest.json'),
                           ('Q1_2B_T005_resource_accounting.json','resource_accounting.json')]:
        assert sha(REVIEW/'prior_evidence'/incoming)==sha(PREVIOUS/local)
    with zipfile.ZipFile(ROOT/'workflow/outbox/Q1_2B_T005_return.zip') as z:
        assert z.testzip() is None
        for rel,meta in read(PREVIOUS/'MANIFEST.json')['files'].items():
            assert sha(PREVIOUS/rel)==meta['sha256'],rel
            data=z.read('Q1_2B_T005/'+rel)
            assert len(data)==meta['bytes'] and hashlib.sha256(data).hexdigest()==meta['sha256']
    for live,saved in [('state.json','state_after.json'),('budget_ledger.csv','budget_ledger_after.csv')]:
        assert (ROOT/'workflow'/live).read_bytes()==(PREVIOUS/saved).read_bytes()
    with (ROOT/'workflow/budget_ledger.csv').open(newline='',encoding='utf-8') as f:rows=list(csv.DictReader(f))
    assert not any(r['task_id']=='Q1_2B_T006' for r in rows)
    assert {r['command_id'] for r in rows if r['status']=='STARTED'}=={r['command_id'] for r in rows if r['status']!='STARTED'}
    assert not state['unreconciled_runs'] and not list((ROOT/'workflow/work').rglob('runner.lock'))
    assert not list(WORK.glob('science-*')) and not (ROOT/'workflow/outbox/Q1_2B_T006').exists()
    assert state['branches']['Q1_2B']['reserved_test_status']=='UNTOUCHED'
    previous_metrics=read(PREVIOUS/'metrics.json');audit=read(PREVIOUS/'call_audit.json')
    assert previous_metrics['reserved_evaluations']==audit['reserved_evaluations']==0
    assert all(c['case_id'] not in ('H7','H8') for c in audit['numerical_case_access'])
    prior_hits=[p for p in old['files'] if 'Q1_2B_T006' in p]
    assert not prior_hits,prior_hits
    selection=read(PREVIOUS/'SELECTION_FREEZE.json');reserved=read(PREVIOUS/'reserved_test_manifest.json')
    assert selection['status']=='SELECTED' and selection['E0']==1
    assert selection['reserved_manifest_sha256']==RESERVED_HASH
    assert [p['case_id'] for p in reserved['models']]==['H7','H8']
    cfg=dict(task_id='Q1_2B_T006',version='1.0',N=256,E0=1,models=reserved['models'],
        freeze_path='workflow/outbox/Q1_2B_T005/SELECTION_FREEZE.json',selection_sha256=SELECTION_HASH,
        reserved_path='workflow/work/Q1_2B_T005/reserved_test_manifest.json',reserved_sha256=RESERVED_HASH,
        previous_archive_sha256=ARCHIVE_HASH,features=selection['features'],
        selected_support=selection['selected']['support'],
        predictors=dict(primary=selection['selected']['beta'],full_OLS=selection['full_OLS']['beta'],
            selected_Ridge=selection['ridge_path'][selection['selected_ridge_index']]['beta']),
        selected_ridge_index=selection['selected_ridge_index'],
        grid_schema='k[j]=-pi+2*pi*j/256; j=0,...,255; axis0=x, axis1=y; indexing=ij; C-order',
        units=dict(e=1,hbar=1,a_lattice=1,mu=0,temperature=0),witness_indices=[[128,128],[192,128],[128,192],[192,192]],
        tolerances=dict(algebra=1e-10,geometry_relative=.0075,geometry_near_zero_analytic_rms=1e-12,
            geometry_absolute_rms=1e-10,geometry_absolute_max=1e-10),
        primary_rule=dict(per_case_relative_l2_limit=.01,success='Both H7 and H8 strictly below limit',
            aggregate='sqrt(mean(per-case relative_l2 squared))',all_grid_points=True),
        ordering=['verify frozen inputs and accepted files','durable exposure event for BOTH H7 and H8',
            'primary H7 and H8 predictions persisted and hashed; provisional pending numerical QA',
            'post-prediction analytical geometry quality checks for both cases',
            'interpret fixed primary criterion; a negative result stops without further diagnostics',
            'source and exact stored secondary predictions; no effect on primary decision'],
        adapter='Temporarily set only ALLOWED globals in accepted model and geometry modules to (H7,H8), restore in finally; no file/formula changes.',
        limits=dict(task_seconds=45,command_seconds=30,project_seconds=600,repair_cycles=1,
            repair_scope='administrative only; scientific change after exposure requires STOP/HOLD',workers=1,threads=2,
            memory_bytes=2*1024**3,archive_bytes=6*1024**2,incremental_bytes=8*1024**2,project_bytes=128*1024**2))
    save(ROOT/'configs/Q1_2B_T006.json',cfg)
    mutable=['AGENTS.md','README.md','scripts/run_task.py','workflow/state.json','workflow/budget_ledger.csv']
    for rel,meta in old['files'].items():
        if rel not in mutable:assert sha(ROOT/rel)==meta['sha256'],rel
    names=('q1_finaltest','q1_discovery_model','q1_discovery_geometry','q1_discovery_post','q1_kernel','q1_geometry',
           'q1_transfer','q1_transfer_model','q1_transfer_diagnostic','geometry','physics','__init__')
    paths=['src/qgeom/'+n+'.py' for n in names]+['tests/test_q1_finaltest.py','scripts/run_task.py','scripts/run_cp1.py','pyproject.toml']
    for rel in paths+['scripts/prepare_q1_finaltest.py','scripts/package_q1_finaltest.py']:
        if rel.endswith('.py'):ast.parse((ROOT/rel).read_text(encoding='utf-8'),filename=rel)
    inputs=['configs/Q1_2B_T006.json','workflow/inbox/Q1_2B_T006.md',cfg['freeze_path'],cfg['reserved_path'],
            'workflow/outbox/Q1_2B_T005_return.zip','workflow/work/Q1_2B_T006/old_file_manifest.json',
            'workflow/work/Q1_2B_T006/incoming_manifest.json']
    inputs += [p.relative_to(ROOT).as_posix() for p in REVIEW.rglob('*') if p.is_file()]
    inputs += ['workflow/inbox/Q1_2B_restart/'+n for n in ('SOURCE_CONTRACT.md','SCOPE_AMENDMENT.md','ANALYTIC_NOTES.md','source/Non_uniform_Hall_conductivity_and_hydrodynamics.pdf')]
    current=sum(p.stat().st_size for p in ROOT.rglob('*') if p.is_file() and '.git' not in p.parts)
    assert current+6*1024**2<cfg['limits']['project_bytes']
    plan=dict(task_id='Q1_2B_T006',frozen_utc=datetime.now(timezone.utc).isoformat(),config=cfg,
        code_sha256={p:sha(ROOT/p) for p in paths},input_sha256={p:sha(ROOT/p) for p in inputs},
        protected_scientific_files={p:v['sha256'] for p,v in old['files'].items() if p.startswith(('src/','tests/','configs/'))},
        mutable_old_paths=mutable,baseline_project_bytes=old['total_bytes'],preflight_bytes=current,
        prior_attempt_search=dict(local_T006_paths=prior_hits,T005_reserved_evaluations=0,live_reserved_status='UNTOUCHED'),
        source_awareness='Source is supplied context. Frozen predictions use only original T005 coefficients and numerical FD features; source diagnostics follow persistence of both primary results.',
        administrative_note='Initial archive extraction succeeded; a subsequent console display used the Windows default text codec and failed. No numerical process or exposure occurred. UTF-8 reads used thereafter.',
        thread_environment={k:'2' for k in ('OMP_NUM_THREADS','OMP_THREAD_LIMIT','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS','NUMEXPR_NUM_THREADS','BLIS_NUM_THREADS')})
    save(WORK/'evaluation_plan.json',plan)
    (WORK/'evaluation_plan.sha256').write_text(sha(WORK/'evaluation_plan.json')+'\n',encoding='utf-8')
    for rel in paths+['configs/Q1_2B_T006.json']:
        dst=WORK/'executed_source'/rel;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(ROOT/rel,dst)
    acceptance='workflow/inbox/Q1_2B_feature_finaltest/Q1_2B_T005_REVIEW.md'
    state['per_task_consumption']['Q1_2B_T005']['status']='ACCEPTED_CLOSED'
    state['measured_evidence_by_task']['Q1_2B_T005']['scientifically_accepted']=True
    state['accepted_scientific_facts'].append(dict(branch='Q1_2B',stage=5,task_id='Q1_2B_T005',
        scope='Feature identification on H1-H6 within the fixed 12-column library only.',review_path=acceptance))
    state['decision_history'].append(dict(date='2026-10-15',actor='online_scientific_advisor',decision='ACCEPT_Q1_2B_T005_FIXED_LIBRARY_SCOPE',review_path=acceptance))
    state['decision_history'].append(dict(date='2026-10-15',actor='Wen',decision='AUTHORIZE_Q1_2B_T006_V1.0_ONLY',
        source='User supplied Q1_2B_feature_finaltest.zip and requested: implement this.',
        ticket_sha256=sha(ROOT/'workflow/inbox/Q1_2B_T006.md'),limits=cfg['limits']))
    state['authorized_task_ids'].append('Q1_2B_T006')
    state.update(state_version=22,active_task_id='Q1_2B_T006',scientific_status='AUTHORIZED_NOT_RUN')
    state['per_task_consumption']['Q1_2B_T006']=dict(numerical_subprocess_seconds=0.,scientific_attempts=0,
        repair_cycles_consumed=0,repair_cycles_remaining=1,task_limit_seconds=45,command_limit_seconds=30,
        repair_cycle_limit=1,remaining_seconds=min(45,600-state['cumulative_numerical_subprocess_seconds']),status='AUTHORIZED_NOT_RUN')
    state['branches']['Q1_2B'].update(status='AUTHORIZED_NOT_RUN',active_task_id='Q1_2B_T006',accepted_stages=[1,2,3,4,5],pending_review=None,
        unresolved_issues=['Only the frozen H7/H8 final test is authorized; no refitting or later work.'])
    state['current_summary']='T005 accepted within fixed-library H1-H6 scope. T006 frozen H7/H8 final test authorized, not yet exposed.'
    state['unresolved_questions']=[q for q in state['unresolved_questions'] if not q.startswith('Online review of Q1_2B_T005')]
    state['unresolved_questions'].append('Q1_2B_T006 final test pending; no later task authorized.')
    save(ROOT/'workflow/state.json',state);shutil.copyfile(ROOT/'workflow/state.json',WORK/'authorized_state.json')
    print(json.dumps(dict(state_version=22,plan_sha256=sha(WORK/'evaluation_plan.json'),prior_hashes_verified=True,preflight_bytes=current),indent=2))

if __name__=='__main__':main()
