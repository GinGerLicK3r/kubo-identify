"""Administrative T005 configuration, reserved manifest and execution freeze."""
import ast
import csv
import hashlib
import json
from pathlib import Path
import shutil
from datetime import datetime,timezone

ROOT=Path(__file__).resolve().parents[1];WORK=ROOT/'workflow/work/Q1_2B_T005';REVIEW=ROOT/'workflow/inbox/Q1_2B_feature_discovery'
def read(p):return json.loads(p.read_text(encoding='utf-8'))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(p,v):p.write_text(json.dumps(v,indent=2)+'\n',encoding='utf-8')


def main():
    assert not (WORK/'evaluation_plan.json').exists(),'Never replace a frozen plan'
    state=read(ROOT/'workflow/state.json');old=read(WORK/'old_file_manifest.json')
    assert state['state_version']==19 and state['active_task_id']=='Q1_2B_T004'
    prior_hash='cd90648adfc158b06a6f9f2da29c0eae87c10eac771e32543a536adbd49ab588'
    assert prior_hash in (REVIEW/'Q1_2B_T004_ACCEPTANCE.md').read_text(encoding='utf-8')
    assert sha(ROOT/'workflow/outbox/Q1_2B_T004_return.zip')==prior_hash
    for name in ('state.json','budget_ledger.csv'):
        assert (ROOT/'workflow'/name).read_bytes()==(ROOT/'workflow/outbox/Q1_2B_T004'/name.replace('.json','_after.json').replace('.csv','_after.csv')).read_bytes()
    for stem,filename in [('FIT_FREEZE_N256','FIT_FREEZE_N256.json'),('resource_accounting','resource_accounting.json')]:
        assert sha(REVIEW/f'prior_evidence/Q1_2B_T004_{stem}.json')==sha(ROOT/'workflow/outbox/Q1_2B_T004'/filename)
    packet=ROOT/'workflow/outbox/Q1_2B_T004'
    for rel,meta in read(packet/'MANIFEST.json')['files'].items():assert sha(packet/rel)==meta['sha256'],rel
    with (ROOT/'workflow/budget_ledger.csv').open(newline='',encoding='utf-8') as f:rows=list(csv.DictReader(f))
    assert not any(r['task_id']=='Q1_2B_T005' for r in rows)
    assert {r['command_id'] for r in rows if r['status']=='STARTED'}=={r['command_id'] for r in rows if r['status']!='STARTED'}
    assert not state['unreconciled_runs'] and not list(WORK.glob('science-*'))
    names=['s','tx','ty','u','v','m','zx','zy','zm','a','b','c']
    table=[
        [.85,.90,1.10,.15,-.10,3.35,.90,.75,.20,.16,-.11,.08],
        [1.10,1.15,.85,-.18,.12,3.50,.80,1.00,-.25,-.12,.15,.10],
        [.95,.80,1.20,.20,.18,3.80,1.00,.70,.30,.10,.14,-.09],
        [1.20,1.05,.95,-.12,-.16,3.20,.75,.80,.15,.14,.09,.11],
        [.90,1.20,.90,.10,.22,3.60,.95,.85,-.20,.13,-.16,.07],
        [1.15,.85,1.15,-.22,.08,3.90,.70,1.05,.25,-.15,.12,.09],
        [1.00,1.10,.80,.17,-.20,3.45,.85,.90,.18,.11,.17,-.08],
        [1.05,.90,1.20,-.14,.15,3.75,1.05,.75,-.22,-.13,-.10,.12]]
    models=[dict(case_id=f'H{i+1}',**dict(zip(names,row))) for i,row in enumerate(table)]
    # Only the manifest-writing administrative path sees reserved parameters.
    reserved=dict(task_id='Q1_2B_T005',status='RESERVED_UNTOUCHED',models=models[6:],
        prohibited_paths=['solver','cache lookup','feature construction','source diagnostic','fitting'],
        authorization='Separate later ticket required; zero H7/H8 evaluation in T005')
    save(WORK/'reserved_test_manifest.json',reserved)
    (WORK/'reserved_test_manifest.sha256').write_text(sha(WORK/'reserved_test_manifest.json')+'\n',encoding='utf-8')
    features=[dict(index=3*i+j,name=block+'_'+suffix,definition=f'({weight})*({base})')
        for i,(block,base) in enumerate([('Mx','(Sx/E0)*gxy_FD'),('My','(Sy/E0)*gxx_FD'),('Dx','Dx(gxy_FD)'),('Dy','Dy(gxx_FD)')])
        for j,(suffix,weight) in enumerate([('m1','E0/gap'),('0','1'),('p1','gap/E0')])]
    cfg=dict(task_id='Q1_2B_T005',version='1.0',N=256,E0=1,models=models[:6],
        splits=dict(training=['H1','H2','H3','H4'],validation=['H5','H6'],reserved_ids=['H7','H8']),
        features=features,grid_schema='k[j]=-pi+2*pi*j/256; j=0,...,255; axis0=x, axis1=y; indexing=ij; C-order',
        units=dict(e=1,hbar=1,a_lattice=1,mu=0,temperature=0),witness_indices=[[128,128],[192,128],[128,192],[192,192]],
        tolerances=dict(algebra=1e-10,geometry_relative=0.0075,geometry_near_zero_analytic_rms=1e-12,
            geometry_absolute_rms=1e-10,geometry_absolute_max=1e-10,source_analytic=1e-10,
            rank_rcond=1e-12,scaled_condition_limit=1e6,stationarity=1e-10),
        scaling='training-only per-column RMS, no centering, no target scaling, no intercept',
        ridge=dict(objective='||y-Z b||^2/(2M)+lambda*||b||^2/2',lambda_ref='trace(Z.T@Z/M)/12, training-only dimensionless curvature',relative_penalties=[10.**k for k in range(-8,3)]),
        lasso=dict(objective='||y-Z b||^2/(2M)+lambda*||b||_1',lambda_rule='max(abs(Z.T@y))/M * 10**(-5*r/30), r=0,...,30',count=31,
            kkt_normalized_tolerance=1e-9,kkt_denominator='max(lambda_max,lambda,1e-30)',max_sweeps=20000,polish_every=5,
            algorithm='deterministic cyclic Gram coordinate descent, warm starts descending lambda, same-orthant active-set acceleration with objective decrease; exact nonzero support, no threshold pruning'),
        selection=dict(per_validation_relative_l2_limit=0.01,tie_tolerance=1e-12,
            rule='minimum cardinality; minimum equal-Hamiltonian validation RMS; aggregate tie within 1e-12 prefers support first reached at larger lambda'),
        limits=dict(task_seconds=120,command_seconds=45,project_seconds=600,repair_cycles=1,workers=1,threads=2,
            base_solves=6,matrix_samples=393216,shifted_solves=0,full_ols=1,ridge_fits=11,lasso_problems=31,
            memory_advisory_bytes=2147483648,archive_bytes=6291456,incremental_bytes=10485760,project_bytes=125829120),
        storage='Full arrays transient RAM only; sufficient statistics, scalar metrics and four witnesses per evaluated case persist',
        source_policy='No source mapping passed to fitter/selector; post-source module imported only after selection file is persisted and hashed')
    cfgpath=ROOT/'configs/Q1_2B_T005.json';assert not cfgpath.exists();save(cfgpath,cfg)
    save(WORK/'feature_manifest.json',dict(E0=1,columns=features))
    save(WORK/'hamiltonian_split_manifest.json',dict(models=models[:6],splits=cfg['splits'],reserved_manifest_sha256=sha(WORK/'reserved_test_manifest.json')))
    mutable=['AGENTS.md','README.md','scripts/run_task.py','workflow/state.json','workflow/budget_ledger.csv']
    for rel,meta in old['files'].items():
        if rel not in mutable:assert sha(ROOT/rel)==meta['sha256'],rel
    paths=['src/qgeom/'+n+'.py' for n in ('q1_discovery_model','q1_discovery_geometry','q1_discovery_fit','q1_discovery_post','q1_discovery','q1_kernel','q1_geometry','q1_transfer','q1_transfer_model','q1_transfer_diagnostic','geometry','physics','__init__')]
    paths+=['tests/test_q1_discovery.py','scripts/run_task.py','scripts/run_cp1.py','pyproject.toml']
    for rel in paths:
        if rel.endswith('.py'):ast.parse((ROOT/rel).read_text(encoding='utf-8'),filename=rel)
    inputs=['configs/Q1_2B_T005.json','workflow/inbox/Q1_2B_T005.md','workflow/work/Q1_2B_T005/old_file_manifest.json',
        'workflow/work/Q1_2B_T005/incoming_manifest.json','workflow/work/Q1_2B_T005/reserved_test_manifest.json',
        'workflow/work/Q1_2B_T005/feature_manifest.json','workflow/work/Q1_2B_T005/hamiltonian_split_manifest.json']
    inputs += [p.relative_to(ROOT).as_posix() for p in REVIEW.rglob('*') if p.is_file()]
    inputs += ['workflow/inbox/Q1_2B_restart/'+n for n in ('SOURCE_CONTRACT.md','SCOPE_AMENDMENT.md','ANALYTIC_NOTES.md','source/Non_uniform_Hall_conductivity_and_hydrodynamics.pdf')]
    current=sum(p.stat().st_size for p in ROOT.rglob('*') if p.is_file() and '.git' not in p.parts and '__pycache__' not in p.parts)
    assert current+5*1024**2<cfg['limits']['project_bytes']
    plan=dict(task_id='Q1_2B_T005',frozen_utc=datetime.now(timezone.utc).isoformat(),config=cfg,
        code_sha256={p:sha(ROOT/p) for p in paths},input_sha256={p:sha(ROOT/p) for p in inputs},
        protected_scientific_files={p:v['sha256'] for p,v in old['files'].items() if p.startswith(('src/','tests/','configs/'))},
        mutable_old_paths=mutable,baseline_project_bytes=old['total_bytes'],preflight_bytes=current,
        reserved_manifest_sha256=sha(WORK/'reserved_test_manifest.json'),prior_attempt_search=old['prior_attempt_search'],
        source_awareness='Source expression is supplied context; blindness means algorithmic selection excludes source information, not that the implementer never saw the manuscript.',
        thread_environment={k:'2' for k in ('OMP_NUM_THREADS','OMP_THREAD_LIMIT','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS','NUMEXPR_NUM_THREADS','BLIS_NUM_THREADS')})
    save(WORK/'evaluation_plan.json',plan);(WORK/'evaluation_plan.sha256').write_text(sha(WORK/'evaluation_plan.json')+'\n',encoding='utf-8')
    for rel in paths+['configs/Q1_2B_T005.json']:
        dst=WORK/'executed_source'/rel;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(ROOT/rel,dst)
    acceptance='workflow/inbox/Q1_2B_feature_discovery/Q1_2B_T004_ACCEPTANCE.md'
    state['per_task_consumption']['Q1_2B_T004']['status']='ACCEPTED_CLOSED';state['measured_evidence_by_task']['Q1_2B_T004']['scientifically_accepted']=True
    state['accepted_scientific_facts'].append(dict(branch='Q1_2B',stage=4,task_id='Q1_2B_T004',scope='N256 coefficient-recovery/refinement on the prescribed calibration and exposed transfer cases.',review_path=acceptance))
    state['decision_history'].append(dict(date='2026-10-15',actor='online_scientific_advisor',decision='ACCEPT_Q1_2B_T004_REFINEMENT_SCOPE',review_path=acceptance))
    state['decision_history'].append(dict(date='2026-10-15',actor='Wen',decision='AUTHORIZE_Q1_2B_T005_V1.0_ONLY',source='User supplied Q1_2B_feature_discovery.zip and requested: implement this.',ticket_sha256=sha(ROOT/'workflow/inbox/Q1_2B_T005.md'),limits=cfg['limits']))
    state['authorized_task_ids'].append('Q1_2B_T005');state.update(state_version=20,active_task_id='Q1_2B_T005',scientific_status='AUTHORIZED_NOT_RUN')
    state['per_task_consumption']['Q1_2B_T005']=dict(numerical_subprocess_seconds=0.,scientific_attempts=0,repair_cycles_consumed=0,repair_cycles_remaining=1,task_limit_seconds=120,command_limit_seconds=45,repair_cycle_limit=1,remaining_seconds=min(120,600-state['cumulative_numerical_subprocess_seconds']),status='AUTHORIZED_NOT_RUN')
    state['branches']['Q1_2B'].update(status='AUTHORIZED_NOT_RUN',active_task_id='Q1_2B_T005',accepted_stages=[1,2,3,4],pending_review=None,
        reserved_test_manifest_path='workflow/work/Q1_2B_T005/reserved_test_manifest.json',reserved_test_manifest_sha256=sha(WORK/'reserved_test_manifest.json'),reserved_test_status='UNTOUCHED',
        unresolved_issues=['T005 fixed-library sparse identification authorized on H1-H6 only; H7/H8 reserved, no final test authorized.'])
    state['current_summary']='T004 accepted within N256 refinement scope. T005 authorized: fixed 12-column identification, H1-H4 train/H5-H6 validation; H7/H8 untouched.'
    state['unresolved_questions']=[q for q in state['unresolved_questions'] if not q.startswith('Online review of Q1_2B_T004')]
    state['unresolved_questions'].append('Q1_2B_T005 selection pending; reserved H7/H8 evaluation and later work not authorized.')
    save(ROOT/'workflow/state.json',state);shutil.copyfile(ROOT/'workflow/state.json',WORK/'authorized_state.json')
    print(json.dumps(dict(state_version=20,plan_sha256=sha(WORK/'evaluation_plan.json'),reserved_manifest_sha256=sha(WORK/'reserved_test_manifest.json'),storage_headroom=cfg['limits']['project_bytes']-current),indent=2))


if __name__=='__main__':main()
