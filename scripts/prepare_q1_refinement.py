"""T004 administrative integrity checks, acceptance and pre-outcome plan."""
import ast
import csv
import hashlib
import json
from pathlib import Path
import shutil
from datetime import datetime,timezone

ROOT=Path(__file__).resolve().parents[1];WORK=ROOT/'workflow/work/Q1_2B_T004'
REVIEW=ROOT/'workflow/inbox/Q1_2B_N256_refinement'
def read(p):return json.loads(p.read_text(encoding='utf-8'))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(p,v):p.write_text(json.dumps(v,indent=2)+'\n',encoding='utf-8')


def main():
    assert not (WORK/'evaluation_plan.json').exists()
    s=read(ROOT/'workflow/state.json');cfg=read(ROOT/'configs/Q1_2B_T004.json');old=read(WORK/'old_file_manifest.json')
    assert s['state_version']==17 and s['active_task_id']=='Q1_2B_T003'
    archive_hash='b68ca1f8d5f4f799c6d895f314ce6a59080a449d318d3ab235e02ab5eab0111e'
    assert archive_hash in (REVIEW/'Q1_2B_T003_ACCEPTANCE.md').read_text(encoding='utf-8')
    assert sha(ROOT/'workflow/outbox/Q1_2B_T003_return.zip')==archive_hash
    for name in ('state.json','budget_ledger.csv'):
        returned=name.replace('.json','_after.json').replace('.csv','_after.csv')
        assert (ROOT/'workflow'/name).read_bytes()==(ROOT/'workflow/outbox/Q1_2B_T003'/returned).read_bytes()
    assert sha(ROOT/cfg['historical_freeze'])==cfg['historical_freeze_sha256']
    with (ROOT/'workflow/budget_ledger.csv').open(newline='',encoding='utf-8') as f:rows=list(csv.DictReader(f))
    assert not any(r['task_id']=='Q1_2B_T004' for r in rows)
    assert {r['command_id'] for r in rows if r['status']=='STARTED'}=={r['command_id'] for r in rows if r['status']!='STARTED'}
    assert not s['unreconciled_runs'] and not list(WORK.glob('science-*'))
    mutable=['AGENTS.md','README.md','scripts/run_task.py','workflow/state.json','workflow/budget_ledger.csv']
    for rel,info in old['files'].items():
        if rel not in mutable:assert sha(ROOT/rel)==info['sha256'],rel
    # Verify historical packets against their own delivery manifests, without numerical imports.
    for task in ('Q1_2B_T001','Q1_2B_T002','Q1_2B_T003'):
        packet=ROOT/'workflow/outbox'/task;manifest=read(packet/'MANIFEST.json')
        for rel,info in manifest['files'].items():
            assert sha(packet/rel)==info['sha256'],str(packet/rel)
    transfer=read(ROOT/cfg['transfer_config'])
    assert [p['case_id'] for p in transfer['cases']]==cfg['transfer_case_ids']
    hist=[];t1=read(ROOT/'workflow/outbox/Q1_2B_T001/metrics.json');t3=read(ROOT/'workflow/outbox/Q1_2B_T003/metrics.json')
    for p in cfg['calibration']:
        hist.append(dict(case_id=p['case_id'],path='workflow/outbox/Q1_2B_T001/arrays/'+p['case_id']+'_N128.npz',
            source_fd_errors={str(n):next(b for b in t1['blocks'] if b['N']==n and b['case_id']==p['case_id'])['geometry_errors']['Y_src_FD']['relative_l2'] for n in (64,128)}))
    for p in transfer['cases']:
        hist.append(dict(case_id=p['case_id'],path='workflow/outbox/Q1_2B_T003/arrays/'+p['case_id']+'_N128.npz',
            source_fd_errors={str(n):next(b for b in t3['blocks'] if b['N']==n and b['case_id']==p['case_id'])['predictions']['source_FD']['relative_l2'] for n in (64,128)}))
    for rec in hist:rec['sha256']=sha(ROOT/rec['path'])
    paths=['src/qgeom/q1_refinement.py','tests/test_q1_refinement.py','scripts/run_task.py','scripts/run_cp1.py',
        'src/qgeom/__init__.py','src/qgeom/physics.py','src/qgeom/geometry.py','src/qgeom/q1_kernel.py',
        'src/qgeom/q1_geometry.py','src/qgeom/q1_diagnostic.py','src/qgeom/q1_transfer_model.py',
        'src/qgeom/q1_transfer_diagnostic.py','src/qgeom/q1_transfer.py','src/qgeom/q1_fit.py','pyproject.toml']
    for rel in paths:
        if rel.endswith('.py'):ast.parse((ROOT/rel).read_text(encoding='utf-8'),filename=rel)
    inputs=[cfg['historical_freeze'],cfg['transfer_config'],'configs/Q1_2B_T001.json','configs/Q1_2B_T004.json',
        'workflow/inbox/Q1_2B_T004.md','workflow/work/Q1_2B_T004/old_file_manifest.json',
        'workflow/work/Q1_2B_T004/incoming_manifest.json','workflow/work/Q1_2B_T003/exposure_events.jsonl',
        'workflow/outbox/Q1_2B_T001/metrics.json','workflow/outbox/Q1_2B_T002/metrics.json','workflow/outbox/Q1_2B_T003/metrics.json']
    inputs += [p.relative_to(ROOT).as_posix() for p in REVIEW.iterdir() if p.is_file()]
    inputs += ['workflow/inbox/Q1_2B_restart/'+n for n in ('SOURCE_CONTRACT.md','SCOPE_AMENDMENT.md','ANALYTIC_NOTES.md','source/Non_uniform_Hall_conductivity_and_hydrodynamics.pdf')]
    inputs += [h['path'] for h in hist]
    current_bytes=sum(p.stat().st_size for p in ROOT.rglob('*') if p.is_file() and '.git' not in p.parts and '__pycache__' not in p.parts)
    assert current_bytes+4*1024**2<cfg['limits']['project_bytes'],'Compact packet storage headroom'
    plan=dict(task_id='Q1_2B_T004',version='1.0',frozen_utc=datetime.now(timezone.utc).isoformat(),config=cfg,
        transfer_cases=transfer['cases'],historical_inputs=hist,
        code_sha256={p:sha(ROOT/p) for p in paths},input_sha256={p:sha(ROOT/p) for p in inputs},
        protected_scientific_files={p:v['sha256'] for p,v in old['files'].items() if p.startswith(('src/','tests/','configs/'))},
        mutable_old_paths=mutable,baseline_project_bytes=old['total_bytes'],preflight_project_bytes=current_bytes,
        compact_packet_reservation_bytes=4*1024**2,prior_attempt_search=old['prior_attempt_search'],
        prior_transfer_exposure=s['branches']['Q1_2B']['transfer_exposure'],
        thread_environment={k:'2' for k in ('OMP_NUM_THREADS','OMP_THREAD_LIMIT','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS','NUMEXPR_NUM_THREADS','BLIS_NUM_THREADS')},
        numerical_quality_policy='Stop on algebra/source/matched-point failure. FD improvement and recovery thresholds are reported scientific outcomes; retain all prescribed cases without tuning.',
        convergence_policy='Coefficient order log2(abs(beta64-beta128)/abs(beta128-beta256)); beta_inf frozen before source comparison. Error orders log2(E64/E128), log2(E128/E256); also report three-level difference order when defined.')
    save(WORK/'evaluation_plan.json',plan);(WORK/'evaluation_plan.sha256').write_text(sha(WORK/'evaluation_plan.json')+'\n',encoding='utf-8')
    for rel in paths+['configs/Q1_2B_T004.json']:
        dst=WORK/'executed_source'/rel;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(ROOT/rel,dst)
    acceptance='workflow/inbox/Q1_2B_N256_refinement/Q1_2B_T003_ACCEPTANCE.md'
    s['per_task_consumption']['Q1_2B_T003']['status']='ACCEPTED_CLOSED';s['measured_evidence_by_task']['Q1_2B_T003']['scientifically_accepted']=True
    s['accepted_scientific_facts'].append(dict(branch='Q1_2B',stage=3,task_id='Q1_2B_T003',scope='Frozen FULL_N128 transfer on Tmix, Tani, Tcoupled at prescribed N64/N128; no broad generalization claim.',review_path=acceptance))
    s['decision_history'].append(dict(date='2026-10-15',actor='online_scientific_advisor',decision='ACCEPT_Q1_2B_STAGE3_FROZEN_TRANSFER_SCOPE',review_path=acceptance))
    s['decision_history'].append(dict(date='2026-10-15',actor='Wen',decision='AUTHORIZE_Q1_2B_T004_V1.0_ONLY',source='User supplied Q1_2B_N256_refinement.zip and requested: implement it.',ticket_sha256=sha(ROOT/'workflow/inbox/Q1_2B_T004.md'),limits=cfg['limits']))
    s['authorized_task_ids'].append('Q1_2B_T004');s.update(active_task_id='Q1_2B_T004',state_version=18,scientific_status='AUTHORIZED_NOT_RUN')
    s['per_task_consumption']['Q1_2B_T004']=dict(numerical_subprocess_seconds=0.0,scientific_attempts=0,repair_cycles_consumed=0,repair_cycles_remaining=1,task_limit_seconds=60,command_limit_seconds=30,repair_cycle_limit=1,remaining_seconds=min(60,600-s['cumulative_numerical_subprocess_seconds']),status='AUTHORIZED_NOT_RUN')
    s['branches']['Q1_2B'].update(status='AUTHORIZED_NOT_RUN',active_task_id='Q1_2B_T004',accepted_stages=[1,2,3],pending_review=None,unresolved_issues=['N256 refinement only; six base cases and one calibration fit; exposed transfer diagnostics remain exposed.'])
    s['current_summary']='Stages 1-3 accepted within scoped tasks. Q1_2B_T004 authorized: N256 refinement with exactly one calibration fit and exposed transfer diagnostics.'
    s['unresolved_questions']=[q for q in s['unresolved_questions'] if not q.startswith('Online review of Q1_2B_T003')]
    s['unresolved_questions'].append('Q1_2B_T004 numerical refinement/recovery outcomes pending; no N512 or later task authorized.')
    save(ROOT/'workflow/state.json',s);shutil.copyfile(ROOT/'workflow/state.json',WORK/'authorized_state.json')
    print(json.dumps(dict(state_version=18,plan_sha256=sha(WORK/'evaluation_plan.json'),historical_arrays=len(hist),storage_headroom_bytes=cfg['limits']['project_bytes']-current_bytes),indent=2))


if __name__=='__main__':main()
