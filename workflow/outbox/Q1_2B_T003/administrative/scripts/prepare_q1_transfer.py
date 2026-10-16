"""Administrative integrity, scoped acceptance and pre-outcome plan freeze."""
import ast
import csv
import hashlib
import json
from pathlib import Path
import shutil
from datetime import datetime, timezone

ROOT=Path(__file__).resolve().parents[1]
WORK=ROOT/'workflow/work/Q1_2B_T003'
REVIEW=ROOT/'workflow/inbox/Q1_2B_fit_review_transfer_proposal'


def read(p): return json.loads(p.read_text(encoding='utf-8'))
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def save(p,v): p.write_text(json.dumps(v,indent=2)+'\n',encoding='utf-8')


def main():
    assert not (WORK/'evaluation_plan.json').exists(),'Never replace a frozen plan'
    cfg=read(ROOT/'configs/Q1_2B_T003.json'); review=read(REVIEW/'Q1_2B_T002_REVIEW_RECORD.json')
    protected=read(REVIEW/'PROTECTED_INPUTS.json'); s=read(ROOT/'workflow/state.json')
    assert s['state_version']==15 and s['active_task_id']=='Q1_2B_T002'
    assert sha(ROOT/'workflow/state.json')==protected['returned_state_snapshot_sha256']
    assert sha(ROOT/'workflow/budget_ledger.csv')==protected['returned_ledger_snapshot_sha256']
    assert sha(ROOT/'workflow/outbox/Q1_2B_T002_return.zip')==review['reviewed_archive_sha256']
    assert sha(ROOT/'workflow/outbox/Q1_2B_T001_return.zip')==protected['source_T001_archive_sha256']
    assert sha(ROOT/'workflow/inbox/Q1_2B_T003.md')==review['next_task_sha256']
    assert sha(ROOT/cfg['freeze_path'])==cfg['freeze_sha256']==protected['primary_freeze']['sha256']
    for rel,h in protected['protected_scientific_code_sha256'].items(): assert sha(ROOT/rel)==h,rel
    source='workflow/inbox/Q1_2B_restart/source/Non_uniform_Hall_conductivity_and_hydrodynamics.pdf'
    assert sha(ROOT/source)==protected['source_manuscript_sha256']
    with (ROOT/'workflow/budget_ledger.csv').open(newline='',encoding='utf-8') as f: rows=list(csv.DictReader(f))
    assert {r['command_id'] for r in rows if r['status']=='STARTED'}=={r['command_id'] for r in rows if r['status']!='STARTED'}
    assert not any(r['task_id']=='Q1_2B_T003' for r in rows)
    assert not list(WORK.glob('science-*')) and not (ROOT/'workflow/outbox/Q1_2B_T003').exists()
    paths=['src/qgeom/q1_transfer_model.py','src/qgeom/q1_transfer_diagnostic.py','src/qgeom/q1_transfer.py',
           'tests/test_q1_transfer.py','scripts/run_task.py','scripts/run_cp1.py',
           'src/qgeom/q1_kernel.py','src/qgeom/q1_geometry.py','src/qgeom/geometry.py','src/qgeom/physics.py',
           'src/qgeom/__init__.py','pyproject.toml']
    for rel in paths:
        if rel.endswith('.py'): ast.parse((ROOT/rel).read_text(encoding='utf-8'),filename=rel)
    old=read(WORK/'old_file_manifest.json')
    mutable=['AGENTS.md','README.md','scripts/run_task.py','workflow/state.json','workflow/budget_ledger.csv']
    for rel,meta in old['files'].items():
        if rel not in mutable: assert sha(ROOT/rel)==meta['sha256'],rel
    files=[p for p in REVIEW.rglob('*') if p.is_file()]
    files += [ROOT/p for p in [source,cfg['freeze_path'],'configs/Q1_2B_T003.json','workflow/inbox/Q1_2B_T003.md',
              'workflow/work/Q1_2B_T003/old_file_manifest.json','workflow/inbox/Q1_2B_restart/SCOPE_AMENDMENT.md',
              'workflow/inbox/Q1_2B_restart/SOURCE_CONTRACT.md','workflow/inbox/Q1_2B_restart/ANALYTIC_NOTES.md']]
    frozen=read(ROOT/cfg['freeze_path']); primary=next(f for f in frozen['fits'] if f['fit_id']=='FULL_N128')
    assert primary['beta']==review['primary_beta'] and primary['role']=='primary'
    plan=dict(task_id='Q1_2B_T003',version='1.0',frozen_utc=datetime.now(timezone.utc).isoformat(),
        config=cfg,code_sha256={rel:sha(ROOT/rel) for rel in paths},
        input_sha256={p.relative_to(ROOT).as_posix():sha(p) for p in files},
        protected_scientific_code_sha256=protected['protected_scientific_code_sha256'],
        mutable_old_paths=mutable,primary_role='FULL_N128',primary_beta=primary['beta'],
        prior_exposure_check=old['prior_outcome_search'],prior_outcomes_found=False,
        order=[dict(case_id=p['case_id'],N=n) for p in cfg['cases'] for n in cfg['grids']],
        thread_environment={k:'2' for k in ('OMP_NUM_THREADS','OMP_THREAD_LIMIT','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS','NUMEXPR_NUM_THREADS','BLIS_NUM_THREADS')},
        baseline_project_bytes=old['total_bytes'],storage_preflight='Minimal required arrays ~6.1 MB uncompressed including q diagnostics; compressed once, six NPZs only; no prediction/eigenpair duplication; enforce limits before seal.')
    save(WORK/'evaluation_plan.json',plan)
    (WORK/'evaluation_plan.sha256').write_text(sha(WORK/'evaluation_plan.json')+'\n',encoding='utf-8')
    for rel in paths+['configs/Q1_2B_T003.json']:
        dst=WORK/'executed_source'/rel;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(ROOT/rel,dst)
    rec='workflow/inbox/Q1_2B_fit_review_transfer_proposal/Q1_2B_T002_REVIEW_RECORD.json'
    s['per_task_consumption']['Q1_2B_T002']['status']='ACCEPTED_CLOSED'
    s['measured_evidence_by_task']['Q1_2B_T002']['scientifically_accepted']=True
    s['accepted_scientific_facts'].append(dict(branch='Q1_2B',stage=2,task_id='Q1_2B_T002',scope=review['accepted_scope'],review_path=rec))
    s['decision_history'].append(dict(date='2026-10-15',actor='online_scientific_advisor',decision='ACCEPT_Q1_2B_STAGE2_WITHIN_CALIBRATION_SCOPE',review_path=rec))
    s['decision_history'].append(dict(date='2026-10-15',actor='Wen',decision='AUTHORIZE_Q1_2B_T003_V1.0_ONLY',
        source='User supplied Q1_2B_fit_review_transfer_proposal.zip and explicitly replied: implement it.',
        ticket_sha256=review['next_task_sha256'],limits=cfg['limits']))
    s['active_task_id']='Q1_2B_T003';s['state_version']=16;s['authorized_task_ids'].append('Q1_2B_T003')
    s['scientific_status']='AUTHORIZED_NOT_RUN'
    s['per_task_consumption']['Q1_2B_T003']=dict(numerical_subprocess_seconds=0.0,scientific_attempts=0,repair_cycles_consumed=0,
        repair_cycles_remaining=1,task_limit_seconds=60,command_limit_seconds=30,repair_cycle_limit=1,
        remaining_seconds=min(60,600-s['cumulative_numerical_subprocess_seconds']),status='AUTHORIZED_NOT_RUN')
    s['branches']['Q1_2B'].update(status='AUTHORIZED_NOT_RUN',active_task_id='Q1_2B_T003',accepted_stages=[1,2],
        pending_review=None,unresolved_issues=['Stage 3 fixed three-case transfer evaluation authorized; no fitting or later stage.'])
    s['current_summary']='Q1_2B stage 2 accepted within calibration scope. T003 only authorized: frozen-model transfer on three prescribed cases.'
    s['unresolved_questions']=[q for q in s['unresolved_questions'] if not q.startswith('Online review of Q1_2B_T002')]
    s['unresolved_questions'].append('Q1_2B_T003 numerical quality and frozen prediction outcomes pending; no later task authorized.')
    save(ROOT/'workflow/state.json',s);shutil.copyfile(ROOT/'workflow/state.json',WORK/'authorized_state.json')
    print(json.dumps(dict(state_version=16,plan_sha256=sha(WORK/'evaluation_plan.json'),primary_beta=primary['beta'],baseline_bytes=old['total_bytes']),indent=2))


if __name__=='__main__': main()
