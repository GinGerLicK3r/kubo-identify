"""Administrative acceptance/authorization and immutable fit-plan freeze."""
import ast
import hashlib
import json
from pathlib import Path
import shutil

ROOT=Path(__file__).resolve().parents[1]
WORK=ROOT/'workflow/work/Q1_2B_T002'
REVIEW=ROOT/'workflow/inbox/Q1_2B_review_fit_proposal'


def read(p):return json.loads(p.read_text(encoding='utf-8'))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(p,v):p.write_text(json.dumps(v,indent=2)+'\n',encoding='utf-8')


def main():
    assert not (WORK/'fit_plan.json').exists(),'Do not replace a frozen plan'
    state_path=ROOT/'workflow/state.json';s=read(state_path)
    review=read(REVIEW/'Q1_2B_T001_REVIEW_RECORD.json');inputs=read(REVIEW/'INPUTS.json')
    assert s['state_version']==13 and s['active_task_id']=='Q1_2B_T001'
    assert sha(state_path)==review['returned_state_sha256']
    assert sha(ROOT/'workflow/budget_ledger.csv')==review['ledger_sha256']
    assert sha(ROOT/'workflow/outbox/Q1_2B_T001_return.zip')==review['source_archive_sha256']
    assert sha(ROOT/'workflow/work/Q1_2B_T001/evaluation_plan.json')==review['plan_sha256']
    for a in inputs['arrays']:assert sha(ROOT/a['live_path_at_return'])==a['sha256']
    source=['src/qgeom/q1_fit.py','src/qgeom/q1_fit_evaluate.py','tests/test_q1_fit.py',
            'scripts/run_task.py','scripts/run_cp1.py','src/qgeom/__init__.py','pyproject.toml']
    for rel in source:
        if rel.endswith('.py'):ast.parse((ROOT/rel).read_text(encoding='utf-8'),filename=rel)
    cfg=read(ROOT/'configs/Q1_2B_T002.json')
    assert [f['fit_id'] for f in cfg['fit_order']]==['FULL_N128','FULL_N64','FULL_N32','DROP_PHI1_N128','DROP_PHI2_N128','DROP_PHI3_N128']
    assert cfg['limits']['task_seconds']==30 and cfg['limits']['command_seconds']==15
    s['per_task_consumption']['Q1_2B_T001']['status']='ACCEPTED_CLOSED'
    s['measured_evidence_by_task']['Q1_2B_T001']['scientifically_accepted']=True
    record_path='workflow/inbox/Q1_2B_review_fit_proposal/Q1_2B_T001_REVIEW_RECORD.json'
    s['accepted_scientific_facts'].append(dict(branch='Q1_2B',stage=1,task_id='Q1_2B_T001',scope=review['scope'],review_path=record_path))
    s['decision_history'].append(dict(date='2026-10-15',actor='online_scientific_advisor',
        decision='ACCEPT_Q1_2B_STAGE1_WITHIN_CALIBRATION_SCOPE',review_path=record_path))
    s['decision_history'].append(dict(date='2026-10-15',actor='Wen',decision='AUTHORIZE_Q1_2B_T002_V1.0_ONLY',
        source='User supplied Q1_2B_review_fit_proposal.zip and requested: implement this.',
        ticket_sha256=sha(ROOT/'workflow/inbox/Q1_2B_T002.md'),limits=cfg['limits']))
    s['authorized_task_ids'].append('Q1_2B_T002');s['active_task_id']='Q1_2B_T002';s['state_version']=14
    s['scientific_status']='AUTHORIZED_NOT_RUN'
    s['per_task_consumption']['Q1_2B_T002']=dict(numerical_subprocess_seconds=0.0,scientific_attempts=0,
        repair_cycles_consumed=0,repair_cycles_remaining=1,task_limit_seconds=30,command_limit_seconds=15,
        repair_cycle_limit=1,remaining_seconds=min(30,600-s['cumulative_numerical_subprocess_seconds']),status='AUTHORIZED_NOT_RUN')
    s['branches']['Q1_2B'].update(status='AUTHORIZED_NOT_RUN',active_task_id='Q1_2B_T002',accepted_stages=[1],
        pending_review=None,unresolved_issues=['Stage 2 six-fit calibration is authorized; no transfer test or stage 3 is authorized.'])
    s['current_summary']='Q1_2B stage 1 accepted within its three-control scope. Q1_2B_T002 authorized: six saved-data fits only, zero new physics.'
    s['unresolved_questions']=[q for q in s['unresolved_questions'] if not q.startswith('Online review of Q1_2B_T001')]
    s['unresolved_questions'].append('Q1_2B_T002 fitting and review pending. No independent-model transfer or later task authorized.')
    save(state_path,s);shutil.copyfile(state_path,WORK/'authorized_state.json')
    code_hashes={p:sha(ROOT/p) for p in source}
    files=[p for p in REVIEW.rglob('*') if p.is_file()]
    files.extend(ROOT/a['live_path_at_return'] for a in inputs['arrays'])
    files.extend(ROOT/p for p in ['configs/Q1_2B_T002.json','workflow/inbox/Q1_2B_T002.md',
        'workflow/work/Q1_2B_T002/old_file_manifest.json','workflow/outbox/Q1_2B_T001/provenance.json',
        'workflow/work/Q1_2B_T001/evaluation_plan.json','workflow/inbox/Q1_2B_restart/SCOPE_AMENDMENT.md',
        'workflow/inbox/Q1_2B_restart/SOURCE_CONTRACT.md','workflow/inbox/Q1_2B_restart/ANALYTIC_NOTES.md'])
    input_hashes={p.relative_to(ROOT).as_posix():sha(p) for p in files}
    for rel in source+['configs/Q1_2B_T002.json']:
        dst=WORK/'executed_source'/rel;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(ROOT/rel,dst)
    plan=dict(task_id='Q1_2B_T002',version='1.0',config=cfg,code_sha256=code_hashes,input_sha256=input_hashes,
        numerical_code_sha256={p:h for p,h in code_hashes.items() if p.startswith('src/')},
        mutable_old_paths=['AGENTS.md','README.md','scripts/run_task.py','workflow/state.json','workflow/budget_ledger.csv'],
        thread_environment={k:'2' for k in ('OMP_NUM_THREADS','OMP_THREAD_LIMIT','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS','NUMEXPR_NUM_THREADS','BLIS_NUM_THREADS')},
        source_acceptance_record=record_path,primary_role='FULL_N128 fixed before all fits',
        freeze_before=['source_coefficient_comparison','analytic_feature_predictions','fixed_source_predictions'],
        raw_svd_policy='One full unscaled-library SVD per grid, in primary fit order 128,64,32. Ablations report returned scaled condition numbers only; no extra raw SVD.',
        prediction_storage='One float64 array for each distinct prediction; pooled/case records link by slices. Written directly to final outbox path to avoid duplicating large arrays.',
        numerical_inputs='Phi_FD and real(Y_K) only; all NPZ fields may be read for hash verification, with Phi_diag numerical use deferred until after freeze.')
    save(WORK/'fit_plan.json',plan);(WORK/'fit_plan.sha256').write_text(sha(WORK/'fit_plan.json')+'\n',encoding='utf-8')
    print(json.dumps(dict(state_version=14,plan_sha256=sha(WORK/'fit_plan.json'),inputs=len(input_hashes),code_files=len(code_hashes)),indent=2))


if __name__=='__main__':main()
