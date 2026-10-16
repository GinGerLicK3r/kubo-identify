"""Administrative authorization/plan freeze; no scientific imports or execution."""
import ast
import hashlib
import json
from pathlib import Path
import shutil

ROOT = Path(__file__).resolve().parents[1]
WORK = ROOT/'workflow/work/Q1_2B_T001'
PACKET = ROOT/'workflow/inbox/Q1_2B_restart'


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def load(p):
    return json.loads(p.read_text(encoding='utf-8'))


def save(p, obj):
    p.write_text(json.dumps(obj,indent=2,allow_nan=False)+'\n',encoding='utf-8')


def main():
    assert not (WORK/'evaluation_plan.json').exists(), 'Plan already frozen; do not regenerate'
    state_path=ROOT/'workflow/state.json'
    state=load(state_path)
    assert state['state_version']==11 and state['active_task_id']=='CP4_T001'
    review=load(PACKET/'prior_evidence/CP4_REVIEW_RECORD.json')
    assert sha(ROOT/'workflow/outbox/CP4_T001_return.zip')==review['basis_archive_sha256']
    assert state['repository_version_or_hash']=='sha256:'+review['executed_source_digest']
    assert sha(ROOT/'workflow/work/CP4_T001/evaluation_plan.json')==review['evaluation_plan_sha256']
    assert sha(ROOT/'workflow/work/CP4_T001/test_exposure.jsonl')==review['test_exposure']['log_sha256']
    config=load(ROOT/'configs/Q1_2B_T001.json')
    assert sha(ROOT/'configs/Q1_2B_T001.json')=='bc59332376b9ec2a47e16445e1cddcb74a1fd0807506da8134424e1c2bede20a'
    # Validate syntax without importing any numerical library or executing a test.
    new_sources=[*sorted((ROOT/'src/qgeom').glob('q1_*.py')),ROOT/'tests/test_q1_2b.py',ROOT/'scripts/run_task.py']
    for path in new_sources:
        ast.parse(path.read_text(encoding='utf-8'),filename=str(path))
    state['accepted_checkpoints'].append(4)
    state['per_task_consumption']['CP4_T001']['status']='ACCEPTED_CLOSED'
    state['measured_evidence_by_task']['CP4_T001']['scientifically_accepted']=True
    review_path='workflow/inbox/Q1_2B_restart/prior_evidence/CP4_REVIEW_RECORD.json'
    state['accepted_scientific_facts'].append(dict(checkpoint=4,task_id='CP4_T001',scope=review['scope'],review_path=review_path))
    state['decision_history'].append(dict(date='2026-10-15',actor='online_scientific_advisor',
        decision='INCORPORATE_MATCHING_CP4_SCOPED_ACCEPTANCE',review_path=review_path,original_review_date=review['review_date']))
    state['decision_history'].append(dict(date='2026-10-15',actor='Wen',decision='AUTHORIZE_Q1_2B_T001_V1.0_ONLY',
        source='User: implement it, following explicit choice of review versus implementation and execution of Q1_2B_T001 v1.0.',
        ticket_sha256=sha(ROOT/'workflow/inbox/Q1_2B_T001.md'),limits=config['limits']))
    state['authorized_task_ids'].append('Q1_2B_T001')
    state['active_task_id']='Q1_2B_T001'
    state['scientific_status']='AUTHORIZED_NOT_RUN'
    state['state_version']=12
    state['current_summary']='CP1-CP4 accepted within their recorded absorption scope. Q1_2B_T001 v1.0 authorized, not yet run; budgets and exposed-test history preserved.'
    state['per_task_consumption']['Q1_2B_T001']=dict(numerical_subprocess_seconds=0.0,scientific_attempts=0,
        repair_cycles_consumed=0,repair_cycles_remaining=1,task_limit_seconds=90,command_limit_seconds=45,
        repair_cycle_limit=1,remaining_seconds=min(90,600-state['cumulative_numerical_subprocess_seconds']),status='AUTHORIZED_NOT_RUN')
    state.setdefault('branches',{})['Q1_2B']=dict(status='AUTHORIZED_NOT_RUN',active_task_id='Q1_2B_T001',
        scope='Two-band reduced static interband paramagnetic kernel through first order q; symmetric xy/yx coefficient.',
        scope_amendment='workflow/inbox/Q1_2B_restart/SCOPE_AMENDMENT.md',accepted_stages=[],later_steps_authorized=False)
    state['unresolved_questions']=[q for q in state['unresolved_questions'] if not q.startswith('Online review of CP4_T001')]
    state['unresolved_questions'].append('Q1_2B_T001 numerical validation is authorized; source agreement and feature convergence await measurement and review.')
    save(state_path,state)
    shutil.copyfile(state_path,WORK/'authorized_state.json')
    code=[*new_sources,ROOT/'src/qgeom/physics.py',ROOT/'src/qgeom/geometry.py',ROOT/'src/qgeom/__init__.py',
          ROOT/'scripts/run_cp1.py',ROOT/'pyproject.toml']
    code_hashes={p.relative_to(ROOT).as_posix():sha(p) for p in code}
    inputs=[*sorted(PACKET.rglob('*')),ROOT/'configs/Q1_2B_T001.json',ROOT/'workflow/inbox/Q1_2B_T001.md',WORK/'old_file_manifest.json']
    input_hashes={p.relative_to(ROOT).as_posix():sha(p) for p in inputs if p.is_file()}
    calculation_files={p:h for p,h in code_hashes.items() if p.startswith('src/')}
    calculation_hash=hashlib.sha256(json.dumps(dict(source=calculation_files,config=config),sort_keys=True).encode()).hexdigest()
    plan=dict(task_id='Q1_2B_T001',version='1.0',config=config,code_sha256=code_hashes,input_sha256=input_hashes,
        calculation_sha256=calculation_hash,mutable_old_paths=['AGENTS.md','README.md','scripts/run_task.py','workflow/state.json','workflow/budget_ledger.csv'],
        thread_environment={k:'2' for k in ('OMP_NUM_THREADS','OMP_THREAD_LIMIT','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS','NUMEXPR_NUM_THREADS','BLIS_NUM_THREADS')},
        order=[dict(N=n,case_id=c['id'],q=config['q_evaluation_values']) for n in config['grids'] for c in config['model']['cases']],
        raw_cache_policy='Retain base eigenpairs/F/G, stream shifted eigenpairs/F/G with byte hashes and explicit missing-file status.',
        source_inspection=dict(pages=[2,3,4,5,6],method='Poppler PNG rendering, visual inspection',
            equations=['3','4','Table I','12','14','15 q0 and no q1','16-17 only order of correction'],
            result='Transcription matches the fixed reduced local kernel; currents at midpoint, occupied state anchored at k.',
            administrative_issues='System MiKTeX pdftotext could not initialize under sandbox; bundled Poppler rendering succeeded. Initial temp previews were ephemeral; rerendered inside project. No scientific execution involved.'))
    for rel in code_hashes:
        dest=WORK/'executed_source'/rel
        dest.parent.mkdir(parents=True,exist_ok=True)
        shutil.copyfile(ROOT/rel,dest)
    save(WORK/'evaluation_plan.json',plan)
    (WORK/'evaluation_plan.sha256').write_text(sha(WORK/'evaluation_plan.json')+'\n',encoding='utf-8')
    print(json.dumps(dict(state_version=12,plan_sha256=sha(WORK/'evaluation_plan.json'),code_files=len(code_hashes),input_files=len(input_hashes)),indent=2))


if __name__=='__main__':
    main()
