"""Stdlib-only preparation of the explicitly requested neural pilot."""
import csv
import hashlib
import importlib.metadata as metadata
import json
from pathlib import Path
import shutil
import subprocess

ROOT=Path(__file__).resolve().parents[1]
TASK='Q1_2B_NN001';WORK=ROOT/'workflow/work'/TASK
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):return json.loads(p.read_text(encoding='utf-8'))
def write(p,x):p.write_text(json.dumps(x,indent=2)+'\n',encoding='utf-8')


def main():
    state=read(ROOT/'workflow/state.json')
    assert TASK not in state['authorized_task_ids'] and not WORK.exists()
    assert not (ROOT/'workflow/work/runner.lock').exists()
    with (ROOT/'workflow/budget_ledger.csv').open(encoding='utf-8',newline='') as f:rows=list(csv.DictReader(f))
    starts=[r['command_id'] for r in rows if r['status']=='STARTED'];ends=[r for r in rows if r['status']!='STARTED']
    assert sorted(starts)==sorted(r['command_id'] for r in ends) and len(starts)==len(set(starts))
    assert abs(sum(float(r['elapsed_seconds']) for r in ends)-state['cumulative_numerical_subprocess_seconds'])<1e-8
    assert state['project_numerical_ceiling_seconds']==600
    versions={name:metadata.version(name) for name in ('numpy','torch','scipy','matplotlib')}
    WORK.mkdir()
    for p in ('workflow/state.json','workflow/budget_ledger.csv','AGENTS.md','README.md','scripts/run_task.py','pyproject.toml'):
        dest=WORK/'before'/p;dest.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(ROOT/p,dest)
    git_files=subprocess.check_output(['git','ls-files','-z'],cwd=ROOT).decode().split('\0')
    baseline={p:sha(ROOT/p) for p in git_files if p and (ROOT/p).is_file()}
    write(WORK/'baseline_hashes.json',baseline)
    (WORK/'git_status_before.txt').write_text(subprocess.check_output(['git','status','--short'],cwd=ROOT,text=True),encoding='utf-8')
    old=read(ROOT/'configs/Q1_2B_T005.json')
    new=[dict(case_id='NN_H9',s=1.03,tx=1.07,ty=0.94,u=0.11,v=-0.13,m=3.55,zx=0.86,zy=0.91,zm=0.16,a=0.12,b=-0.08,c=0.085),
         dict(case_id='NN_H10',s=0.98,tx=0.93,ty=1.08,u=-0.16,v=0.14,m=3.7,zx=0.92,zy=0.82,zm=-0.19,a=-0.11,b=0.13,c=-0.075)]
    config=dict(task_id=TASK,version='1.0',N=256,seed=20261016,models=old['models']+new,
        splits=dict(training=['H1','H2','H3','H4'],validation=['H5','H6'],fresh_test=['NN_H9','NN_H10']),
        inputs=['Delta','Sx','Sy'],geometry=['gxy','gxx','Dx_gxy','Dy_gxx'],widths=[3,32,32,4],activation='tanh',dtype='float64',
        optimizer=dict(adam_steps=4000,batch_size=1024,learning_rate=0.003,final_learning_rate=0.0001,validation_interval=250,
                       lbfgs_rows=16384,lbfgs_max_iter=100,lbfgs_max_eval=125,lbfgs_history_size=20,training_wall_seconds=120),
        symbolic=dict(gap_powers=[-2,-1,0,1,2],sx_powers=[0,1,2],sy_powers=[0,1,2],train_rows=8192,validation_rows_per_H=4096,relative_target=0.05),
        tolerances=dict(algebraic=1e-10,geometry_relative=0.0075,geometry_near_zero=1e-12,gap_minimum=0.5,response_goal=0.01),
        limits=dict(task_seconds=240,command_seconds=180,project_seconds=600,workers=1,threads=2,repair_cycles=1),
        historical_selection_sha256='8c04c93c1523cf8f651d6ea887e4efd66116d21ff2bf04a6a8b368fd8ceab4b4')
    write(ROOT/f'configs/{TASK}.json',config)
    inputs=['configs/Q1_2B_T005.json','workflow/outbox/Q1_2B_T005/SELECTION_FREEZE.json','workflow/outbox/Q1_2B_T005/metrics.json']
    inputs += [f'workflow/outbox/Q1_2B_T005/witnesses/H{i}.npz' for i in range(1,7)]
    assert sha(ROOT/inputs[1])==config['historical_selection_sha256']
    protected={p:h for p,h in baseline.items() if p.startswith('src/qgeom/') or p.startswith('workflow/outbox/')}
    plan=dict(task_id=TASK,config=config,config_sha256=sha(ROOT/f'configs/{TASK}.json'),
        ticket_sha256=sha(ROOT/f'workflow/inbox/{TASK}.md'),input_sha256={p:sha(ROOT/p) for p in inputs},
        protected_sha256=protected,versions_available=versions,prior_budget_seconds=state['cumulative_numerical_subprocess_seconds'],
        prior_full_arrays='T005 records transient RAM only; four-point witnesses/statistics insufficient for nonlinear training',
        new_test_outcomes_seen=False,default_input_choice='Raw Delta/Sx/Sy; optional clarification pending, no response before implementation')
    # Scientific code hashes are sealed by the evaluator before any solve.
    write(WORK/'prepared_plan.json',plan)
    state['state_version']+=1;state['active_task_id']=TASK;state['authorized_task_ids'].append(TASK)
    state['scientific_status']='AUTHORIZED_NOT_EXECUTED'
    state['per_task_consumption'][TASK]=dict(numerical_subprocess_seconds=0,scientific_attempts=0,repair_cycles_consumed=0,
        task_limit_seconds=240,command_limit_seconds=180,repair_cycle_limit=1,remaining_seconds=240,status='AUTHORIZED_NOT_EXECUTED')
    state['decision_history'].append(dict(date='2026-10-16',actor='Wen',decision='AUTHORIZE_Q1_NEURAL_COEFFICIENT_PILOT',
        source='Explicit request to implement neural learning without giving a specific energy-function shape; example Sx/Delta.',
        supersedes='Prior documentation-only/no-neural restriction for this new pilot only',task_id=TASK,ticket_sha256=plan['ticket_sha256'],limits=config['limits']))
    state['branches']['Q1_2B']['neural_pilot']=dict(task_id=TASK,status='AUTHORIZED_NOT_EXECUTED',prior_sparse_results_unchanged=True)
    write(ROOT/'workflow/state.json',state)
    print(json.dumps(dict(task_id=TASK,status='PREPARED',ticket_sha256=plan['ticket_sha256'],versions=versions,
        project_remaining_seconds=600-state['cumulative_numerical_subprocess_seconds']),indent=2))


if __name__=='__main__':main()
