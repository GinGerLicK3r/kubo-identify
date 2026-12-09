"""Inspect/copy the supplied handoff and freeze routine choices; no numerics."""
import csv
import hashlib
import importlib.metadata as md
import json
from pathlib import Path
import shutil
import subprocess
import zipfile

ROOT=Path(__file__).resolve().parents[1]
TASK='MITS_DC_T001';WORK=ROOT/'workflow/work'/TASK
ARCHIVE=Path('D:/downloads D/mitscherling_dc_next_handoff.zip')
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def write(p,v):
    p.parent.mkdir(parents=True,exist_ok=True)
    p.write_text(json.dumps(v,indent=2,allow_nan=False)+'\n',encoding='utf-8')

def main():
    state=json.loads((ROOT/'workflow/state.json').read_text(encoding='utf-8'))
    assert TASK not in state['authorized_task_ids'] and not WORK.exists(),'Inspect/reuse existing task; never reset'
    with (ROOT/'workflow/budget_ledger.csv').open(newline='',encoding='utf-8') as f:rows=list(csv.DictReader(f))
    starts=[r['command_id'] for r in rows if r['status']=='STARTED'];ends=[r for r in rows if r['status']!='STARTED']
    assert sorted(starts)==sorted(r['command_id'] for r in ends) and len(starts)==len(set(starts))
    assert abs(sum(float(r['elapsed_seconds']) for r in ends)-state['cumulative_numerical_subprocess_seconds'])<1e-8
    assert state['project_numerical_ceiling_seconds']==600 and 600-state['cumulative_numerical_subprocess_seconds']>=150
    assert not (ROOT/'workflow/work/runner.lock').exists()
    WORK.mkdir(parents=True)
    paths=subprocess.check_output(['git','ls-files','--cached','--others','--exclude-standard','-z'],cwd=ROOT).decode().split('\0')
    baseline={p:sha(ROOT/p) for p in paths if p and (ROOT/p).is_file()}
    write(WORK/'baseline_hashes.json',baseline)
    for p in ('AGENTS.md','README.md','scripts/run_task.py','workflow/state.json','workflow/budget_ledger.csv'):
        target=WORK/'before'/p;target.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(ROOT/p,target)
    (WORK/'git_status_before.txt').write_text(subprocess.check_output(['git','status','--short'],cwd=ROOT,text=True),encoding='utf-8')
    incoming=ROOT/'workflow/inbox/mitscherling_dc_next';assert not incoming.exists();incoming.mkdir()
    names=['SOURCE_BOUNDARY.md','ONLINE_REVIEW_NOTE.md','TASK_MITS_DC_T001.md','HANDOFF.txt']
    with zipfile.ZipFile(ARCHIVE) as z:
        for name in names:(incoming/name).write_bytes(z.read('mitscherling_dc_next/'+name))
    shutil.copy2(incoming/'TASK_MITS_DC_T001.md',ROOT/f'workflow/inbox/{TASK}.md')
    vals=[('M1',.25,-.15,1.,.85,3.,.9,1.,'train'),('M2',-.2,.3,.8,1.15,3.2,1.05,.8,'train'),
        ('M3',.35,.1,1.1,.75,3.4,.85,1.1,'train'),('M4',-.3,-.22,.9,1.05,3.1,.95,.9,'validation'),
        ('M5',.15,.32,1.2,.9,3.5,1.,.85,'final_test'),('M6',-.35,.18,.78,1.22,3.3,.88,1.02,'final_test')]
    models=[dict(zip(['id','cx','cy','ax','ay','m','bx','by','role'],v)) for v in vals]
    conditions=[dict(id=f'G{g}_U{u}',temperature=.15,gamma=g,chemical_potential=u)
        for g in (.18,.4) for u in (-1.5,0.,1.7)]
    candidates=[]
    for name,en,geo in [('Ipp_vpx2','Ipp','vpx2'),('Imm_vmx2','Imm','vmx2'),('Imm_vpx2','Imm','vpx2'),
        ('Ipp_vmx2','Ipp','vmx2'),('Ipp_vpy2','Ipp','vpy2'),('Imm_vmy2','Imm','vmy2')]:
        candidates.append(dict(name=name,energy=en,structure=geo,gap_power=0))
    for geo,powers in [('gxx',[-2,-1,0,1,2,3]),('gyy',[0,1,2]),('gxy',[0,1,2])]:
        for q in powers:candidates.append(dict(name='Ipm_D'+('m'+str(-q) if q<0 else str(q))+'_'+geo,energy='Ipm',structure=geo,gap_power=q))
    previous=json.loads((ROOT/'configs/Q1_2B_T005.json').read_text(encoding='utf-8'))
    previous['ridge']['lambda_ref']='trace(Z.T@Z/M)/number_of_columns (18), training-only dimensionless curvature'
    cfg=dict(task_id=TASK,version='1.0',models=models,conditions=conditions,candidates=candidates,E0=1.,
        units='e=hbar=k_B=a=1',embedding='Internal pseudospin, zero intracell displacement; vx=partial_x H',
        N=64,debug_N=32,refinement_N=96,geometry_diagnostic_models=['M1','M2'],refinement_models=['M1','M4'],
        refinement_conditions=[conditions[0]['id'],conditions[4]['id']],
        quadrature=dict(interval=[-4.,4.],orders=[64,96,160,256],models=['M1','M4'],
            grid_stride=8,relative_limit=.001,nonnegligible_absolute=1e-12,
            selection='Smallest adjacent-order lower rule with maximum per-point relative change <.001 for every quantity and condition; all quantities above 1e-12 retained'),
        ridge=previous['ridge'],lasso=previous['lasso'],lasso_points=31,lasso_decades=5,
        selection=dict(response_relative_limit=.01,tie_tolerance=1e-12,
            rule='Minimum acceptable support, then RMS validation relative error, then larger first lambda'),
        tolerance=dict(algebraic=1e-10,imaginary=1e-10,negative_absolute=1e-11,gap_minimum=1.,
            metric_relative_N64=.02,metric_refinement_ratio=.35,velocity_derivative=1e-8),
        limits=dict(task_seconds=150,command_seconds=45,project_seconds=600,threads=2,workers=1,
            repair_cycles=2,local_mib=150,return_mib=15),
        phases=['preflight','data','fit','final'],
        source_answer_comparison=False,final_source_formula_inspected=False,
        source_boundary='Only supplied Eq82 matrix trace, resolvents/spectral matrix, Eq58 scalar primitives; no final source formula locally')
    write(ROOT/f'configs/{TASK}.json',cfg)
    example=ROOT/'examples/mitscherling_dc_metric';example.mkdir(parents=True,exist_ok=True)
    write(example/'hamiltonian_condition_split.json',dict(models=models,conditions=conditions))
    write(example/'candidate_library.json',dict(E0=1.,columns=candidates))
    ticket_hash=sha(ROOT/f'workflow/inbox/{TASK}.md')
    runner=ROOT/'scripts/run_task.py';txt=runner.read_text(encoding='utf-8')
    entry=f"    '{TASK}': dict(task_seconds=150, command_seconds=45, project_seconds=600,\n                     repair_cycles=2, ticket_hash=\"{ticket_hash}\",\n                     test_pattern=\"test_mits_dc.py\", plot_script=None, stages=['preflight','data','fit','final']),\n"
    assert f"'{TASK}':" not in txt
    runner.write_text(txt.replace('TASKS = {\n','TASKS = {\n'+entry,1),encoding='utf-8')
    protected={p:h for p,h in baseline.items() if p.startswith(('src/qgeom/','tests/','configs/','workflow/outbox/'))}
    plan=dict(task_id=TASK,config=cfg,config_sha256=sha(ROOT/f'configs/{TASK}.json'),ticket_sha256=ticket_hash,
        archive_sha256=sha(ARCHIVE),incoming_sha256={p.name:sha(p) for p in incoming.iterdir()},
        split_sha256=sha(example/'hamiltonian_condition_split.json'),library_sha256=sha(example/'candidate_library.json'),
        protected_sha256=protected,prior_budget=state['cumulative_numerical_subprocess_seconds'],
        base_commit=subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip(),
        versions={n:md.version(n) for n in ('numpy','matplotlib')},
        no_existing_attempt=True,prior_result_reuse='Prior q1 evidence preserved. Different observable, Hamiltonians and conditions; no equivalent DC dataset exists.',
        authorization='User: implement this, referring to the supplied handoff; only MITS_DC_T001 is in scope',
        instruction_precedence='New explicit task adds finite-Gamma q0 DC branch; historical q1-only scope does not forbid this authorized branch. No checkpoint acceptance inferred from attachment wording.')
    write(WORK/'prepared_plan.json',plan)
    state['state_version']+=1;state['active_task_id']=TASK;state['authorized_task_ids'].append(TASK)
    state['scientific_status']='AUTHORIZED_NOT_EXECUTED'
    state['per_task_consumption'][TASK]=dict(numerical_subprocess_seconds=0,scientific_attempts=0,repair_cycles_consumed=0,
        task_limit_seconds=150,command_limit_seconds=45,repair_cycle_limit=2,remaining_seconds=150,status='AUTHORIZED_NOT_EXECUTED')
    state['decision_history'].append(dict(date='2026-10-17',actor='Wen',task_id=TASK,decision='AUTHORIZE_SUPPLIED_DC_HANDOFF',
        source='implement this',archive_sha256=plan['archive_sha256'],ticket_sha256=ticket_hash))
    state['branches']['MITS_DC']=dict(task_id=TASK,status='AUTHORIZED_NOT_EXECUTED',scientifically_accepted=False)
    write(ROOT/'workflow/state.json',state)
    print(json.dumps({k:plan[k] for k in ('task_id','archive_sha256','base_commit','versions','prior_budget')},indent=2))

if __name__=='__main__':main()
