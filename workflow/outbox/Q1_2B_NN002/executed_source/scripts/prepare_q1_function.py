"""Stdlib-only authorization and immutable design for the NN002 comparison."""
import csv
import hashlib
import importlib.metadata as md
import json
from pathlib import Path
import shutil
import subprocess

ROOT=Path(__file__).resolve().parents[1]
TASK='Q1_2B_NN002'; WORK=ROOT/'workflow/work'/TASK
def read(p): return json.loads(p.read_text(encoding='utf-8'))
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def write(p,x):
    p.parent.mkdir(parents=True,exist_ok=True)
    p.write_text(json.dumps(x,indent=2,allow_nan=False)+'\n',encoding='utf-8')

def main():
    state=read(ROOT/'workflow/state.json')
    assert TASK not in state['authorized_task_ids'] and not WORK.exists(), 'Inspect/reuse existing attempt; never reset it'
    assert not (ROOT/'workflow/work/runner.lock').exists()
    with (ROOT/'workflow/budget_ledger.csv').open(newline='',encoding='utf-8') as f: rows=list(csv.DictReader(f))
    starts=[r['command_id'] for r in rows if r['status']=='STARTED']; ends=[r for r in rows if r['status']!='STARTED']
    assert sorted(starts)==sorted(r['command_id'] for r in ends) and len(starts)==len(set(starts))
    assert abs(sum(float(r['elapsed_seconds']) for r in ends)-state['cumulative_numerical_subprocess_seconds'])<1e-8
    assert state['project_numerical_ceiling_seconds']==600 and 600-state['cumulative_numerical_subprocess_seconds']>=300
    versions={n:md.version(n) for n in ('numpy','scipy','torch','matplotlib')}
    WORK.mkdir()
    paths=subprocess.check_output(['git','ls-files','--cached','--others','--exclude-standard','-z'],cwd=ROOT).decode().split('\0')
    baseline={p:sha(ROOT/p) for p in paths if p and (ROOT/p).is_file()}
    write(WORK/'baseline_hashes.json',baseline)
    for p in ('AGENTS.md','README.md','scripts/run_task.py','workflow/state.json','workflow/budget_ledger.csv'):
        dst=WORK/'before'/p;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(ROOT/p,dst)
    (WORK/'git_status_before.txt').write_text(subprocess.check_output(['git','status','--short'],cwd=ROOT,text=True),encoding='utf-8')
    old=read(ROOT/'configs/Q1_2B_T005.json')['models']
    families=[]
    for i,p in enumerate(old[:5]):
        families.append(dict(family_id=f'F{i+1}',role='training' if i<4 else 'validation',
            parameters={k:v for k,v in p.items() if k not in ('case_id','s','a','b','c')},
            historical_geometry=f'H{i+1}',scales=[0.8,1.2] if i<4 else [1.0]))
    families += [dict(family_id='F7',role='fresh_test',parameters=dict(tx=1.12,ty=1.06,u=0.08,v=-0.17,m=3.45,zx=0.82,zy=0.88,zm=0.12),scales=[0.95]),
                 dict(family_id='F8',role='fresh_test',parameters=dict(tx=0.96,ty=1.13,u=-0.14,v=0.06,m=3.65,zx=0.87,zy=0.79,zm=-0.16),scales=[1.1])]
    tilts=[dict(name='zero',a=0.,b=0.,c=0.),dict(name='xp',a=.25,b=0.,c=0.),dict(name='xm',a=-.25,b=0.,c=0.),
           dict(name='yp',a=0.,b=.25,c=0.),dict(name='ym',a=0.,b=-.25,c=0.),
           dict(name='mp',a=.16,b=-.14,c=.08),dict(name='mm',a=-.16,b=.14,c=-.08)]
    cases=[]
    for fam in families:
        for si,s in enumerate(fam['scales']):
            for tilt in tilts:
                cases.append(dict(case_id=f"{fam['family_id']}_s{si}_{tilt['name']}",family_id=fam['family_id'],role=fam['role'],
                    scale_index=si,tilt=tilt['name'],parameters=dict(**fam['parameters'],s=s,**{k:tilt[k] for k in ('a','b','c')})))
    reused=[dict(case_id=p['case_id'],role='training' if i<4 else 'validation',parameters=p,
                 cache=f"workflow/work/Q1_2B_NN001/cache/{p['case_id']}/arrays.npz") for i,p in enumerate(old)]
    cfg=dict(task_id=TASK,version='1.0',N=256,training_rows_per_case=512,selection_rows_per_case=1024,
        sample_seed=20261017,families=families,cases=cases,reused_cases=reused,
        inputs=['Delta','Sx','Sy'],geometry=['gxy','gxx','Dx_gxy','Dy_gxx'],
        pair_names=[['xp','xm'],['yp','ym'],['mp','mm']],pair_loss_weight=1.,
        spline=dict(degree=3,basis_counts=[8,4,4],smoothness_candidates=[1e-6,1e-4,1e-2],ridge_floor=1e-10),
        multkan=dict(seeds=[1103,2207,3301],edge_basis_count=8,degree=3,first_subnodes=8,sum_nodes=4,product_nodes=2,
            hidden_nodes=6,bounded_subnodes='tanh',adam_steps=5000,batch_size=256,learning_rate=.003,final_learning_rate=.0002,
            validation_interval=500,lbfgs_max_iter=80,lbfgs_max_eval=100,lbfgs_rows=4096,seconds_per_seed=48.,
            smoothness=1e-6,coefficient_l2=1e-8),
        tolerances=dict(algebraic=1e-10,geometry_relative=.0075,near_zero=1e-12,gap_minimum=.5,
            response_goal=.01,coefficient_relative_goal=.05,zero_coefficient_rms_goal=.01,refinement_ratio_max=.35),
        refinement_families=['F1','F7'],refinement_N=128,
        limits=dict(task_seconds=300,command_seconds=295,project_seconds=600,threads=2,workers=1,repair_cycles=1,
            science_soft_seconds=275,return_mib=10,local_task_mib=180),
        selection='equal-case RMS of relative-L2 on 1024 fixed validation points; no source coefficients',
        implementation='Local bounded spline MultKAN, not pykan; cubic B-spline edge functions, sums and two products',
        forbidden_training_inputs=['inverse_gap','source_coefficients','analytic_geometry','Hamiltonian_ID','momentum'],
        symbolic_regression='Not run in this task; coefficient accuracy and reproducibility come first')
    write(ROOT/f'configs/{TASK}.json',cfg)
    ticket='''# Q1_2B_NN002 — version 1.0\n\nAuthorization: on 2026-10-16 Wen requested “set calculation time to 300 seconds, perform the next experiment you recommend”. This authorizes this one comparison and its fixed protocol. It supersedes NN001's no-new-experiment restriction for NN002 only.\n\nCompare smooth tensor-product spline coefficient functions with a small local spline MultKAN implementation, using three fixed neural seeds. Preserve the four supplied geometric factors and learn unrestricted functions of raw Delta/Sx/Sy. No inverse-gap feature, known coefficient teacher, analytic metric training feature, or imposed factorization. Keep the reduced static interband q1 target and independent matrix Kubo labels.\n\nThe complete executable specification is configs/Q1_2B_NN002.json, frozen before outcome access: 56 new training, 7 new validation and 14 fresh-test Hamiltonians in grouped geometry families; reuse the six valid NN001 H1-H6 caches. All new cases are N256. Use fixed 512-point training samples and 1024-point checkpoint selection samples, then full-grid validation/test response and coefficient diagnostics after all freezes. Training includes equally normalized case and paired-tilt-difference losses. One N128/N256 geometry refinement check each on F1 and F7. No new higher-q or nonlinear response, no PySR search, no architecture search, no test-driven repair.\n\n300 seconds is the aggregate new-task numerical subprocess ceiling including controls, failed runs, tests and plots; command cap 295 seconds and project ceiling 600 seconds remain enforced. One implementation repair is allowed before fresh-test exposure, within the same cumulative budget. All three neural seeds have a 48-second optimization cap, up to 5000 Adam steps and 100 L-BFGS closures each. No model is chosen using source coefficients or final tests. Preserve incomplete/failed stages and scientific negative findings; software success does not mean recovery success.\n\nUse installed NumPy/SciPy/Torch/Matplotlib only. Return code/diff, fixed configuration/splits, numerical-quality diagnostics, metrics, training histories, plots, numeric checkpoints and datasets locally with hashes, saved test output, actual commands, versions, updated state/ledger and a compact return ZIP. Preserve all previous scientific modules and returns. Stop READY_FOR_REVIEW without promoting an earlier checkpoint.\n'''
    (ROOT/f'workflow/inbox/{TASK}.md').write_text(ticket,encoding='utf-8')
    ticket_hash=sha(ROOT/f'workflow/inbox/{TASK}.md')
    runner=ROOT/'scripts/run_task.py'; txt=runner.read_text(encoding='utf-8')
    entry=f"    '{TASK}': dict(task_seconds=300, command_seconds=295, project_seconds=600,\n                     repair_cycles=1, ticket_hash=\"{ticket_hash}\",\n                     test_pattern=\"test_q1_function.py\", plot_script=None),\n"
    assert "'Q1_2B_NN002':" not in txt
    runner.write_text(txt.replace('TASKS = {\n','TASKS = {\n'+entry,1),encoding='utf-8')
    protected={p:h for p,h in baseline.items() if (p.startswith('src/qgeom/') and 'q1_function' not in p) or p.startswith('workflow/outbox/')}
    cache_inputs={}
    for item in reused:
        path=item['cache']; cache_inputs[path]=sha(ROOT/path)
        meta=read((ROOT/path).with_name('metadata.json'))
        assert meta['arrays_sha256']==cache_inputs[path] if 'arrays_sha256' in meta else True
        cache_inputs[str(Path(path).with_name('metadata.json')).replace('\\','/')]=sha((ROOT/path).with_name('metadata.json'))
    plan=dict(task_id=TASK,config=cfg,config_sha256=sha(ROOT/f'configs/{TASK}.json'),ticket_sha256=ticket_hash,
        protected_sha256=protected,input_sha256=cache_inputs,versions=versions,prior_budget=state['cumulative_numerical_subprocess_seconds'],
        no_prior_NN002_attempt=True,prior_task_status='NN001 READY_FOR_REVIEW; negative findings retained',
        prior_test_exposure=['H7','H8','NN_H9','NN_H10'])
    write(WORK/'prepared_plan.json',plan)
    state['state_version']+=1;state['active_task_id']=TASK;state['authorized_task_ids'].append(TASK)
    state['scientific_status']='AUTHORIZED_NOT_EXECUTED'
    state['per_task_consumption'][TASK]=dict(numerical_subprocess_seconds=0,scientific_attempts=0,repair_cycles_consumed=0,
        task_limit_seconds=300,command_limit_seconds=295,repair_cycle_limit=1,remaining_seconds=300,status='AUTHORIZED_NOT_EXECUTED')
    state['decision_history'].append(dict(date='2026-10-16',actor='Wen',task_id=TASK,decision='AUTHORIZE_CONTROLLED_FUNCTION_COMPARISON',
        source='set calculation time to 300 seconds, perform the next experiment you recommend',ticket_sha256=ticket_hash,limits=cfg['limits']))
    state['branches']['Q1_2B']['function_comparison']=dict(task_id=TASK,status='AUTHORIZED_NOT_EXECUTED')
    write(ROOT/'workflow/state.json',state)
    print(json.dumps(dict(task=TASK,status='PREPARED',new_cases=len(cases),reused_cases=len(reused),versions=versions,ticket_sha256=ticket_hash),indent=2))

if __name__=='__main__': main()
