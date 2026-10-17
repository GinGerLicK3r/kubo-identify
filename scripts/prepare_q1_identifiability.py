"""Stdlib-only preparation of the user-authorized isospectral pilot."""
import csv
import hashlib
import importlib.metadata as md
import json
from pathlib import Path
import random
import shutil
import subprocess

ROOT = Path(__file__).resolve().parents[1]
TASK = 'Q1_2B_ID001'
WORK = ROOT / 'workflow/work' / TASK

def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def write(p, x):
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(x, indent=2, allow_nan=False) + '\n', encoding='utf-8')

def main():
    state = json.loads((ROOT/'workflow/state.json').read_text(encoding='utf-8'))
    assert TASK not in state['authorized_task_ids'] and not WORK.exists(), 'Inspect and reuse prior evidence'
    assert not (ROOT/'workflow/work/runner.lock').exists()
    with (ROOT/'workflow/budget_ledger.csv').open(newline='', encoding='utf-8') as f:
        rows = list(csv.DictReader(f))
    starts = [r['command_id'] for r in rows if r['status']=='STARTED']
    ends = [r for r in rows if r['status']!='STARTED']
    assert sorted(starts)==sorted(r['command_id'] for r in ends)
    assert len(starts)==len(set(starts))
    assert abs(sum(float(r['elapsed_seconds']) for r in ends)-state['cumulative_numerical_subprocess_seconds']) < 1e-8
    assert 600-state['cumulative_numerical_subprocess_seconds'] >= 180
    versions = {n: md.version(n) for n in ('numpy','matplotlib')}
    WORK.mkdir(parents=True)
    paths = subprocess.check_output(['git','ls-files','--cached','--others','--exclude-standard','-z'], cwd=ROOT).decode().split('\0')
    baseline = {p:sha(ROOT/p) for p in paths if p and (ROOT/p).is_file()}
    write(WORK/'baseline_hashes.json',baseline)
    for p in ('AGENTS.md','README.md','scripts/run_task.py','workflow/state.json','workflow/budget_ledger.csv'):
        target = WORK/'before'/p; target.parent.mkdir(parents=True,exist_ok=True)
        shutil.copy2(ROOT/p,target)
    (WORK/'git_status_before.txt').write_text(subprocess.check_output(['git','status','--short'],cwd=ROOT,text=True),encoding='utf-8')
    rng = random.Random(170317)
    textures = []
    for i in range(12):
        textures.append(dict(id=f'I{i+1:02d}', role='identification' if i<8 else 'fresh_test',
            theta0=rng.uniform(.8,2.2),
            theta=[rng.uniform(-.40,.40) for _ in range(4)],
            phi0=rng.uniform(-2,2), phi=[rng.uniform(-.35,.35) for _ in range(4)],
            phases=[rng.uniform(-3,3) for _ in range(8)],
            winding=[[1,0],[0,1],[1,1],[1,-1]][i%4]))
    for i in range(8):
        base = textures[0]
        textures.append(dict(id=f'C{i+1:02d}',role='narrow_control',
            theta0=base['theta0']+rng.uniform(-.005,.005),
            theta=[v+rng.uniform(-.005,.005) for v in base['theta']],
            phi0=base['phi0'], phi=[v+rng.uniform(-.005,.005) for v in base['phi']],
            phases=base['phases'],winding=base['winding']))
    spectra = [dict(id=name,scale=s,tilt=t) for name,s,t in [
        ('S0',.8,[0.,0.,0.]),('S1',.8,[.2,0.,0.]),('S2',1.,[0.,.2,0.]),
        ('S3',1.,[.16,-.14,.08]),('S4',1.3,[.16,-.14,.08]),('S5',1.3,[-.16,.14,-.08])]]
    cfg = dict(task_id=TASK,version='1.0',seed=170317,N=256,refinement_N=128,
        textures=textures,spectra=spectra,r_coefficients=[1.8,.18,.14,.08],
        geometry=['gxy','gxx','Dx_gxy','Dy_gxx'],inputs=['Delta','Sx','Sy'],
        identification_ids=[f'I{i:02d}' for i in range(1,9)],
        fresh_ids=[f'I{i:02d}' for i in range(9,13)],
        narrow_ids=[f'C{i:02d}' for i in range(1,9)],
        refinement_ids=[f'I{i:02d}' for i in range(1,9)]+['I09'],
        sample_rows=1024,finite_q_steps=[.001,.0005],
        tolerances=dict(algebraic=1e-10,derivative=2e-8,finite_q=1e-5,
            geometry_relative=.0075,refinement_ratio_max=.35,rank_relative=1e-10,
            condition_max=1000.,gap_minimum=.5,response_goal=.01,
            coefficient_relative_goal=.05,zero_coefficient_rms_goal=.01),
        limits=dict(task_seconds=180,command_seconds=165,science_soft_seconds=155,
            project_seconds=600,threads=2,workers=1,repair_cycles=1,local_task_mib=180,return_mib=10),
        solver='Batched SVD least squares at each matched spectral point; no regularization or source coefficients',
        scaling='One column RMS across all identification geometries and all N256 points, before labels',
        comparison='Fixed eight narrow textures versus fixed eight diverse textures; no adaptive search',
        transfer='Frozen coefficient tables at matched spectra/momenta, tested on four unseen geometry textures; no spectral interpolation claim',
        forbidden=['source coefficient training labels','analytic geometry fit inputs','neural training','symbolic regression','higher q','nonlinear response'])
    write(ROOT/f'configs/{TASK}.json',cfg)
    ticket = '''# Q1_2B_ID001 — version 1.0

Authorization: Wen said “proceed on the next step you proposed” on 2026-10-17,
referring to matched-spectrum, different-geometry Hamiltonians, coefficient
identifiability, and frozen recovery tests on held-out geometry families.
This authorizes only this bounded pilot; earlier results remain unchanged.

Keep the established reduced static interband q1 Kubo target, e=hbar=a=1,
mu=0, occupied lower and empty upper band, periodic two-dimensional grid.
Construct H=d0 I+r n.sigma with smooth periodic angular textures. Vary n
independently of d0 and r, using the exact immutable manifest in the config.
Eight identification textures, eight narrowly varied rank-only controls,
four fresh-test textures, six shared spectral profiles, N256. Nine N128
geometry refinements: eight identification textures and the first test texture.
Reuse exact fine-grid point labels for nested-grid refinement, with provenance.
No existing completed experiment or exposed final test is rerun.

Before labels, compare full-grid column-scaled singular values and ranks for
the narrow and diverse geometry matrices. Use all eight diverse geometries;
there is no outcome-based selection. Stop before recovery if any diverse
matrix has rank below four or condition above 1000. Do not exclude points.
Recover four coefficient values at each matched spectral point from numerical
projector geometry and independent Kubo labels by SVD least squares. Freeze
all coefficient tables before four new geometry families are evaluated.
Only then compare coefficients with the known source for diagnostics.
No neural fitting, spline fitting, symbolic extraction, higher-order response,
or expansion of cases/grids after outcomes. No universality or uniqueness proof.

Fixed diagnostics: matrix-jet finite differences, finite-q versus derivative
Kubo, exact isospectrality, gaps/occupations, gauge invariance, analytical metric
comparison (diagnostic only), N128/N256 refinement, full pointwise response and
coefficient errors, residuals and conditioning. Accuracy goals remain 1%
response, 5% nonzero coefficient relative error and .01 zero-coefficient RMS.
Accuracy misses are retained scientific findings, not a reason for tuning.
Numerical-quality failures stop the experiment. One coding repair is permitted
before test exposure, preserving failed evidence and cumulative accounting.

New task cap 180 seconds, command cap 165, project cap 600, two numerical
threads and one worker. All numerical subprocesses, tests and plots count.
Use installed dependencies only. Return report, config, full scientific source,
diff, metrics, sample data and local full-data manifest, tests/logs, actual
commands, versions/hashes, updated state and append-only cumulative ledger in
Q1_2B_ID001_return.zip. Stop for review; no automatic next task or acceptance.
'''
    ticketpath=ROOT/f'workflow/inbox/{TASK}.md';ticketpath.write_text(ticket,encoding='utf-8')
    ticket_hash=sha(ticketpath)
    runner=ROOT/'scripts/run_task.py';txt=runner.read_text(encoding='utf-8')
    assert f"'{TASK}':" not in txt
    entry=f"    '{TASK}': dict(task_seconds=180, command_seconds=165, project_seconds=600,\n                     repair_cycles=1, ticket_hash=\"{ticket_hash}\",\n                     test_pattern=\"test_q1_identifiability.py\", plot_script=None),\n"
    runner.write_text(txt.replace('TASKS = {\n','TASKS = {\n'+entry,1),encoding='utf-8')
    protected={p:h for p,h in baseline.items() if p.startswith(('src/qgeom/','workflow/outbox/','configs/','tests/test_q1'))}
    write(WORK/'prepared_plan.json',dict(task_id=TASK,config=cfg,config_sha256=sha(ROOT/f'configs/{TASK}.json'),
        ticket_sha256=ticket_hash,versions=versions,protected_sha256=protected,
        prior_budget=state['cumulative_numerical_subprocess_seconds'],no_existing_attempt=True,
        evidence_reuse='Earlier results reviewed; none has matched spectra with independently varied angular textures. Historical results not recomputed.'))
    state['state_version']+=1;state['active_task_id']=TASK;state['authorized_task_ids'].append(TASK)
    state['scientific_status']='AUTHORIZED_NOT_EXECUTED'
    state['per_task_consumption'][TASK]=dict(numerical_subprocess_seconds=0,scientific_attempts=0,repair_cycles_consumed=0,
        task_limit_seconds=180,command_limit_seconds=165,repair_cycle_limit=1,remaining_seconds=180,status='AUTHORIZED_NOT_EXECUTED')
    state['decision_history'].append(dict(date='2026-10-17',actor='Wen',task_id=TASK,
        decision='AUTHORIZE_MATCHED_SPECTRUM_IDENTIFIABILITY_PILOT',source='proceed on the next step you proposed',
        ticket_sha256=ticket_hash,limits=cfg['limits']))
    state['branches']['Q1_2B']['identifiability_pilot']=dict(task_id=TASK,status='AUTHORIZED_NOT_EXECUTED')
    write(ROOT/'workflow/state.json',state)
    print(json.dumps(dict(task=TASK,config_sha256=sha(ROOT/f'configs/{TASK}.json'),versions=versions,
        prior_project_seconds=state['cumulative_numerical_subprocess_seconds']),indent=2))

if __name__=='__main__':
    main()
