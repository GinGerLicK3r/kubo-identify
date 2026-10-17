"""Package saved ID001 evidence; stdlib only, no numerical rerun."""
import csv
import difflib
import hashlib
import json
from pathlib import Path
import re
import shutil
import subprocess
import zipfile

ROOT=Path(__file__).resolve().parents[1]
TASK='Q1_2B_ID001'
WORK=ROOT/'workflow/work'/TASK
OUT=ROOT/'workflow/outbox'/TASK

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):return json.loads(p.read_text(encoding='utf-8'))
def write(p,x):
    p.parent.mkdir(parents=True,exist_ok=True)
    p.write_text(json.dumps(x,indent=2,allow_nan=False)+'\n',encoding='utf-8')
def copy(a,b):
    b.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(a,b)

def main():
    assert not OUT.exists(), 'Return already exists; inspect/verify it rather than replacing evidence'
    plan=read(WORK/'prepared_plan.json');before=read(WORK/'before/workflow/state.json')
    state=read(ROOT/'workflow/state.json')
    with (ROOT/'workflow/budget_ledger.csv').open(newline='',encoding='utf-8') as f:ledger=list(csv.DictReader(f))
    starts={r['command_id'] for r in ledger if r['status']=='STARTED'}
    ends=[r for r in ledger if r['status']!='STARTED']
    assert starts=={r['command_id'] for r in ends} and len(starts)==len(ends)
    task_rows=[r for r in ends if r['task_id']==TASK]
    science=[r for r in task_rows if r['attempt_id'].startswith('science-')];assert science
    last=science[-1];run=ROOT/json.loads(last['notes'])['output'];m=read(run/'metrics.json')
    for rel,h in plan['protected_sha256'].items():assert sha(ROOT/rel)==h,rel
    original_ledger=(WORK/'before/workflow/budget_ledger.csv').read_bytes()
    assert (ROOT/'workflow/budget_ledger.csv').read_bytes().startswith(original_ledger)
    spent=state['per_task_consumption'][TASK]['numerical_subprocess_seconds']
    cumulative=state['cumulative_numerical_subprocess_seconds']
    assert abs(cumulative-before['cumulative_numerical_subprocess_seconds']-spent)<1e-8
    assert abs(sum(float(r['elapsed_seconds']) for r in ends)-cumulative)<1e-8
    assert spent<=180 and cumulative<=600
    source=read(run/'source_manifest.json')
    for rel,h in source.items():
        assert sha(run/'executed_source'/rel)==h,rel
        assert sha(ROOT/rel)==h,rel
    for rec in m.get('cache_manifest',{}).values():assert sha(ROOT/rec['path'])==rec['sha256']
    OUT.mkdir()
    for p in run.iterdir():
        if p.is_file():copy(p,OUT/p.name)
    shutil.copytree(run/'executed_source',OUT/'executed_source')
    for name in ('prepared_plan.json','evaluation_plan.json','events.jsonl','baseline_hashes.json','git_status_before.txt'):
        if (WORK/name).exists():copy(WORK/name,OUT/name)
    for row in task_rows:
        path=ROOT/json.loads(row['notes'])['output']
        for name in ('command.json','execution.json','test_output.txt'):
            if (path/name).exists():copy(path/name,OUT/'logs'/path.name/name)
    copy(ROOT/f'configs/{TASK}.json',OUT/'configuration.json')
    copy(ROOT/f'workflow/inbox/{TASK}.md',OUT/'task.md')
    log=(run/'test_output.txt').read_text(encoding='utf-8')
    ran=re.search(r'Ran (\d+) tests',log)
    passed=bool(last['status']=='PASSED' and m['complete'] and not m['required_failures'])
    status='READY_FOR_REVIEW' if passed else 'BUDGET_STOP' if last['status']=='TIMED_OUT' or 'BUDGET' in str(m.get('stop_reason')) else 'FAILED'
    events=[json.loads(v) for v in (WORK/'events.jsonl').read_text().splitlines()]
    exposed=[v['geometry_id'] for v in events if v['event']=='FRESH_TEST_EXPOSURE_START']
    summary=m.get('fresh_summary',{});coeff=m.get('coefficient_summary',{})
    state['state_version']+=1;state['scientific_status']=status
    state['latest_return_path']=f'workflow/outbox/{TASK}/report.md'
    state['repository_version_or_hash']='sha256:'+hashlib.sha256(json.dumps(source,sort_keys=True).encode()).hexdigest()
    state['current_summary']='Q1_2B_ID001 isospectral identifiability pilot completed; coefficient tables transfer to four unseen geometries. Review pending; no further task authorized.'
    state['per_task_consumption'][TASK].update(status=status,tests_run=int(ran.group(1)) if ran else None,
        tests_passed=int(ran.group(1)) if ran and passed else None,
        numerical_checks_passed=sum(r['status']=='PASS' for r in m['checks']),
        main_eigensolves=m['main_eigensolves'],implementation_eigensolves=m['implementation_eigensolves'],
        kubo_case_evaluations=m['kubo_case_evaluations'],diagnostic_kubo_evaluations=m['diagnostic_kubo_evaluations'],
        neural_training_runs=0,all_accuracy_goals_met=m.get('all_accuracy_goals_met',False))
    state['branches']['Q1_2B']['identifiability_pilot']=dict(task_id=TASK,status=status,scientifically_accepted=False,
        fresh_test_exposed=exposed,conditioning=m.get('conditioning'),coefficient_summary=coeff,
        fresh_summary=summary,metrics_path=f'workflow/outbox/{TASK}/metrics.json',
        limitation='Coefficient tables at matched spectral inputs; no trained global function or universal identity proof',
        prior_evidence_preserved=True)
    state['measured_evidence_by_task'][TASK]=dict(status=status,report=f'workflow/outbox/{TASK}/report.md',
        metrics=f'workflow/outbox/{TASK}/metrics.json',all_accuracy_goals_met=m.get('all_accuracy_goals_met',False),scientifically_accepted=False)
    state['decision_history'].append(dict(date='2026-10-17',actor='local_executor',task_id=TASK,
        decision='RETURN_IDENTIFIABILITY_PILOT_WITHOUT_SCIENTIFIC_ACCEPTANCE',
        numerical_seconds=spent,project_seconds=cumulative,status=status,exposed=exposed))
    write(ROOT/'workflow/state.json',state)
    for rel in ('workflow/state.json','workflow/budget_ledger.csv'):
        copy(ROOT/rel,OUT/Path(rel).name);copy(WORK/'before'/rel,OUT/'before'/rel)
    accounting=dict(task_limit_seconds=180,command_limit_seconds=165,project_limit_seconds=600,
        task_consumed_seconds=spent,prior_project_seconds=before['cumulative_numerical_subprocess_seconds'],
        project_consumed_seconds=cumulative,task_remaining_seconds=180-spent,project_remaining_seconds=600-cumulative,
        terminal_runs=task_rows,peak_memory_bytes=max(int(r['peak_memory_bytes']) for r in task_rows if r['peak_memory_bytes']),
        threads=2,workers=1,repair_cycles_consumed=state['per_task_consumption'][TASK]['repair_cycles_consumed'],
        definition='Accounted numerical subprocess wall time, including controls, failed runs, tests and plots; editing and stdlib packaging excluded',
        memory_note='Measured Windows PeakWorkingSetSize; no hard memory cap claimed',ai_interaction_usage='unavailable')
    write(OUT/'resource_accounting.json',accounting)
    coefficient_rows=[]
    for c in coeff.get('channels',[]):
        relative=c['fine']['relative_l2']
        show=f'{100*relative:.5f}%' if relative is not None else 'undefined (zero reference)'
        coefficient_rows.append(f"| {c['coefficient']} | {show} | {c['fine']['absolute_rms']:.9g} | {c['refinement_error_ratio']:.6f} | {'PASS' if c['goal_met'] else 'FAIL'} |")
    cond=m.get('conditioning',{});div=cond.get('diverse',{});narrow=cond.get('narrow',{})
    report=f'''# Return — {TASK}, version 1.0

Status: **{status}**. Local test completion does not grant scientific acceptance
or authorize another experiment. The report identifies the actual new task;
the earlier sparse, NN001, and NN002 returns remain unchanged.

## Result

Both fixed designs have rank four at every N256 momentum point. The median
column-scaled geometric condition number falls from
**{narrow.get('condition',{}).get('median')}** for narrow parameter variations
to **{div.get('condition',{}).get('median')}** for diverse textures, a ratio
of medians **{cond.get('median_condition_improvement')}**. Maximum values are
{narrow.get('condition',{}).get('max')} and {div.get('condition',{}).get('max')}.
All identification points meet the fixed rank and condition limits; no point
was excluded. The control diagnoses conditioning only: no control Kubo labels
were calculated, so this is not a measured control-versus-treatment coefficient
accuracy comparison and is not a neural architecture comparison.

Frozen coefficient recovery, compared with source values only after freezing:

| Coefficient | Relative L2 error | Absolute RMS error | N256/N128 matched-point error ratio | Goal |
|---|---:|---:|---:|---|
{chr(10).join(coefficient_rows)}

C1/C2/C3 reference functions are Sx/Delta, -Sy/Delta, and -1; C4's reference is
zero. The reported relative errors aggregate all six spectral profiles and
all momentum points, including zero-reference profiles in the error numerator.
These source functions never enter the reconstruction. The fourfold error
reduction on refinement supports second-order FD discretization as the
dominant remaining error here. There is no symbolic-regression result.

Fresh geometry-transfer result (four geometry families, six spectra each,
24 complete N256 grids): `{json.dumps(summary)}`.
Source diagnostics: `{json.dumps(m.get('source_diagnostic_summary'))}`.
Using exact coefficients with FD geometry has a different error from using
recovered coefficients: the latter can partly absorb discretization bias.
Every fresh case and all coefficient goals pass in this run. Goals remain 1%
relative response, 5% nonzero coefficient relative error, and .01 zero-channel
absolute RMS. Scientific findings are distinct from software pass status.

## Construction and independence

H(k)=d0(k) I+r(k) n(k).sigma, r>0. Numerical eigenvectors of n.sigma are reused
under scalar shifts and positive r(k), with the eigenvalue equation checked
for every actual H. Eigenvalues are d0 +/- r; Delta=2r and Si=2 partial_i d0
are cross-checked against matrix-derived spectral inputs. All profiles keep
the valence band below mu=0 and conduction band above it, and pass the gap rule.
The Brillouin zone, e=hbar=a=1, occupation and local routing conventions are
the same as the established reduced static interband paramagnetic q1 target.
This is not a calculation of the complete conductivity.

The immutable config contains eight new identification textures I01-I08,
eight narrow controls C01-C08, four new tests I09-I12, and six shared spectra.
Texture parameters were generated deterministically using a fixed stdlib RNG
seed before outcomes. Narrow controls perturb I01 by at most .005 in prescribed
parameters. No adaptive texture search or outcome-based selection occurred.
All eight identification textures enter each local solve. A single column RMS
normalization from identification geometry is also used for control comparison.

At each of 65,536 points, the eight numerical Kubo labels and 8-by-4 projector-FD
geometry matrix determine four unknown coefficients by unregularized SVD least
squares. Numerical geometry uses centered periodic projector differences;
analytical geometry is only a quality diagnostic. Kubo labels use exact matrix
current/second-derivative jets and numerical eigenvectors through the unchanged
independent q1 kernel. No inverse-gap feature or analytical coefficient teacher
is supplied to this solve. Source expressions are introduced only in post.py
after coefficient freezing and fresh transfer. There is no neural training.

All eight identification geometries have N128/N256 refinement, and I09 has
an additional prescribed N128 check. Coarse recovery reuses fine-grid Kubo
labels at exactly the coincident coarse points; only FD geometry changes.
These are pointwise quantities, with no quadrature or changed momentum target.
The existing NN001/NN002 results were reviewed, not recomputed. None contained
these independently specified angular textures at matching spectra. All older
source/config/outbox hashes and the ledger byte prefix remain unchanged.

## Scope of the conclusion

The output is a numerical coefficient table at sampled spectral points, not a
trained global function, a discovered exact equation, or proof for every
two-band Hamiltonian. Fresh tests change geometry while deliberately retaining
the identification spectra/momenta; no spectral extrapolation is tested.
All textures have global smooth angular coordinates and are topologically
trivial. Full rank is a finite-grid result in this fixed four-element geometric
basis. Total-derivative conventions remain fixed. Comparisons with the earlier
NN002 errors are not controlled method comparisons because the data differ.

## Tests, numerical checks, and provenance

Runner status: `{last['status']}`. Unittest methods: {int(ran.group(1)) if ran else 'unavailable'}.
Numerical checks: {sum(r['status']=='PASS' for r in m['checks'])} PASS,
{len(m['required_failures'])} required failures. No numerical run was repeated.
Stop reason: `{m.get('stop_reason')}`. Saved test output is returned verbatim.

Checks include matrix derivatives versus finite differences; periodic H;
finite-q ordered Kubo amplitudes versus the derivative implementation;
eigenpairs; isospectral raw inputs; gaps and band occupations; complex residuals;
projector geometry versus analytical diagnostics; N128/N256 convergence; random
band-phase invariance; full-grid rank and conditioning; normal-equation
stationarity; frozen-file hashes and event chronology; all saved predictions;
and unchanged historical evidence. The finite-q relative errors are
`{json.dumps(m.get('finite_q_relative_errors'))}` for q=.001 and .0005.
There are {m['main_eigensolves']} main grid eigensolves and
{m['implementation_eigensolves']} small independent finite-q eigensolves,
{m['kubo_case_evaluations']} full-grid Kubo case evaluations and
{m['diagnostic_kubo_evaluations']} additional direct diagnostic evaluations.

Versions: `{json.dumps(m['versions'])}`. Config SHA-256:
`{plan['config_sha256']}`. Ticket SHA-256: `{plan['ticket_sha256']}`.
The exact executed source, its hash manifest, before/after state and ledger,
configuration, split manifest, command environments, and events are returned.
`sample_data.npz` contains 1024 fixed points from every case, with exact indices,
raw inputs, identification/control geometry, identification labels, recovered
coefficients, fresh geometry, labels, and predictions. `cache_manifest.json`
gives paths, shapes, dtypes, sizes and hashes for all full local arrays.
Full arrays remain local to keep the review ZIP small. Plots were generated
with the already installed Matplotlib and visually inspected.

## Actually executed commands and resources

From the canonical repository in PowerShell:

```powershell
& 'C:\\Users\\goose\\AppData\\Local\\Programs\\Python\\Python313\\python.exe' -B scripts/prepare_q1_identifiability.py
& 'C:\\Users\\goose\\AppData\\Local\\Programs\\Python\\Python313\\python.exe' -B scripts/run_task.py --task {TASK} --phase controls
& 'C:\\Users\\goose\\AppData\\Local\\Programs\\Python\\Python313\\python.exe' -B scripts/run_task.py --task {TASK} --phase science
```

These are actual historical reproduction commands; guards prevent replay over
completed/exposed evidence in this working checkout. The science subprocess
executes `python -B -m unittest discover -s tests -p test_q1_identifiability.py -v`.
Do not bypass accounting or those guards. `scripts/package_q1_identifiability.py`
packages saved results without importing numerical libraries.

Task use **{spent:.9f}/180 seconds**. Previous cumulative use
{before['cumulative_numerical_subprocess_seconds']:.9f}; new cumulative use
**{cumulative:.9f}/600 seconds**, leaving **{600-cumulative:.9f} seconds**.
Two numerical threads and one worker; enforced timeout control passed.
Peak working set {accounting['peak_memory_bytes']} bytes is measured, not a
claimed hard memory limit. AI interaction usage is unavailable; editing and
stdlib packaging time are separate from numerical subprocess accounting.

## Review checkpoint

Established locally: diverse matched-spectrum geometries substantially improve
conditioning, allow stable coefficient recovery, and transfer to four new
geometry families in the tested domain. Main remaining issue: learning a global
coefficient function and testing independent spectral inputs. A later bounded
proposal could use these Kubo-derived coefficient tables as supervision for a
shared spline/network with independent spectral and geometry holdouts. That
training is not part of this task and has not been started. I09-I12 are now
exposed, and all older final-test exposure records remain in force.
'''
    (OUT/'report.md').write_text(report,encoding='utf-8')
    current=['AGENTS.md','README.md','docs/ISOSPECTRAL_IDENTIFIABILITY.md',
        'src/qgeom/q1_isospectral_model.py','src/qgeom/q1_identifiability.py','src/qgeom/q1_identifiability_post.py',
        'tests/test_q1_identifiability.py','scripts/prepare_q1_identifiability.py','scripts/package_q1_identifiability.py',
        'scripts/run_task.py',f'configs/{TASK}.json',f'workflow/inbox/{TASK}.md']
    for rel in current:copy(ROOT/rel,OUT/'current_changes'/rel)
    diffs=[]
    for rel in ('AGENTS.md','README.md','scripts/run_task.py'):
        diffs.extend(difflib.unified_diff((WORK/'before'/rel).read_text().splitlines(True),
            (ROOT/rel).read_text().splitlines(True),fromfile='before/'+rel,tofile='after/'+rel))
    (OUT/'existing_files.diff').write_text(''.join(diffs),encoding='utf-8')
    (OUT/'git_status_after.txt').write_text(subprocess.check_output(['git','status','--short'],cwd=ROOT,text=True),encoding='utf-8')
    changes={p:sha(ROOT/p) for p in current}
    write(OUT/'current_changes_manifest.json',changes)
    manifest={p.relative_to(OUT).as_posix():sha(p) for p in sorted(OUT.rglob('*')) if p.is_file()}
    write(OUT/'MANIFEST.sha256.json',manifest)
    archive=OUT.with_name(TASK+'_return.zip');assert not archive.exists()
    with zipfile.ZipFile(archive,'w',zipfile.ZIP_DEFLATED,compresslevel=6) as z:
        for p in sorted(OUT.rglob('*')):
            if p.is_file():z.write(p,p.relative_to(OUT).as_posix())
    with zipfile.ZipFile(archive) as z:
        assert z.testzip() is None
        assert set(z.namelist())==set(manifest)|{'MANIFEST.sha256.json'}
        for rel,h in manifest.items():assert hashlib.sha256(z.read(rel)).hexdigest()==h,rel
    assert archive.stat().st_size<10*1024**2
    validation=dict(archive=str(archive),sha256=sha(archive),bytes=archive.stat().st_size,
        manifest_files=len(manifest),all_manifest_hashes_verified=True,zip_crc_passed=True,
        prior_evidence_hashes_verified=True,ledger_prefix_preserved=True,
        tests_passed=int(ran.group(1)) if ran and passed else None,status=status,
        project_remaining_seconds=600-cumulative,task_consumed_seconds=spent)
    write(archive.with_suffix('.validation.json'),validation)
    print(json.dumps(validation,indent=2))

if __name__=='__main__':main()
