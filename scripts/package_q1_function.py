"""Package saved NN002 evidence with stdlib only; never recompute science."""
import csv
import difflib
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import zipfile

ROOT=Path(__file__).resolve().parents[1];TASK='Q1_2B_NN002';WORK=ROOT/'workflow/work'/TASK;OUT=ROOT/'workflow/outbox'/TASK
def read(p):return json.loads(p.read_text(encoding='utf-8'))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def write(p,value):
    p.parent.mkdir(parents=True,exist_ok=True);p.write_text(json.dumps(value,indent=2,allow_nan=False)+'\n',encoding='utf-8')
def copy(src,dst):dst.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(src,dst)

def main():
    assert not (ROOT/'workflow/work/runner.lock').exists(), 'Wait for the actual subprocess to terminate'
    state=read(ROOT/'workflow/state.json');plan=read(WORK/'prepared_plan.json');before=read(WORK/'before/workflow/state.json')
    with (ROOT/'workflow/budget_ledger.csv').open(newline='',encoding='utf-8') as f:ledger=list(csv.DictReader(f))
    terminals=[r for r in ledger if r['task_id']==TASK and r['status']!='STARTED']
    science=[r for r in terminals if r['attempt_id'].startswith('science-')];assert science
    last=science[-1];run=ROOT/json.loads(last['notes'])['output'];m=read(run/'metrics.json')
    if OUT.exists():raise RuntimeError('Return already exists; verify/reuse it rather than replace')
    OUT.mkdir()
    for path in run.iterdir():
        if path.is_file() and not path.name.endswith('_predictions.npz'):copy(path,OUT/path.name)
    for path in ('prepared_plan.json','evaluation_plan.json','events.jsonl','baseline_hashes.json','git_status_before.txt'):
        if (WORK/path).exists():copy(WORK/path,OUT/path)
    copy(ROOT/f'configs/{TASK}.json',OUT/'configuration.json');copy(ROOT/f'workflow/inbox/{TASK}.md',OUT/'task.md')
    audits=[r for r in terminals if r['attempt_id'].startswith('audit-')]
    audit_dir=ROOT/json.loads(audits[-1]['notes'])['output'] if audits else None
    audit=read(audit_dir/'audit.json') if audit_dir else None
    if audit_dir:
        for p in audit_dir.iterdir():
            if p.is_file():copy(p,OUT/'saved_source_audit'/p.name)
    source=read(run/'source_manifest.json')
    for rel,h in source.items():
        original=run/'executed_source'/rel
        assert sha(original)==h,rel
        copy(original,OUT/'executed_source'/rel)
        if rel not in ('tests/test_q1_function.py','scripts/run_task.py'):assert sha(ROOT/rel)==h,rel
    for rel,h in plan['protected_sha256'].items():assert sha(ROOT/rel)==h,rel
    cache_manifest=[]
    for p in sorted((WORK/'cache').glob('*.npz')):
        cache_manifest.append(dict(path=p.relative_to(ROOT).as_posix(),sha256=sha(p),bytes=p.stat().st_size,
            contents='raw, geometry, complex label, grid indices' if p.name.endswith('_samples.npz') else
                     'full numerical eigenvalues/eigenvectors and FD geometry' if p.name.endswith('_base.npz') else 'full complex Kubo labels'))
        if p.name.endswith('_samples.npz'):copy(p,OUT/'datasets'/p.name)
    full_predictions=[dict(path=p.relative_to(ROOT).as_posix(),bytes=p.stat().st_size,sha256=sha(p)) for p in sorted(run.glob('*_predictions.npz'))]
    write(OUT/'cache_manifest.json',dict(new_local_files=cache_manifest,full_prediction_files=full_predictions,
        reused_prior_files=plan['input_sha256'],sample_rows_per_case=1024,full_grid_rows_per_case=65536,
        note='All 83 sampled datasets are in datasets/. Full new labels and family bases stay local. Full validation/test predictions stay local. Reused H1-H6 full caches remain in NN001.'))
    complete=bool(m['complete'] and (last['status']=='PASSED' or (audit and audit['passed'] and audits[-1]['status']=='PASSED')))
    status='READY_FOR_REVIEW' if complete else 'BUDGET_STOP' if 'BUDGET' in str(m.get('stop_reason')) or last['status']=='TIMED_OUT' else 'FAILED'
    spent=state['per_task_consumption'][TASK]['numerical_subprocess_seconds'];project=state['cumulative_numerical_subprocess_seconds']
    summary=m.get('fresh_test_summary',{});selected=m.get('selected_neural_model')
    state['state_version']+=1;state['scientific_status']=status;state['latest_return_path']=f'workflow/outbox/{TASK}/report.md'
    state['repository_version_or_hash']='sha256:'+hashlib.sha256(json.dumps(source,sort_keys=True).encode()).hexdigest()
    state['per_task_consumption'][TASK].update(status=status,eigensolves=m.get('eigensolves'),kubo_case_evaluations=m.get('kubo_case_evaluations'),
        cache_reuses=m.get('cache_reuses'),initial_tests_passed=7,initial_tests_failed=1,
        saved_source_audit_passed=bool(audit and audit['passed']),audit_tests_passed=audit['tests_run'] if audit and audit['passed'] else 0,
        checks_passed=sum(c['status']=='PASS' for c in m['checks']))
    state['branches']['Q1_2B']['function_comparison']=dict(task_id=TASK,status=status,scientifically_accepted=False,
        selected_neural_model=selected,fresh_test_summary=summary,neural_seed_stability=m.get('neural_seed_stability'),
        fresh_test_exposed=['F7','F8'] if any('FRESH_TEST_EXPOSURE_START' in l for l in (WORK/'events.jsonl').read_text().splitlines()) else [],
        prior_evidence_preserved=True,retuning_requires_new_test_protocol=True,initial_static_test_false_positive_preserved=True,
        saved_source_audit_passed=bool(audit and audit['passed']),metrics_path=f'workflow/outbox/{TASK}/metrics.json')
    state['decision_history'].append(dict(date='2026-10-17',actor='local_executor',task_id=TASK,decision='RETURN_COMPARISON_WITHOUT_SCIENTIFIC_ACCEPTANCE',
        numerical_seconds=spent,project_seconds=project,status=status,report=f'workflow/outbox/{TASK}/report.md'))
    write(ROOT/'workflow/state.json',state)
    for p in ('workflow/state.json','workflow/budget_ledger.csv'):copy(ROOT/p,OUT/Path(p).name);copy(WORK/'before'/p,OUT/'before'/p)
    accounting=dict(task_limit_seconds=300,command_limit_seconds=295,project_limit_seconds=600,task_consumed_seconds=spent,
        prior_project_seconds=before['cumulative_numerical_subprocess_seconds'],project_consumed_seconds=project,
        project_remaining_seconds=600-project,task_remaining_seconds=300-spent,all_terminal_runs=terminals,
        calculation_definition='Accounted subprocess wall time, including timeout controls, failed runs, tests and plots; editing/packaging excluded.',
        ai_interaction_usage='unavailable',memory='Measured Windows PeakWorkingSetSize; 2 GiB is advisory',threads=2,workers=1)
    write(OUT/'resource_accounting.json',accounting)
    rows=[]
    for name,r in summary.items():
        c=r['coefficient_diagnostics']
        rows.append(f"| {name} | {100*r['equal_case_response_R']:.5f}% | {100*r['maximum_case_response_R']:.5f}% | {100*c[0]['relative_l2']:.3f}% | {100*c[1]['relative_l2']:.3f}% | {100*c[2]['relative_l2']:.3f}% | {c[3]['absolute_rms']:.6g} | {'PASS' if r['response_goal_met'] else 'FAIL'} | {'PASS' if r['coefficient_goal_met'] else 'FAIL'} |")
    case_rows=[]
    for cid,r in m['cases'].items():
        for name,d in r['models'].items():case_rows.append(dict(case_id=cid,role=r['role'],coverage=r['coverage'],rows=r['evaluation_rows'],model=name,**d['response']))
    if case_rows:
        with (OUT/'case_metrics.csv').open('w',newline='',encoding='utf-8') as f:
            w=csv.DictWriter(f,fieldnames=list(case_rows[0]));w.writeheader();w.writerows(case_rows)
    source_errors=[r['source_FD']['relative_l2'] for r in m['cases'].values() if r['role']=='fresh_test']
    report=f'''# Return — {TASK}, version 1.0

Status: **{status}**. Local completion is not scientific acceptance.
This experiment compared free spectral coefficient functions within the four
fixed Q1 geometric structures. It did not attempt geometric-basis discovery,
symbolic regression, higher-order q response or nonlinear response.

## Measured result

Selected neural checkpoint: `{selected}`, chosen only by validation sample error.
All three seeds are retained and reported. Full fresh-test N256 results:

| Model | Equal-case response R | Worst-case response R | C1 relative error | C2 relative error | C3 relative error | C4 absolute RMS | All response <1% | Coefficient criteria |
|---|---:|---:|---:|---:|---:|---:|---|---|
{chr(10).join(rows)}

Coefficient errors use the known source law only after all model freezes.
C1/C2/C3 are aggregated over all 14 fresh cases, including zero-reference cases
in their absolute numerator. C4's reference is zero, so relative error is
undefined. The fixed diagnostic goals are 5% for each nonzero coefficient and
0.01 absolute RMS for C4. Meeting these goals is empirical recovery on this
design, not a uniqueness theorem or proof of an exact formula.

The source expression with the same FD geometry has fresh-case response errors
from {100*min(source_errors):.5f}% to {100*max(source_errors):.5f}%.
Neural seed dispersion: `{json.dumps(m.get('neural_seed_stability'))}`.
Finite spline conditioning: `{json.dumps(m.get('spline_conditioning'))}`.
Rank deficiency/regularization and finite-difference feature error remain
separate issues even if response errors are small.

## Fixed design and independent labels

Reuse: six hash-verified NN001 H1-H6 full datasets; no NN001 fit or old scientific
evaluator was rerun. Controlled additions: four training geometry families at
s=0.8 and 1.2, one validation family at s=1.0, and two newly reserved geometry
families at s=0.95 and 1.1. Each family/scale has zero tilt, opposite x tilts,
opposite y tilts, and opposite mixed tilts. Geometry siblings remain in their
assigned split. Training/validation base geometries were already exposed;
F7/F8 are new geometry families. All 14 F7/F8 outcomes are now exposed forever.

There are 60 training cases (56 new plus 4 reused), 9 validation cases (7 new
plus 2 reused), and 14 fresh cases. The fixed Hamiltonian parameters and exact
sample indices are returned. Each new label is evaluated by the independent
matrix Kubo derivative, not from the source geometric identity. Eigenvectors
are reused under scalar-I shifts and positive rescalings, checking the actual
eigenvalue equation for every case. Exactly {m['eigensolves']} diagonalizations
were made: seven N256 geometry bases and two N128 refinement bases. There were
{m['kubo_case_evaluations']} new full-grid case-label evaluations. Existing
validated numerical geometry was reused for five matching families after an
independent numerical-projector comparison.

All fits use raw Delta/Sx/Sy and the fixed FD geometry. No inverse-gap feature,
source coefficient target, analytical geometry input, imposed linear tilt
factorization, momentum coordinate or Hamiltonian-ID input is supplied.
Training uses 512 fixed points per case, with equal-case normalized pointwise
MSE plus equally normalized opposite-tilt difference MSE (24 training pairs).
Checkpoint/regularization selection uses 1024 fixed points per validation case.
After freezes, all validation and fresh-test cases use the full 65,536-point grid.
Training diagnostics use 1024 points and are explicitly labeled, not presented
as full-grid training accuracy. Three-seed dispersion is not a calibrated
uncertainty interval. No isolated comparison of the new data design versus the
new architecture is claimed; both changed relative to NN001.

## Models and optimization

Spline: cubic tensor-product basis with 8/4/4 basis functions for Delta/Sx/Sy,
four coefficient functions (512 parameters); three prescribed smoothness
strengths with a small positive ridge floor. Solve the linear regularized
normal equations and check stationarity. This uses generic polynomial pieces,
not prescribed physical energy shapes. Selected smoothness:
`{m.get('spline_chosen_smoothness')}`. All candidate results are in metrics.json.

Neural: a local bounded spline MultKAN implementation in installed PyTorch,
not a claim of running or reproducing pykan. Learned cubic spline edges plus
linear residual edges feed eight summed subnodes, tanh bounds, four direct nodes
and two product nodes; a second spline layer outputs four coefficients.
Each function can depend on all three spectral inputs. Three fixed seeds:
1103, 2207, 3301. Up to 5000 Adam steps and a fixed L-BFGS phase per seed, with
a cooperative 48-second optimization window. The task runner enforces the hard
aggregate/command limits; loop-level timing can exceed its window by a current
operation. Exact step/closure counts, stops and times:

```json
{json.dumps(m.get('neural_runs'),indent=2)}
```

Input scaling uses training samples only, with a 10% domain margin. The neural
spline branches clamp beyond their domain while retaining linear residuals;
the spline baseline extrapolates its boundary polynomial. Full-case input
out-of-domain fractions are reported, so any such limitation remains visible.

## Verification and failures

Original science-runner status `{last['status']}`; {sum(c['status']=='PASS' for c in m['checks'])}
numerical/implementation checks passed; {len(m['required_failures'])} required
checks failed. The initial unittest batch passed 7 of 8 tests. Its remaining
static test incorrectly searched for the substring `source_coefficients` and
matched the metadata keyword `source_coefficients_used=False`. This exact failed
output is retained. A separate accounted stdlib-only source audit passed all
4 tests, checked executable AST calls/imports, verified the original NN001
cache hashes, and verified immutable scientific source, weights and chronology.
The current static test now inspects executable calls. No physics, fitting,
prediction or scientific test batch was rerun. Both the original executed test
and its later correction are returned separately. The initial runner failure
is not erased or relabeled as an initially passing eight-test batch.
Tests cover Torch splines against independent SciPy splines, partition of unity,
autograd and geometric-head gradients, Kubo contraction checks, gaps/occupations,
projector-metric accuracy, N128/N256 refinement, gauge tests, checkpoint reload,
training-only normalization, freeze/exposure chronology, full fresh prediction
errors, and unchanged prior evidence. Every scientific goal flag is preserved
even when the software tests pass. No post-test retraining was performed.
Stop reason: `{m.get('stop_reason')}`.

The initial read-only lookup of addendum/charter under workflow/ was absent;
the actual starter-kit files were located and read before implementation.
No calculation depended on those failed path lookups.

## Actual execution and accounting

Executed from the canonical repository in PowerShell:

```powershell
& 'C:\\Users\\goose\\AppData\\Local\\Programs\\Python\\Python313\\python.exe' -B scripts\\run_task.py --task {TASK} --phase controls
& 'C:\\Users\\goose\\AppData\\Local\\Programs\\Python\\Python313\\python.exe' -B scripts\\run_task.py --task {TASK} --phase science
& 'C:\\Users\\goose\\AppData\\Local\\Programs\\Python\\Python313\\python.exe' -B scripts\\run_task.py --task {TASK} --phase audit
```

These are recorded reproduction commands, not instructions to rerun exposed
tests in the current ledger. The live runner refuses duplicate valid evidence.
New task consumption: **{spent:.6f}/300 seconds**. Prior project consumption:
{before['cumulative_numerical_subprocess_seconds']:.6f} seconds. Updated project:
**{project:.6f}/600 seconds**, leaving {600-project:.6f} seconds. No reset.
The configured science command limit is 295 seconds. Controls, failed attempts,
tests and plots count; editing/packaging and unmeasurable AI usage are separate.
CPU only; two numerical threads, one worker; Windows Job containment and timeout.
No dependency installation, paid service or external training API was used.

## Artifacts and interpretation

The return includes metrics, all 83 sampled datasets, numeric model checkpoints,
coefficient samples, configuration, exact executed source, source hashes,
provenance, test output, commands, state and cumulative ledger. Full new labels,
base eigenvectors/geometry and full validation/test predictions remain locally
with paths and hashes in cache_manifest.json. No scientific arrays are rebuilt
by packaging. Existing sparse and NN001 results remain immutable.

![Response errors](response_comparison.png)
![Coefficient functions](coefficient_comparison.png)
![Training histories](training_history.png)

The next scientific decision should use coefficient errors and seed stability
alongside response errors. Accurate but seed-dependent coefficients indicate
remaining ambiguity. Stable accurate functions would justify a separately
authorized symbolic-regression task. This return starts no next experiment.
'''
    (OUT/'report.md').write_text(report,encoding='utf-8')
    provenance=dict(task_id=TASK,git_head=subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip(),
        versions=m['versions'],configuration_sha256=plan['config_sha256'],ticket_sha256=plan['ticket_sha256'],
        source_manifest_sha256=sha(OUT/'source_manifest.json'),plan_sha256=sha(WORK/'evaluation_plan.json'),
        freeze_sha256=m.get('model_freeze_sha256'),old_protected_files_verified=len(plan['protected_sha256']),
        execution_status=last['status'],source_audit=audit,all_runs=terminals)
    write(OUT/'provenance.json',provenance)
    changed=['AGENTS.md','README.md','docs/FUNCTION_COMPARISON.md','scripts/run_task.py','scripts/prepare_q1_function.py','scripts/package_q1_function.py','scripts/audit_q1_function.py','tests/test_q1_function.py',
        'src/qgeom/q1_function.py','src/qgeom/q1_function_data.py','src/qgeom/q1_function_model.py','src/qgeom/q1_function_post.py',
        f'configs/{TASK}.json',f'workflow/inbox/{TASK}.md']
    diff=[]
    for rel in changed:
        old=WORK/'before'/rel;old_lines=old.read_text(encoding='utf-8').splitlines(keepends=True) if old.exists() else []
        diff.extend(difflib.unified_diff(old_lines,(ROOT/rel).read_text(encoding='utf-8').splitlines(keepends=True),fromfile='a/'+rel if old.exists() else '/dev/null',tofile='b/'+rel))
        copy(ROOT/rel,OUT/'current_changes'/rel)
    (OUT/'changes.diff').write_text(''.join(diff),encoding='utf-8')
    manifest={p.relative_to(OUT).as_posix():dict(sha256=sha(p),bytes=p.stat().st_size) for p in OUT.rglob('*') if p.is_file()}
    write(OUT/'MANIFEST.json',dict(task_id=TASK,files=manifest))
    archive=OUT.with_name(TASK+'_return.zip')
    with zipfile.ZipFile(archive,'x',compression=zipfile.ZIP_DEFLATED,compresslevel=7) as z:
        for p in sorted(OUT.rglob('*')):
            if p.is_file():z.write(p,arcname=TASK+'/'+p.relative_to(OUT).as_posix())
    with zipfile.ZipFile(archive) as z:
        assert z.testzip() is None
        for rel,rec in manifest.items():assert hashlib.sha256(z.read(TASK+'/'+rel)).hexdigest()==rec['sha256']
    local_bytes=sum(p.stat().st_size for p in WORK.rglob('*') if p.is_file())
    validation=dict(task_id=TASK,zip_sha256=sha(archive),zip_bytes=archive.stat().st_size,manifest_files_verified=len(manifest),
        crc_valid=True,local_task_bytes=local_bytes,return_under_10MiB=archive.stat().st_size<=10*1024**2,local_under_180MiB=local_bytes<=180*1024**2,
        budget_under_300_seconds=spent<=300,cumulative_ledger_preserved=project>=before['cumulative_numerical_subprocess_seconds'])
    write(archive.with_suffix('.validation.json'),validation)
    assert validation['return_under_10MiB'] and validation['local_under_180MiB'] and validation['budget_under_300_seconds']
    print(json.dumps(validation,indent=2))

if __name__=='__main__':main()
