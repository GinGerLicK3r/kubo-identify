"""Return saved T003 evidence, including a scientific stop; standard library only."""
import csv
import difflib
import hashlib
import json
from pathlib import Path
import re
import shutil
import subprocess
import zipfile

ROOT=Path(__file__).resolve().parents[1];TASK='MITS_DC_T003';WORK=ROOT/'workflow/work'/TASK;OUT=ROOT/'workflow/outbox'/TASK
def read(p):return json.loads(p.read_text(encoding='utf-8'))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def write(p,v):
    p.parent.mkdir(parents=True,exist_ok=True);p.write_text(json.dumps(v,indent=2,allow_nan=False)+'\n',encoding='utf-8')
def copy(a,b):b.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(a,b)
def table(p,rows,fields=None):
    with p.open('w',newline='',encoding='utf-8') as f:
        writer=csv.DictWriter(f,fieldnames=fields or list(rows[0]));writer.writeheader();writer.writerows(rows)

def main():
    assert not (OUT/'report.md').exists() and not OUT.with_name(TASK+'_return.zip').exists(),'Preserve existing completed return'
    plan=read(WORK/'prepared_plan.json');m=read(WORK/'scientific_state.json');state=read(ROOT/'workflow/state.json')
    before=read(WORK/'before/workflow/state.json');cfg=plan['config']
    with (ROOT/'workflow/budget_ledger.csv').open(newline='',encoding='utf-8') as f:ledger=list(csv.DictReader(f))
    starts=[r['command_id'] for r in ledger if r['status']=='STARTED'];ends=[r for r in ledger if r['status']!='STARTED']
    assert sorted(starts)==sorted(r['command_id'] for r in ends) and len(starts)==len(set(starts))
    rows=[r for r in ends if r['task_id']==TASK];runs=[r for r in rows if not r['attempt_id'].startswith('controls-')]
    assert (ROOT/'workflow/budget_ledger.csv').read_bytes().startswith((WORK/'before/workflow/budget_ledger.csv').read_bytes())
    for rel,h in plan['protected_sha256'].items():assert sha(ROOT/rel)==h,rel
    source=read(WORK/'source_manifest.json')
    for rel,h in source.items():assert sha(ROOT/rel)==sha(WORK/'executed_source'/rel)==h,rel
    spent=state['per_task_consumption'][TASK]['numerical_subprocess_seconds'];total=state['cumulative_numerical_subprocess_seconds']
    assert abs(total-before['cumulative_numerical_subprocess_seconds']-spent)<1e-8
    assert abs(total-sum(float(r['elapsed_seconds']) for r in ends))<1e-8
    assert spent<=120 and total<=600 and all(float(r['elapsed_seconds'])<=35 for r in rows)
    # This concrete return is the required stop for a failed fixed validation path.
    assert m['stop_reason'].startswith('NO_ACCEPTABLE_VALIDATION_MODEL')
    assert m.get('selected') is None and not (WORK/'SMOOTH_SELECTION_FREEZE.json').exists()
    assert not any(e['event'] in ('FINAL_TEST_EXPOSURE_START','PREVIOUSLY_EXPOSED_DIAGNOSTIC_START') for e in m['events'])
    assert {r['model'] for r in m['blocks'].values()}=={'M1','M2','M3','M4'}
    status='FAILED';refits=m['support_refits'];best=min(refits,key=lambda r:r['validation_aggregate'])
    assert not any(r['acceptable'] for r in refits)
    OUT.mkdir(exist_ok=True);shutil.copytree(WORK/'executed_source',OUT/'executed_source',dirs_exist_ok=True)
    shutil.copytree(WORK/'before',OUT/'before',dirs_exist_ok=True)
    for name in ('prepared_plan.json','baseline_hashes.json','source_manifest.json','scientific_state.json','events.jsonl',
                 'STOP.json','SMOOTHNESS_FREEZE.json','base_model.json','quadratic_problem.npz','static_checks.log','git_status_before.txt','packaging_failure.log'):
        if (WORK/name).exists():copy(WORK/name,OUT/name)
    copy(WORK/'scientific_state.json',OUT/'metrics.json')
    copy(ROOT/f'configs/{TASK}.json',OUT/'configuration.json');copy(ROOT/f'workflow/inbox/{TASK}.md',OUT/'task.md')
    shutil.copytree(ROOT/'workflow/inbox/mits_dc_smooth_coeff_handoff',OUT/'incoming_handoff',dirs_exist_ok=True)
    tests=[]
    for row in rows:
        folder=ROOT/json.loads(row['notes'])['output']
        for p in folder.iterdir():
            if p.is_file():copy(p,OUT/'logs'/folder.name/p.name)
        log=(folder/'test_output.txt').read_text(encoding='utf-8')
        count=re.search(r'Ran (\d+) tests',log);sk=re.search(r'skipped=(\d+)',log);fail=re.search(r'failures=(\d+)',log);err=re.search(r'errors=(\d+)',log)
        ran=int(count.group(1)) if count else 0;skip=int(sk.group(1)) if sk else 0
        failures=int(fail.group(1)) if fail else 0;errors=int(err.group(1)) if err else 0
        tests.append(dict(attempt=row['attempt_id'],status=row['status'],tests_run=ran,skipped=skip,
            failed=failures,errors=errors,passed=ran-skip-failures-errors))
    for rec in m['blocks'].values():assert sha(ROOT/rec['path'])==rec['sha256']
    for p in sorted((WORK/'cache').glob('*.npz')):copy(p,OUT/'datasets'/p.name)
    cache_manifest=dict(blocks=m['blocks'],
        geometry_files={p.name:dict(sha256=sha(p),bytes=p.stat().st_size) for p in (WORK/'cache').glob('*_geometry.npz')},
        data_arrays=dict(xi_bar=dict(shape=[4096],dtype='float64'),gap=dict(shape=[4096],dtype='float64'),
            G=dict(shape=[4096,5],dtype='float64'),target=dict(shape=[4096],dtype='float64')),
        structures=cfg['structures'],cached_labels_reused=m['label_reuses'],new_raw_label_blocks=m['raw_label_evaluations'],
        final_test_blocks=0,previously_exposed_diagnostic_blocks=0)
    write(OUT/'cache_provenance.json',cache_manifest)
    write(OUT/'spectral_ranges.json',m['spectral_ranges']);table(OUT/'spectral_metric_checks.csv',m['metric_checks'])
    write(OUT/'numerical_checks.json',m['checks'])
    write(OUT/'candidate_coefficients.json',dict(scaled_coefficient_layout='channel-major, xi basis index then gap basis index; gap varies fastest',
        shape=[5,16,10],structure_names=cfg['structures'],scales=m['training_design'],
        physical_conversion='theta_physical[channel] = theta_scaled[channel] * target_scale / structural_scale[channel]',
        model_selected=False,smoothness_path=m['smoothness_path'],group_path=m['group_path'],support_refits=refits))
    table(OUT/'smoothness_path.csv',[dict(index=i,lambda_s=r['lambda_s'],validation_aggregate=r['validation_aggregate'],
        acceptable=r['acceptable'],kkt_normalized=r['kkt_normalized'],objective=r['objective'],method=r['method']) for i,r in enumerate(m['smoothness_path'])])
    table(OUT/'group_path.csv',[dict(index=r['path_index'],lambda_g=r['lambda_g'],lambda_s=r['lambda_s'],
        active_channels=json.dumps([cfg['structures'][i] for i in r['support']]),iterations=r['iterations'],
        newton_polishes=r['newton_polishes'],objective=r['objective'],kkt_normalized=r['kkt_normalized'],converged=r['converged']) for r in m['group_path']])
    table(OUT/'support_refits.csv',[dict(index=i,support=json.dumps([cfg['structures'][j] for j in r['support']]),
        first_lambda_g=r['first_lambda_g'],lambda_s=r['lambda_s'],validation_aggregate=r['validation_aggregate'],
        acceptable=r['acceptable'],kkt_normalized=r['kkt_normalized'],objective=r['objective']) for i,r in enumerate(refits)])
    activity=[];errors=[]
    for kind,records in [('smoothness',m['smoothness_path']),('group',m['group_path']),('support_refit',refits)]:
        for i,r in enumerate(records):
            for a,name in enumerate(cfg['structures']):
                activity.append(dict(candidate_kind=kind,candidate_index=i,channel=name,active=a in r['support'],
                    model_selected=False,lambda_s=r['lambda_s'],lambda_g=r.get('first_lambda_g',r.get('lambda_g'))))
            for block,er in r.get('validation_errors',{}).items():
                errors.append(dict(candidate_kind=kind,candidate_index=i,role='validation',block=block,model_selected=False,**er))
    table(OUT/'channel_activity.csv',activity);table(OUT/'response_errors.csv',errors)
    unavailable={
        'SMOOTH_SELECTION_FREEZE.json':'No support meets validation. Creating this file would incorrectly open the reserved-data gate.',
        'coefficient_surfaces.npz':'The fixed 81x81 surface grid is post-freeze only; no model was frozen.',
        'coefficient_surface_samples.csv':'The fixed 81x81 surface grid is post-freeze only; no model was frozen.',
        'final_test_response_errors':'M7/M8 response/features remain uncomputed because selection failed.',
        'selected_benchmark_refit_reproduction':'No selected benchmark fit exists; the synthetic solver was reproduced deterministically.'}
    write(OUT/'UNPRODUCED_ARTIFACTS.json',unavailable)
    outcome=dict(task_id=TASK,status=status,reason=m['stop_reason'],selected_model=None,
        best_validation_candidate_channels=[cfg['structures'][i] for i in best['support']],
        best_validation_relative_rms=best['validation_aggregate'],best_validation_worst_relative=max(e['relative_l2'] for e in best['validation_errors'].values()),
        selected_smoothness=m['selected_lambda_s'],fresh_test_exposed=False,previously_exposed_diagnostics_evaluated=False,
        no_scientific_setting_changed=True,coefficient_surfaces_produced=False)
    write(OUT/'selection_outcome.json',outcome)
    peak=max(int(r['peak_memory_bytes']) for r in rows if r['peak_memory_bytes'])
    accounting=dict(task_seconds=spent,task_cap=120,project_seconds=total,project_cap=600,prior_project_seconds=plan['prior_budget'],
        task_remaining_seconds=120-spent,project_remaining_seconds=600-total,command_cap_seconds=35,
        threads=2,workers=1,peak_working_set_bytes=peak,repair_cycles=state['per_task_consumption'][TASK]['repair_cycles_consumed'],
        cached_label_reuses=m['label_reuses'],new_raw_label_blocks=m['raw_label_evaluations'],
        smoothness_fits=len(m['smoothness_path']),group_fits=len(m['group_path']),support_refits=len(refits),
        tests=tests,commands=rows,ai_usage='unavailable',
        accounting_definition='All numerical/test subprocess wall time, including controls and failed freeze stage. Standard-library editing/packaging excluded.')
    write(OUT/'resource_accounting.json',accounting)
    already_recorded=any(r.get('task_id')==TASK and r.get('decision')=='RETURN_FAILED_FIXED_SMOOTH_VALIDATION_WITHOUT_FINAL_EXPOSURE' for r in state['decision_history'])
    if not already_recorded:state['state_version']+=1
    state['scientific_status']=status;state['latest_return_path']=f'workflow/outbox/{TASK}/report.md'
    state['repository_version_or_hash']='sha256:'+sha(WORK/'source_manifest.json')
    state['current_summary']='MITS_DC_T003 generic smooth functional-discovery layer implemented; fixed benchmark FAILED validation (best RMS relative 3.357839, worst 7.237479). KKT and geometry pass. No selection freeze or final exposure; M7/M8 remain reserved. Stop for review.'
    state['per_task_consumption'][TASK].update(status=status,tests_passed=sum(t['passed'] for t in tests),
        tests_failed=sum(t['failed'] for t in tests),tests_skipped=sum(t['skipped'] for t in tests),
        numerical_checks_passed=sum(r['passed'] for r in m['checks']),new_raw_label_blocks=m['raw_label_evaluations'],
        cached_label_reuses=m['label_reuses'],smoothness_fits=7,group_path_fits=17,support_refits=len(refits),
        final_test_evaluations=0,scientific_failure=m['stop_reason'],source_answer_comparison=False)
    previous=state['branches']['MITS_DC']['prior_task_record'] if already_recorded else state['branches']['MITS_DC'].copy()
    state['branches']['MITS_DC']=dict(task_id=TASK,status=status,scientifically_accepted=False,prior_task_record=previous,
        functional_method='smooth cubic coefficient surfaces with structural group sparsity',selected_model=None,
        validation_outcome=outcome,reserved_final_models=['M7','M8'],previously_exposed_models=['M1','M2','M3','M4','M5','M6'],
        final_response_feature_exposure=False,source_answer_comparison=False,report=f'workflow/outbox/{TASK}/report.md')
    state['measured_evidence_by_task'][TASK]=dict(report=f'workflow/outbox/{TASK}/report.md',status=status,scientifically_accepted=False)
    if not already_recorded:state['decision_history'].append(dict(date='2026-10-17',actor='local_executor',task_id=TASK,
        decision='RETURN_FAILED_FIXED_SMOOTH_VALIDATION_WITHOUT_FINAL_EXPOSURE',status=status,
        numerical_seconds=spent,cumulative_seconds=total,parameters_retuned=False))
    write(ROOT/'workflow/state.json',state);copy(ROOT/'workflow/state.json',OUT/'state.json');copy(ROOT/'workflow/budget_ledger.csv',OUT/'budget_ledger.csv')
    write(OUT/'source_state_hashes.json',dict(base_commit=plan['base_commit'],incoming_archive_sha256=plan['archive_sha256'],
        supplied_config_sha256=plan['supplied_config_sha256'],config_sha256=plan['config_sha256'],ticket_sha256=plan['ticket_sha256'],
        executed_sources=source,source_manifest_sha256=sha(WORK/'source_manifest.json'),parent_return_sha256=plan['parent_return_sha256'],
        state_before_sha256=sha(WORK/'before/workflow/state.json'),state_after_sha256=sha(ROOT/'workflow/state.json'),
        ledger_before_sha256=sha(WORK/'before/workflow/budget_ledger.csv'),ledger_after_sha256=sha(ROOT/'workflow/budget_ledger.csv'),
        versions=plan['versions'],protected_evidence_preserved=True,ledger_byte_prefix_preserved=True))
    stage_table='\n'.join(f"| {r['lambda_s']:.8g} | {100*r['validation_aggregate']:.6f}% | {r['kkt_normalized']:.6g} |" for r in m['smoothness_path'])
    support_table='\n'.join(f"| {', '.join(cfg['structures'][i] for i in r['support'])} | {100*r['validation_aggregate']:.6f}% | {100*max(e['relative_l2'] for e in r['validation_errors'].values()):.6f}% | No |" for r in refits)
    block_table='\n'.join(f"| {key} | {100*er['relative_l2']:.6f}% | {er['absolute_rms']:.10g} | {er['maximum_absolute']:.10g} |" for key,er in best['validation_errors'].items())
    preflight=next(ROOT/json.loads(r['notes'])['output'] for r in rows if r['attempt_id'].startswith('preflight-'))
    synthetic=read(preflight/'synthetic_recovery.json');synthetic_group=read(preflight/'synthetic_group_solver.json')
    metric_max=max(r['relative_l2'] for r in m['metric_checks']);imag_max=max(r['qa']['label_imaginary_max'] for r in m['blocks'].values())
    minimum_label=min(r['qa']['label_minimum'] for r in m['blocks'].values());kkt_max=max(r['kkt_normalized'] for r in m['group_path'])
    commands='\n'.join("& 'C:\\Users\\goose\\AppData\\Local\\Programs\\Python\\Python313\\python.exe' -B scripts/run_task.py --task MITS_DC_T003 --phase "+r['attempt_id'].rsplit('-',1)[0] for r in rows)
    report=f'''# MITS_DC_T003 return — version 1.0

Status: **FAILED — no acceptable validation model.** The generic smooth
coefficient implementation is complete, but this fixed benchmark does not
meet the scientific accuracy requirement. No final selection was frozen.
M7/M8 response/features remain uncomputed and reserved. Stop for review.

## Result

The best post-group refit has equal-condition RMS validation relative L2
**{100*best['validation_aggregate']:.6f}%** (fraction
{best['validation_aggregate']:.12g}), with worst block
**{100*outcome['best_validation_worst_relative']:.6f}%**. Every M4 block
must be below **1%**. None of the three support refits is acceptable.
The selected smoothness is **lambda_s={m['selected_lambda_s']}**; no final
lambda_g, active-channel set, or coefficient surface was selected.

All seven smoothness fits and 17 group-path points converged. This is an
accuracy failure despite successful solver and geometry checks, not a timeout
or a KKT failure. The fixed setup was not changed to improve the result.
There is no claim of numerical functional recovery, exact formula discovery,
source blindness, or analytical proof.

The user's instruction to implement the supplied handoff authorizes T003 only.
The attachment supplies the numerical specification and information boundary;
its acceptance wording does not itself promote prior checkpoints. Historical
starter-kit observable/finite-difference restrictions are superseded for this
task by its explicit DC/spectral-projector specification. Prior baselines and
evidence remain intact.

## Implementation and information boundary

The generic model uses a 16-by-10 tensor-product cubic B-spline basis on fixed
xi_bar=[-2.6,2.6], gap=[1,12.5]. Knots are uniformly spaced and clamped.
Raw xi_bar and gap are the only spectral inputs. Structural channels are
vpx2, vmx2, gxx, gyy and gxy. No transformed gap coordinate, spectral primitive,
old learned coefficient, source answer, or neural initialization enters the
learner. The existing raw matrix Kubo code and spectral projector backend are
byte-identical. The model imports no physics or neural module.

Knot construction and second-difference roughness were extracted from the
earlier NN002 implementation into spline_basis.py. Its existing wrappers now
call those helpers, and accounted tests verified exact equality against the
preserved old functions. Earlier NN002 experiment tests and output archives
were not rerun or modified. The optional functional dependency is SciPy, which
was already installed; no package was installed.

The sparse training matrix has {m['training_design']['rows']} rows,
{m['training_design']['columns']} columns and
{m['training_design']['nnz']} stored nonzeros. A dense samples-by-parameters
array is not constructed. The saved 800-by-800 quadratic sufficient statistics
are reused by all fits. Structural/y scaling uses training RMS only, without
centering or an intercept; all scales and group weights are recorded.

The exact specified objective combines response least squares, second
differences in both coefficient-grid directions, and a weighted group L2
penalty. A deterministic FISTA solver uses restarts and objective-decreasing
active-group Newton polishing, with global block KKT checking. No extra ridge
term is added. Positive-definite quadratic solves fall back to minimum-norm
least squares if necessary; the actual solve method is recorded per refit.
The KKT normalization and numerical solver limits were frozen before outcomes.
No source-dependent channel pruning or individual-spline LASSO is performed.

The generic public model supports coefficient evaluation in physical units,
prediction, serialization, and domain validation. functional_discovery.py
provides reusable validation/path/refit orchestration. This is the primary
functional-discovery layer; the old energy-library LASSO remains an optional
baseline. The numerical success of this architecture is not established by
the failed benchmark.

## Data, provenance and exposure

All 18 eligible exposed-model cache files were hash-verified during preparation.
Only the 12 M1-M4 blocks needed before selection were loaded as labels; eight
missing mu=-0.8/+0.8 blocks were generated through the existing raw matrix
resolvent/spectral trace. T=.15, Gamma=.18, N64, energy GL160 on [-4,4], and
mu=-1.5/-0.8/0/.8/1.7 stayed fixed. No valid cached label was regenerated.

Training contains 15 blocks from M1-M3; validation contains five M4 blocks.
M5/M6 remain previously exposed diagnostics but were not reevaluated in T003.
M7/M8 have only parameter-based safety bounds checked: 2(m-bx-by) equals
{m['gap_lower_bounds']['M7']:.8g} and {m['gap_lower_bounds']['M8']:.8g}, respectively.
Their eigensystems, features and responses were not evaluated. No new final
response data exists in this return. All observed training/validation spectral
coordinates lie within the fixed domain; ranges are returned without clipping.

Data caches contain only xi_bar, gap, the five raw structures and the target.
Each reused target links to its original T001 file hash and raw-label quality
record. Geometry caches, new raw-label diagnostics, array dimensions and source
hashes are returned. Candidate energy-library columns are not learner inputs.

## Complete fixed validation outcomes

Stage A uses all five channels and lambda_g=0. The minimum RMS M4 error chooses
lambda_s, with the supplied 1e-6 tie window favoring larger smoothness.

| lambda_s | RMS validation relative L2 | Normalized KKT |
|---:|---:|---:|
{stage_table}

Stage B then uses the frozen smoothness and all 17 descending group penalties
from lambda_g,max to 1e-5 times that value. Group weights and lambda_g,max are
computed from training data alone. The exact path, supports, objectives,
iterations and KKT residuals are preserved in group_path.csv and full JSON.
The gxy channel is inactive throughout; no answer-derived removal was applied.

Every distinct nonempty active-channel support was refitted with lambda_g=0
and the selected roughness penalty:

| Refit channels | RMS validation relative L2 | Worst block | Acceptable |
|---|---:|---:|---|
{support_table}

Best candidate block errors (this is an unsuccessful candidate, not a selected model):

| M4 block | Relative L2 | Absolute RMS | Maximum absolute |
|---|---:|---:|---:|
{block_table}

Every candidate's full scaled coefficient array and all block errors are saved.
All structural scales, target scale, knots and physical-restoration rule are
included. Poor results and the failed acceptance test have not been removed.

## Numerical verification and actual failure

Generic synthetic polynomial recovery has response relative error
{synthetic['response_relative']:.12g} and coefficient norm relative discrepancy
{synthetic['coefficient_relative']:.12g}; both pass 1e-10. Its quadratic KKT
residual is {synthetic['kkt']:.12g}. A separate group-sparse synthetic fit with
an identically zero structural channel passes KKT at
{synthetic_group['kkt_normalized']:.12g}, eliminates that channel, and repeats
deterministically with exactly identical output. The fixture is generic,
exactly representable by cubic splines, and unrelated to the target formula.

Partition of unity including boundaries, local tensor support, roughness
vectorization, preserved NN002 helper behavior, physical-unit restoration,
serialization/prediction round-trip, reserved-data gating, no-extra-coordinate
validation, information boundaries and source separation all passed.

For M1/M2/M4, spectral projector vs interband vs analytic diagnostics and both
gauge constructions have maximum relative discrepancy {metric_max:.12g},
below 1e-10. Largest raw-label imaginary residual is {imag_max:.12g}; minimum
real label is {minimum_label:.12g}. Gap and positivity checks pass. All group
KKT residuals are <= {kkt_max:.12g}, below 1e-8. There are
{len(m['checks'])} recorded passing numerical checks.

Across seven stage commands: {sum(t['passed'] for t in tests)} test-method
executions passed, {sum(t['skipped'] for t in tests)} were stage-specific skips,
and {sum(t['failed'] for t in tests)} failed. The failed test is the freeze-stage
completion assertion after the intentional scientific stop:

```text
{m['stop_reason']}
```

Its traceback and original stdout/stderr are preserved. No numerical repair,
retuning or successful-stage rerun occurred. The selected-benchmark refit
reproduction and post-freeze tests were not run because no acceptable selected
model exists. Generic solver determinism was tested as described above.

An administrative packaging attempt failed on a percentage-formatting typo
(`TypeError: int object is not callable`). Its log is preserved. The typo was
corrected and the incomplete packet resumed with idempotent state bookkeeping;
no scientific source, result, threshold or numerical ledger entry changed.

## Freeze-dependent artifacts intentionally absent

No SMOOTH_SELECTION_FREEZE.json was created. Creating one for an unacceptable
candidate would incorrectly open the reserved-data gate. Consequently the
post-freeze 81-by-81 coefficient surfaces and samples were not computed, and
M5-M8 prediction stages did not run. UNPRODUCED_ARTIFACTS.json records each
unavailable artifact and its reason. SMOOTHNESS_FREEZE.json is only the earlier
Stage A regularization choice, not a model-selection freeze. All candidate
spline coefficient blocks remain available for scientific inspection.

## Commands actually executed

From `D:\\Machine Learning And Quantum Geometry\\quantum_geometry_discovery`:

```powershell
& 'C:\\Users\\goose\\AppData\\Local\\Programs\\Python\\Python313\\python.exe' -B scripts/prepare_mits_dc_smooth.py
{commands}
```

The preflight command actually executed synthetic deterministic reproduction;
the remaining commands generated the fixed data and saved paths above. These
are provenance records, not authorization to replay stopped scientific work.
Per-command argv, thread environment, stdout/stderr, timing and return status
are included. The runner refuses further stages while STOP.json exists and
rejects duplicate successful stages.

## Resources and integrity

Task numerical/test use **{spent:.9f}/120 seconds**. Cumulative project use
**{total:.9f}/600 seconds**, leaving **{600-total:.9f} seconds**. The previous
{plan['prior_budget']:.9f} seconds are preserved. All failed-command time and
the control probe are counted. No command exceeded its 35-second cap; two
numerical threads, one worker, CPU only. Peak recorded working set:
{peak} bytes. AI usage is unavailable. No network, external paper lookup,
new dependencies, agents, neural training or symbolic work was used.

Base Git commit `{plan['base_commit']}`; checkout was already dirty. Incoming
archive SHA-256 `{plan['archive_sha256']}`; final execution configuration
SHA-256 `{plan['config_sha256']}`. Supplied configuration is included unchanged
alongside the executable config's predeclared implementation details.
Versions: `{json.dumps(plan['versions'])}`. All executed source hashes match
the current scientific source; no post-execution scientific code correction
was made. All prior protected source/config/outbox hashes and the historical
ledger byte prefix remain intact. No prior checkpoint was promoted.

## Remaining uncertainties

The result does not establish a reliable coefficient surface or compact
physical channel set. Possible limitations include the fixed basis resolution,
joint spectral/structural coverage and the difference between pooled squared
training loss and relative blockwise validation criteria. Small-response blocks
can have large relative errors, but substantial absolute errors also occur.
This task does not isolate a cause: no alternate basis, weighting, sampling,
penalty path or source-answer comparison was attempted. Good synthetic recovery
and small KKT residuals verify numerical implementation aspects; they do not
establish suitability for this physical dataset. Any diagnostic redesign needs
a separately authorized task. This return ends T003 without final exposure.
'''
    (OUT/'report.md').write_text(report,encoding='utf-8')
    current=['AGENTS.md','README.md','pyproject.toml','scripts/run_task.py','scripts/prepare_mits_dc_smooth.py',
        'scripts/package_mits_dc_smooth.py','src/qgeom/spline_basis.py','src/qgeom/smooth_coeff.py',
        'src/qgeom/functional_discovery.py','src/qgeom/mits_dc_smooth_run.py','src/qgeom/q1_function_model.py',
        'tests/test_mits_dc_smooth.py','configs/MITS_DC_T003.json','workflow/inbox/MITS_DC_T003.md',
        'docs/SMOOTH_COEFFICIENT_DISCOVERY.md','workflow/state.json','workflow/budget_ledger.csv']
    baseline=read(WORK/'baseline_hashes.json');changes={};diff=[]
    for rel in current:
        copy(ROOT/rel,OUT/'current_changes'/rel);p=WORK/'before'/rel
        changes[rel]=dict(sha256=sha(ROOT/rel),kind='modified' if p.exists() else 'added',prior_sha256=sha(p) if p.exists() else None)
        if p.exists():diff+=list(difflib.unified_diff(p.read_text(encoding='utf-8').splitlines(True),
            (ROOT/rel).read_text(encoding='utf-8').splitlines(True),fromfile='before/'+rel,tofile='after/'+rel))
    write(OUT/'changed_file_manifest.json',changes);(OUT/'existing_files.diff').write_text(''.join(diff),encoding='utf-8')
    (OUT/'git_status_after.txt').write_text(subprocess.check_output(['git','status','--short'],cwd=ROOT,text=True),encoding='utf-8')
    manifest={p.relative_to(OUT).as_posix():sha(p) for p in sorted(OUT.rglob('*')) if p.is_file()}
    write(OUT/'MANIFEST.sha256.json',manifest);archive=OUT.with_name(TASK+'_return.zip');assert not archive.exists()
    with zipfile.ZipFile(archive,'w',zipfile.ZIP_DEFLATED,compresslevel=6) as z:
        for p in sorted(OUT.rglob('*')):
            if p.is_file():z.write(p,p.relative_to(OUT).as_posix())
    with zipfile.ZipFile(archive) as z:
        assert z.testzip() is None and set(z.namelist())==set(manifest)|{'MANIFEST.sha256.json'}
        for name,h in manifest.items():assert hashlib.sha256(z.read(name)).hexdigest()==h,name
        assert 'SMOOTH_SELECTION_FREEZE.json' not in z.namelist()
    validation=dict(status=status,archive=str(archive),sha256=sha(archive),bytes=archive.stat().st_size,
        manifest_files=len(manifest),all_hashes_verified=True,zip_crc_passed=True,prior_evidence_preserved=True,
        ledger_prefix_preserved=True,fresh_test_exposed=False,task_seconds=spent,project_seconds=total,tests=tests)
    write(archive.with_suffix('.validation.json'),validation);print(json.dumps(validation,indent=2))

if __name__=='__main__':main()
