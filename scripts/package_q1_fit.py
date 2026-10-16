"""Package saved Q1_2B_T002 evidence without numerical imports or refitting."""
import csv
import difflib
import hashlib
import json
from pathlib import Path
import shutil
import zipfile

ROOT=Path(__file__).resolve().parents[1]
WORK=ROOT/'workflow/work/Q1_2B_T002'
OUT=ROOT/'workflow/outbox/Q1_2B_T002'
ARCHIVE=ROOT/'workflow/outbox/Q1_2B_T002_return.zip'
REVIEW=ROOT/'workflow/inbox/Q1_2B_review_fit_proposal'


def read(p):return json.loads(p.read_text(encoding='utf-8'))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()


def save(p,value):
    p.parent.mkdir(parents=True,exist_ok=True)
    p.write_text(json.dumps(value,indent=2,allow_nan=False)+'\n',encoding='utf-8')


def copy(src,dst):
    dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(src,dst)


def sizes():
    return {p.relative_to(ROOT).as_posix():p.stat().st_size for p in ROOT.rglob('*')
            if p.is_file() and '.git' not in p.parts and '__pycache__' not in p.parts}


def main():
    assert not ARCHIVE.exists() and not (OUT/'report.md').exists(),'Preserve existing return'
    runs=sorted(WORK.glob('science-*'));controls=sorted(WORK.glob('controls-*'))
    assert len(runs)==len(controls)==1
    run,control=runs[0],controls[0]
    m=read(run/'metrics.json');execution=read(run/'execution.json');probe=read(control/'execution.json')
    assert m['complete'] and not m['required_failures'] and execution['status']=='PASSED'
    assert m['actual_fit_calls']==6 and m['actual_unscaled_svd_calls']==3 and m['new_physics_evaluations']==0
    assert probe['status']=='CONTROL_VERIFIED'
    assert sha(OUT/'predictions.npz')==m['predictions']['sha256']
    freeze=read(WORK/'FIT_FREEZE.json');assert sha(WORK/'FIT_FREEZE.json')==m['freeze_sha256']
    plan=read(WORK/'fit_plan.json');old=read(WORK/'old_file_manifest.json')
    for rel,h in {**plan['input_sha256'],**plan['code_sha256']}.items():assert sha(ROOT/rel)==h,rel
    unchanged=[p for p in old if p not in plan['mutable_old_paths']]
    assert all(sha(ROOT/p)==old[p]['sha256'] for p in unchanged)
    ledger=ROOT/'workflow/budget_ledger.csv'
    assert ledger.read_bytes().startswith((WORK/'before/workflow/budget_ledger.csv').read_bytes())
    with ledger.open(newline='',encoding='utf-8') as stream:events=list(csv.DictReader(stream))
    starts={r['command_id'] for r in events if r['status']=='STARTED'}
    ends=[r for r in events if r['status']!='STARTED']
    assert starts=={r['command_id'] for r in ends} and len(starts)==len(ends)
    task_ends=[r for r in ends if r['task_id']=='Q1_2B_T002'];assert len(task_ends)==2
    state_path=ROOT/'workflow/state.json';state=read(state_path);before=read(WORK/'before/workflow/state.json')
    task=state['per_task_consumption']['Q1_2B_T002'];spent=task['numerical_subprocess_seconds'];total=state['cumulative_numerical_subprocess_seconds']
    assert abs(total-before['cumulative_numerical_subprocess_seconds']-spent)<1e-7
    assert abs(spent-sum(float(r['elapsed_seconds']) for r in task_ends))<1e-7
    for p in run.iterdir():
        if p.is_file():copy(p,OUT/p.name)
    for p in control.iterdir():
        if p.is_file():copy(p,OUT/'control_probe'/p.name)
    for name in ('fit_plan.json','fit_plan.sha256','FIT_FREEZE.json','fit_events.jsonl','old_file_manifest.json','preflight.json','authorized_state.json'):
        copy(WORK/name,OUT/name)
    for source,destination in ((WORK/'executed_source',OUT/'executed_source'),(WORK/'before',OUT/'before'),(REVIEW,OUT/'incoming_review')):
        shutil.copytree(source,destination)
    for rel in ('scripts/prepare_q1_fit.py','scripts/package_q1_fit.py','AGENTS.md','README.md'):
        copy(ROOT/rel,OUT/'administrative'/rel)
    historical=ROOT/'workflow/outbox/Q1_2B_T001_return.validation.json'
    if historical.exists():copy(historical,OUT/'administrative/T001_delivery_validation.json')
    # Small records only; do not copy the accepted T001 pointwise NPZs.
    for name in ('SCOPE_AMENDMENT.md','SOURCE_CONTRACT.md','ANALYTIC_NOTES.md'):
        copy(ROOT/'workflow/inbox/Q1_2B_restart'/name,OUT/'source_context'/name)
    source_digest=hashlib.sha256(json.dumps(plan['code_sha256'],sort_keys=True).encode()).hexdigest()
    primary=m['fits'][0]
    state['state_version']=15;state['scientific_status']='READY_FOR_REVIEW'
    state['latest_return_path']='workflow/outbox/Q1_2B_T002/report.md'
    state['repository_version_or_hash']='sha256:'+source_digest
    state['current_summary']='Q1_2B stage 1 accepted. Stage 2 completed six saved-data fits and is READY_FOR_REVIEW; descriptive targets passed. No new physics or stage 3 authorized.'
    task.update(status='READY_FOR_REVIEW',fitting_problems=6,unscaled_svd_diagnostics=3,new_physics_evaluations=0,
                repeated_valid_fits=0,test_methods_passed=8,checks_passed=len(m['checks']),matches_source=m['matches_source'])
    state['branches']['Q1_2B'].update(status='READY_FOR_REVIEW',active_task_id='Q1_2B_T002',accepted_stages=[1],
        latest_return_path=state['latest_return_path'],pending_review='Stage 2 coefficient estimation on calibration arrays',
        primary_fit_id='FULL_N128',primary_beta=primary['beta'],fit_freeze_sha256=m['freeze_sha256'],
        fit_freeze_path='workflow/work/Q1_2B_T002/FIT_FREEZE.json',matches_source=m['matches_source'],
        later_steps_authorized=False,unresolved_issues=['Stage 2 scientific review pending.','All three controls share one geometry; new-case transfer is untested.'])
    state['measured_evidence_by_task']['Q1_2B_T002']=dict(task_id='Q1_2B_T002',tests_passed=8,checks_passed=len(m['checks']),
        checks_failed=0,fitting_problems=6,unscaled_svd_diagnostics=3,new_physics_evaluations=0,
        primary_fit_id='FULL_N128',primary_beta=primary['beta'],matches_source=m['matches_source'],
        descriptive_targets=m['descriptive_targets'],scientifically_accepted=False,metrics_path='workflow/outbox/Q1_2B_T002/metrics.json')
    state['decision_history'].append(dict(date='2026-10-15',actor='local_executor',decision='RETURN_Q1_2B_T002_READY_FOR_REVIEW_AND_STOP',
        scientific_batches=1,repair_cycles=0,fitting_problems=6,new_physics_evaluations=0,matches_source=m['matches_source'],
        primary_fit_id='FULL_N128',fit_freeze_sha256=m['freeze_sha256'],scientifically_accepted=False))
    state['unresolved_questions']=[q for q in state['unresolved_questions'] if not q.startswith('Q1_2B_T002 fitting')]
    state['unresolved_questions'].append('Online review of Q1_2B_T002 is pending. Coefficient recovery is restricted to the supplied basis and calibration geometry; no stage 3 authorized.')
    save(state_path,state)
    immutable=dict(old_files_verified=len(unchanged),unchanged=True,mutable_old_paths=plan['mutable_old_paths'],
        ledger_old_prefix_preserved=True,unmatched_starts=[],
        T001_array_files_verified=9,T001_field_hashes_verified=189,T001_scientific_files_unchanged=True,
        exposed_absorption_test_log_sha256=sha(ROOT/'workflow/work/CP4_T001/test_exposure.jsonl'),
        fit_freeze_before_diagnostics=True,fit_freeze_unchanged=True)
    save(OUT/'immutability_checks.json',immutable)
    env=read(run/'environment.json');commands=[f"& '{env['executable']}' -B scripts/run_task.py --task Q1_2B_T002 --phase {p}" for p in ('controls','science')]
    (OUT/'reproduction_commands.txt').write_text('\n'.join(commands)+'\n\nCompleted commands only. Reuse the saved results; the runner refuses a duplicate successful batch.\n',encoding='utf-8')
    provenance=dict(task_id='Q1_2B_T002',ticket_sha256=sha(ROOT/'workflow/inbox/Q1_2B_T002.md'),
        source_review_sha256=sha(REVIEW/'Q1_2B_T001_REVIEW_RECORD.json'),
        T001_archive_sha256=read(REVIEW/'Q1_2B_T001_REVIEW_RECORD.json')['source_archive_sha256'],
        inputs_manifest_sha256=sha(REVIEW/'INPUTS.json'),plan_sha256=sha(WORK/'fit_plan.json'),
        fit_freeze_sha256=m['freeze_sha256'],source_digest=source_digest,code_sha256=plan['code_sha256'],
        input_sha256=plan['input_sha256'],fit_fields=['Phi_FD','real(Y_K) after imaginary QA'],
        primary_role_fixed_before_fits=True,source_comparison_after_freeze=True,
        data_role='Calibration: three controls share one geometry. Cross-resolution rows are not held-out tests.',
        predictions=m['predictions'],T001_inputs_duplicated=False,AI_usage='unavailable',
        git='Existing untracked project with no commits; no commit created.')
    save(OUT/'provenance.json',provenance)
    changed=['src/qgeom/q1_fit.py','src/qgeom/q1_fit_evaluate.py','tests/test_q1_fit.py','configs/Q1_2B_T002.json',
             'scripts/prepare_q1_fit.py','scripts/package_q1_fit.py','scripts/run_task.py','AGENTS.md','README.md']
    diff=[]
    for rel in changed:
        p=WORK/'before'/rel
        prior=p.read_text(encoding='utf-8').splitlines(keepends=True) if p.exists() else []
        current=(ROOT/rel).read_text(encoding='utf-8').splitlines(keepends=True)
        diff.extend(difflib.unified_diff(prior,current,fromfile='a/'+rel if prior else '/dev/null',tofile='b/'+rel))
    (OUT/'changes.diff').write_text(''.join(diff),encoding='utf-8')
    own=[r for r in m['evaluations'] if r['category']=='own_grid_calibration']
    target=m['descriptive_targets'];checks=len(m['checks'])
    report=f'''# Return - Q1_2B_T002, version 1.0

Status: **READY_FOR_REVIEW**. matches_source={str(m['matches_source']).lower()}.
Stage 1 remains accepted; stage 2 is not yet scientifically accepted.
State versions: 13 before -> 14 authorized -> 15 returned.
Ticket SHA-256: `{provenance['ticket_sha256']}`.
Plan SHA-256: `{provenance['plan_sha256']}`.
Fit-freeze SHA-256: `{m['freeze_sha256']}`.
Executed-source digest: `{source_digest}`; component hashes are in provenance.json.

## 1. What actually ran

One shared fit/test batch performed exactly six unique numpy.linalg.lstsq calls
and three unscaled SVD-only diagnostics. Eight tests and all {checks} checks
passed. There were zero Hamiltonian/eigensolver/projector/q-evaluation calls,
old-suite reruns, synthetic fits, regularization searches, repairs or neural runs.
All nine existing T001 files and 189 fields passed shape/dtype/hash verification.

Order: FULL_N128 (predeclared primary), FULL_N64, FULL_N32, DROP_PHI1_N128,
DROP_PHI2_N128, DROP_PHI3_N128. The full fits used 49,152, 12,288 and 3,072
pointwise rows respectively; every N128 ablation used the same 49,152 rows.
All C0/CX/CY points were retained in case order and C-order momentum flattening.

The science attempt {execution['attempt_id']} / {execution['command_id']} ran
{execution['start_utc']} through {execution['end_utc']} UTC. The charged control
probe verified the registered task before this batch. Actual logs and call-audit
records are included. No dependency was installed and no plot was generated.

## 2. Scientific result

The primary numerical-feature predictor is

    Y_hat = {primary['beta'][0]:.17g} Phi1
            {primary['beta'][1]:+.17g} Phi2
            {primary['beta'][2]:+.17g} Phi3.

The largest absolute coefficient difference from (1,-1,-1) is
{target['maximum_coefficient_error']:.17g} ({100*target['maximum_coefficient_error']:.6f}% of unit source magnitude),
below the predeclared 0.05 target. The worst individual primary calibration
relative L2 error is {100*target['maximum_primary_case_relative_l2']:.6f}%, below 2%.
Both descriptive pilot targets pass. They were not solver acceptance tests and
were evaluated only after all six results were frozen.

This estimates three coefficients in the supplied basis for one shared geometry
and three scalar-tilt controls. It is not unrestricted symbolic discovery or
new-Hamiltonian generalization. The observable remains the symmetric first-q
coefficient of the reduced static interband paramagnetic kernel; it is not a
completed physical symmetric conductivity or a nonzero first-q Hall response.

## 3. Evidence tables

Coefficients retain full precision in FIT_FREEZE.json and coefficients.json/CSV.
Errors below are percentages of full-grid relative L2 against the original
complex Y_K. evaluations.csv stores all label norms, absolute RMS/max errors and
MSE values for 57 records: 18 own-grid case + 6 pooled, 6 cross-resolution,
9 fixed-fit analytic-feature and 18 unfitted-source records.

| Fit | A | B | C | C0 error % | CX error % | CY error % | Pooled error % |
|---|---:|---:|---:|---:|---:|---:|---:|
'''
    for f in m['fits']:
        errors=[next(r['relative_l2']*100 for r in own if r['fit_id']==f['fit_id'] and r['case_id']==c) for c in ('C0','CX','CY','POOLED')]
        report+='| '+f['fit_id']+' | '+' | '.join(f'{x:.12g}' for x in f['beta'])+' | '+' | '.join(f'{x:.6f}' for x in errors)+' |\n'
    report+='\nSigned coefficient errors (fitted minus source; no snapping or extrapolation):\n\n| Fit | dA | dB | dC |\n|---|---:|---:|---:|\n'
    for f in m['fits']:report+='| '+f['fit_id']+' | '+' | '.join(f'{x:+.12g}' for x in f['signed_source_coefficient_error'])+' |\n'
    report+='\nFixed primary coefficients applied to coarser numeric features (calibration only):\n\n| Grid | C0 error % | CX error % | CY error % |\n|---|---:|---:|---:|\n'
    for n in (32,64):
        errors=[next(r['relative_l2']*100 for r in m['evaluations'] if r['category']=='cross_resolution_calibration' and r['N']==n and r['case_id']==c) for c in ('C0','CX','CY')]
        report+='| '+str(n)+' | '+' | '.join(f'{x:.6f}' for x in errors)+' |\n'
    report+='\nPost-freeze diagnostics; every fitted analytic prediction uses its same-grid full fit:\n\n| Grid | Case | Source on FD error % | Source on analytic error % | Fixed fitted on analytic error % |\n|---|---|---:|---:|---:|\n'
    for n in (32,64,128):
        for c in ('C0','CX','CY'):
            errors=[next(r['relative_l2']*100 for r in m['evaluations'] if r['category']==cat and r['N']==n and r['case_id']==c)
                    for cat in ('unfitted_source_numeric','unfitted_source_analytic','fixed_fit_analytic_diagnostic')]
            report+=f'| {n} | {c} | '+ ' | '.join(f'{x:.9g}' for x in errors)+' |\n'
    report+='\nAblation loss increases are on the same N128 calibration data:\n\n| Omitted feature | Pooled MSE | Increase from full |\n|---|---:|---:|\n'
    for a in m['ablations']:report+=f"| {a['omitted_feature']} | {a['ablation_pooled_mse']:.12g} | {a['mse_increase']:.12g} |\n"
    report+=f'''
The full pooled MSE is {m['ablations'][0]['full_pooled_mse']:.12g}. All ablations
increase it beyond rounding tolerance {m['ablations'][0]['rounding_tolerance']:.12g}.
Dropping Phi1 principally affects CX; dropping Phi2 affects CY; dropping Phi3
removes the C0 derivative signal (100% relative error). This supports usefulness
within the supplied library and controls, not unrestricted physical uniqueness.

## 4. Independent verification and numerical limitations

The fitting function receives only scaled numeric design, real labels and
retained-column indices. Column RMS values are computed once per grid with no
centering or label scaling. N128 ablations reuse the full N128 scales. The solver
uses rcond=1e-12 and SVD-based lstsq; no normal-equation inversion, source-vector
initialization, sign constraint, intercept, feature addition or analytic-feature
fit is present. Real labels are extracted only after checking each complex
imaginary residual. Error reports keep the original complex labels.

All full/reduced solves have rank 3/2. The scaled condition numbers are within
rounding of 1 for these controls. The raw three-column condition numbers and
RMS scales are:

| Grid | Raw condition | RMS Phi1 | RMS Phi2 | RMS Phi3 |
|---|---:|---:|---:|---:|
'''
    for d in m['conditioning']:report+=f"| {d['N']} | {d['raw_condition_number']:.12g} | "+' | '.join(f'{x:.12g}' for x in d['column_rms'])+' |\n'
    report+=f'''
Exactly one raw full-library SVD was performed per grid. Reduced models have
their scaled singular values from their own allowed least-squares call; no
additional raw ablation SVD was performed. Singular values, rank convention and
conditioning fingerprints are in metrics.json.

Maximum restoration residual: {max(f['restoration'] for f in m['fits']):.9e}.
Maximum stationarity residual: {max(f['stationarity'] for f in m['fits']):.9e}.
Both are <=1e-10 using the ticket's denominators. Tests reconstructed all 17
saved prediction vectors in original units, all 57 complex-label error records,
exact excluded-column zeros, nesting inequalities and freeze/event ordering.
Eigensolvers/inversions were guarded to fail, and physics imports were blocked.

Coefficients approach the source values with grid refinement in these measured
results; no monotonicity was required or extrapolation performed. The numerical
fit partly compensates for finite-difference feature error. For example, the
N128 C0 fit error on FD features is 0.670574%, while the same frozen coefficient
on analytic features gives 0.771504%. The unfitted source combination on analytic
features remains at numerical precision. These diagnostics cannot replace the
primary numeric-feature result or establish independent formula discovery.

## 5. Resource accounting

Science/test subprocess: {float(execution['elapsed_seconds']):.9f} s.
Control subprocess: {float(probe['elapsed_seconds']):.9f} s, including startup and
termination overhead around a 1.0-second intentional timeout. Task total:
{spent:.9f}/30 s; remaining {30-spent:.9f} s. Project total:
{total:.9f}/600 s; remaining {600-total:.9f} s. The prior project usage
{before['cumulative_numerical_subprocess_seconds']:.9f} s is preserved. No repair was used.

The 15-second per-command cap, remaining budgets, project lock, one-worker
Windows Job Object and two-thread environment caps were enforced by the runner.
Science PeakWorkingSetSize was {execution['peak_memory_bytes']} bytes. The 2 GiB
memory target remains advisory. AI usage/cost: unavailable. Administrative file
inspection, editing and packaging are separate from numerical subprocess time.
The control marker retains its legacy CP2_CAPS_OK text, but explicitly checks
the new QGEOM_TASK_ID and all seven thread caps.

Prediction storage is {m['predictions']['bytes']} compressed bytes, written once
at its final packet path. No T001 NPZ was duplicated. The return, new-task and
retained-project caps are 5/8/100 MiB. resource_accounting.json records pre-seal
actual totals and the final sibling Q1_2B_T002_return.validation.json records
archive bytes/hash/CRC and final storage gates. No older evidence was deleted.

## 6. Reproduction, files and provenance

Actual successful commands from the existing project root:

```powershell
{commands[0]}
{commands[1]}
```

These document a completed batch; the runner refuses duplicate successful fits.
Do not reset its state or ledger. Python {env['python'].split()[0]}, NumPy
{env['numpy']}, standard-library unittest, {env['platform']}. No installs occurred.

New scientific code: src/qgeom/q1_fit.py and q1_fit_evaluate.py; tests/test_q1_fit.py;
configs/Q1_2B_T002.json. run_task.py adds the ticket registration and decisive
rank/linear-algebra/input stop names. prepare_q1_fit.py and package_q1_fit.py are
administrative. All small code/tests, the actual diff, frozen plan and original
review/input manifest are included. Pre-existing untracked work was preserved;
no commit is claimed.

FIT_FREEZE.json contains all six unrounded original/scaled coefficient vectors,
supports, scales, ranks and input/code hashes, with FULL_N128 fixed as primary.
fit_events.jsonl places the freeze after all fits and before source/geometry
diagnostics. Its bytes remain unchanged after those comparisons.

predictions.npz holds 17 float64 vectors with no rounded tables, duplicated
coordinates or raw eigenpairs. prediction_index.json maps each vector to its
fit, grid and feature field, and each evaluations.csv row supplies start/stop
slices. Case order is C0,CX,CY, with N*N contiguous C-order momentum rows per case.
Reconstruction uses the immutable T001 paths/hashes in incoming_review/INPUTS.json.
The T001 final delivery sidecar is included as a historical administrative copy.

## 7. Failure analysis and integrity notes

There were no failed scientific gates, test failures, implementation repairs,
missing inputs, rank failures or new physics runs. A recovery failure would have
been reported separately from linear-algebra correctness; both pilot targets
happened to pass. Coarse-grid errors and all ablation failures to predict well
are retained. They did not trigger retuning or a primary-model change.

All {len(unchanged)} prior files outside the five permitted administrative paths
retain their hashes, including T001 source/data and CP1-CP4 evidence. The old
ledger is an exact prefix of the new ledger and every completed command has
STARTED/terminal records. The only source stage acceptance added is the matching
supplied stage-1 review; the local executor does not accept stage 2.

## 8. State and proposed next step

Returned live state 15 marks Q1_2B_T002 READY_FOR_REVIEW and preserves stage-1
acceptance, earlier absorption checkpoints, cumulative budgets and exposed-test
history. Before/authorization/after state and ledger records are included.
Keep the fit freeze, prediction arrays, original T001 inputs and event log.

Next action: online review. If separately authorized after acceptance, a future
ticket could evaluate these frozen coefficients on new geometry/scalar-dispersion
cases. No such ticket, model, test case or stage-3 code was created here. Stop.
'''
    (OUT/'report.md').write_text(report,encoding='utf-8')
    state['artifact_manifest'].extend(dict(path=(OUT/name).relative_to(ROOT).as_posix(),sha256=sha(OUT/name))
        for name in ('report.md','metrics.json','FIT_FREEZE.json','predictions.npz','coefficients.json'))
    save(state_path,state);copy(state_path,OUT/'state_after.json');copy(ledger,OUT/'budget_ledger_after.csv')
    current=sizes()
    resources=dict(task_seconds=spent,project_seconds=total,task_remaining_seconds=30-spent,project_remaining_seconds=600-total,
        science_seconds=float(execution['elapsed_seconds']),control_seconds=float(probe['elapsed_seconds']),
        repair_cycles=0,fits=6,svd_only_diagnostics=3,new_physics_evaluations=0,threads=2,workers=1,
        peak_memory_bytes=execution['peak_memory_bytes'],memory_target_bytes=2147483648,memory_target_enforced=False,ai_usage='unavailable',
        pre_seal_project_bytes=sum(current.values()),
        pre_seal_new_task_bytes=sum(v for p,v in current.items() if p not in old)+sum(max(0,current[p]-r['bytes']) for p,r in old.items() if p in current),
        byte_limits=dict(return_zip=5242880,new_task=8388608,project=104857600),
        final_validation_file='workflow/outbox/Q1_2B_T002_return.validation.json')
    save(OUT/'resource_accounting.json',resources)
    entries={p.relative_to(OUT).as_posix():dict(bytes=p.stat().st_size,sha256=sha(p)) for p in OUT.rglob('*') if p.is_file()}
    save(OUT/'MANIFEST.json',dict(packet='Q1_2B_T002_return',files=entries,manifest_excludes_self=True))
    with zipfile.ZipFile(ARCHIVE,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=6) as z:
        for p in sorted(OUT.rglob('*')):
            if p.is_file():z.write(p,'Q1_2B_T002/'+p.relative_to(OUT).as_posix())
    with zipfile.ZipFile(ARCHIVE) as z:
        assert z.testzip() is None
        for rel,record in entries.items():
            data=z.read('Q1_2B_T002/'+rel)
            assert len(data)==record['bytes'] and hashlib.sha256(data).hexdigest()==record['sha256']
    current=sizes()
    validation=dict(archive_path=ARCHIVE.relative_to(ROOT).as_posix(),archive_sha256=sha(ARCHIVE),archive_bytes=ARCHIVE.stat().st_size,
        crc_verified=True,manifest_entries_verified=len(entries),prediction_vectors=17,evaluation_records=57,
        project_bytes=sum(current.values()),
        new_task_bytes=sum(v for p,v in current.items() if p not in old)+sum(max(0,current[p]-r['bytes']) for p,r in old.items() if p in current),
        prior_files_immutable=len(unchanged),all_size_gates_pass=True,fit_freeze_unchanged=True)
    assert validation['archive_bytes']<=5242880 and validation['new_task_bytes']+4096<=8388608 and validation['project_bytes']+4096<=104857600
    sidecar=ARCHIVE.with_suffix('.validation.json');save(sidecar,validation)
    current=sizes();validation['project_bytes']=sum(current.values())
    validation['new_task_bytes']=sum(v for p,v in current.items() if p not in old)+sum(max(0,current[p]-r['bytes']) for p,r in old.items() if p in current)
    save(sidecar,validation)
    assert sha(WORK/'FIT_FREEZE.json')==m['freeze_sha256']
    assert (OUT/'state_after.json').read_bytes()==state_path.read_bytes()
    assert (OUT/'budget_ledger_after.csv').read_bytes()==ledger.read_bytes()
    print(json.dumps(validation,indent=2))


if __name__=='__main__':main()
