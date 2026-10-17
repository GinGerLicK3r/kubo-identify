"""Return T003R2 saved evidence without further fitting or physics computation."""
import csv
import difflib
import hashlib
import json
from pathlib import Path
import re
import shutil
import subprocess
import zipfile
from package_mits_dc_tomography import read,sha,write,copy,table,saved_npy

ROOT=Path(__file__).resolve().parents[1]; TASK='MITS_DC_T003R2'
WORK=ROOT/'workflow/work'/TASK; OUT=ROOT/'workflow/outbox'/TASK

def main():
    archive=OUT.with_name(TASK+'_return.zip')
    assert not OUT.exists() and not archive.exists(),'Preserve an existing return'
    plan=read(WORK/'prepared_plan.json'); m=read(WORK/'scientific_state.json')
    state=read(ROOT/'workflow/state.json'); before=read(WORK/'before/workflow/state.json')
    assert m['status']=='FAILED' and m['stop_reason']=='Required check failed: final_response_acceptance'
    assert m['raw_train_validation_labels']==0 and m['raw_spectral_final_labels']==152 and m['raw_global_blocks']==10
    assert len(m['response_errors'])==10 and len(m['coefficient_spectral_test'])==3
    assert all(r['passed'] for r in m['coefficient_spectral_test'])
    assert sum(r['passed'] for r in m['response_errors'])==1
    for name,digest in plan['protected_sha256'].items(): assert sha(ROOT/name)==digest,name
    for name,record in plan['reused_files'].items(): assert sha(ROOT/record['path'])==record['sha256'],name
    sources=read(WORK/'source_manifest.json')
    for name,digest in sources.items(): assert sha(ROOT/name)==sha(WORK/'executed_source'/name)==digest,name
    for name,key in [('DEPENDENCY_SELECTION_FREEZE.json','dependency_freeze_sha256'),('COEFFICIENT_FUNCTION_FREEZE.json','coefficient_freeze_sha256')]:
        assert sha(WORK/name)==m[key]
        assert read(WORK/name)['model_sha256']==sha(WORK/'frozen_dependency_model.json')
    assert sha(WORK/'SPECTRAL_SPLIT_FREEZE.json')==plan['split_sha256']
    events=m['events']; names=[r['event'] for r in events]
    assert names.index('DEPENDENCY_SELECTION_FROZEN')<names.index('SPECTRAL_FINAL_EXPOSURE_START')<names.index('COEFFICIENT_FUNCTION_FROZEN')<names.index('FINAL_TEST_EXPOSURE_START')
    assert [r['model'] for r in events if r['event']=='FINAL_TEST_EXPOSURE_START']==['M7','M8']
    ledger_path=ROOT/'workflow/budget_ledger.csv'
    assert ledger_path.read_bytes().startswith((WORK/'before/workflow/budget_ledger.csv').read_bytes())
    with ledger_path.open(newline='',encoding='utf-8') as f: ledger=list(csv.DictReader(f))
    starts=[r['command_id'] for r in ledger if r['status']=='STARTED']; ends=[r for r in ledger if r['status']!='STARTED']
    assert sorted(starts)==sorted(r['command_id'] for r in ends) and len(starts)==len(set(starts))
    rows=[r for r in ends if r['task_id']==TASK]
    spent=state['per_task_consumption'][TASK]['numerical_subprocess_seconds']; total=state['cumulative_numerical_subprocess_seconds']
    assert abs(sum(float(r['elapsed_seconds']) for r in ends)-total)<1e-8
    assert abs(total-before['cumulative_numerical_subprocess_seconds']-spent)<1e-8
    assert spent<=65 and total<=600 and all(float(r['elapsed_seconds'])<=30 for r in rows)
    tests=[]
    for row in rows:
        folder=ROOT/json.loads(row['notes'])['output']; log=(folder/'test_output.txt').read_text(encoding='utf-8')
        def count(pattern):
            match=re.search(pattern,log); return int(match.group(1)) if match else 0
        ran=count(r'Ran (\d+) tests'); skipped=count(r'skipped=(\d+)'); failed=count(r'failures=(\d+)'); errors=count(r'errors=(\d+)')
        tests.append(dict(attempt=row['attempt_id'],status=row['status'],run=ran,skipped=skipped,failed=failed,errors=errors,passed=ran-skipped-failed-errors))
    accounting=dict(task_seconds=spent,task_limit=65,project_seconds=total,project_limit=600,
        prior_project_seconds=plan['prior_budget'],task_remaining_seconds=65-spent,project_remaining_seconds=600-total,
        command_limit=30,threads=2,workers=1,repair_cycles=state['per_task_consumption'][TASK]['repair_cycles_consumed'],
        peak_working_set_bytes=max(int(r['peak_memory_bytes']) for r in rows if r['peak_memory_bytes']),tests=tests,commands=rows,
        ai_usage='Unavailable; no token count invented',
        accounting_definition='All numerical/test subprocess wall time including control and failed acceptance stage; standard-library editing/serialization/hashing excluded.')
    excluded=[r for r in m['dependency_candidates'] if not r['eligible']]
    summary=dict(task_id=TASK,status='FAILED',reason=m['stop_reason'],dependency_selection=m['dependency_selection'],
        coefficient_spectral_test=m['coefficient_spectral_test'],final_summary=m['final_summary'],
        global_blocks_passed=sum(r['passed'] for r in m['response_errors']),global_blocks_failed=sum(not r['passed'] for r in m['response_errors']),
        dependency_candidates=len(m['dependency_candidates']),excluded_candidates=len(excluded),
        reused_tomography_points=178,reused_raw_labels=1424,regenerated_train_validation_labels=0,
        reused_full_2d_coefficient_path_results=21,new_constant_coefficient_estimates=3,new_univariate_coefficient_path_results=42,
        spectral_final_exposed=True,spectral_final_points=19,M7_M8_exposed=True,
        dependency_freeze_valid=True,coefficient_function_freeze_valid=True,global_transfer_passed=False,
        source_answer_used=False,source_blind_claim=False,scientifically_accepted=False,
        numeric_checks_passed=sum(r['passed'] for r in m['checks']),numeric_checks_failed=sum(not r['passed'] for r in m['checks']))
    selected='\n'.join(f"| {r['coefficient']} | {r['dependency_class']} | {r['lambda_s']:.0e} | {100*r['relative_l2']:.9f}% | {r['retained_condition']:.9g} |" for r in m['dependency_selection'])
    spectral='\n'.join(f"| {r['coefficient']} | {100*r['relative_l2']:.9f}% | {r['absolute_rms']:.12g} | PASS |" for r in m['coefficient_spectral_test'])
    global_rows='\n'.join(f"| {r['model']} | {r['mu']:.1f} | {100*r['relative_l2']:.9f}% | {r['absolute_rms']:.12g} | {'PASS' if r['passed'] else 'FAIL'} |" for r in m['response_errors'])
    invariance='\n'.join(f"| {r['coefficient']} | {r['fixed_coordinate']} | {r['repeated_groups']} | {r['max_within_group_range']:.12g} | {r['rms_within_group_std']:.12g} | {r['normalized_dispersion']:.12g} |" for r in m['invariance'])
    commands='\n'.join("& 'C:/Users/goose/AppData/Local/Programs/Python/Python313/python.exe' -B scripts/run_task.py --task MITS_DC_T003R2 --phase "+r['attempt_id'].rsplit('-',1)[0] for r in rows)
    report=f'''# MITS_DC_T003R2 return — version 1.0

Status: **FAILED — frozen global-Hamiltonian response test.** The generic spectral-dependency selector is implemented and its train/validation and reserved spectral-coefficient gates passed. The frozen functions fail transfer to M7/M8: nine of ten blocks exceed the strict 1% limit, and equal-block RMS relative L2 is **{100*m['final_summary']['equal_block_rms']:.9f}%** against <0.5%. No retuning or post-exposure refit occurred. Stop for review.

## Selected raw-coordinate dependencies

Every coefficient received the same four candidate classes. No output was preassigned to a coordinate.

| Coefficient | Selected class | lambda_s | Validation relative L2 | Retained design condition |
|---|---|---:|---:|---:|
{selected}

All three selected classes pass the unchanged <1% validation threshold. The C_g selection reuses the existing T003R FULL_2D result at lambda=1e-6; the earlier lambda=1e-7 candidate is ineligible under the new <=1e4 condition limit. There are 66 coefficient/candidate records: three constants, 42 univariate path results, and 21 reused full-2D path results. All {len(excluded)} excluded candidates remain in `dependency_candidates.csv` with reasons. The seven exact nonconstant smoothness values are unchanged.

Per class, selection minimizes validation relative L2 among eligible candidates. Across acceptable classes, the hierarchy is fewest raw coordinates, smallest validation relative L2, fewest parameters, then larger lambda for exact ties. Constants have one parameter and no smoothness parameter; finite constants are always numerically eligible. No empirical invariance statistic enters selection.

## Data reuse and generic implementation

All 178 T003R train/validation coefficient rows and 1,424 raw matrix labels were reused after provenance checks. No train/validation label or tomography inversion was regenerated. All 94 files in the T003R return were verified, as was its archive SHA-256 `b560c825ffc0ed2b04e4d4a40f24966e8e759c0089bee8032736f38edd6705e2`. The prior failed return and STOP remain unchanged. The copied spectral split is byte-identical, with 142 train, 36 validation, and 19 spectral-final points.

The existing full-2D coefficient tensors and path diagnostics were also reused: their data order, training RMS, asinh warp, fixed knots/domains, cubic 18x18 basis, second-difference penalty, solver and source hashes match this task. The new condition/selection rules were applied to those saved results without refitting. New univariate models use the unchanged generic `SmoothCoefficientTableModel`, cubic 18-function bases, asinh(xi/0.18), and their respective fixed domains. All fits retain training-only RMS scaling and physical-unit restoration, no centering, intercept, extra ridge, or source-derived coordinates. The numerical condition is that of the retained singular subspace of the augmented design, including the penalty for positive lambda. Normal-equation/KKT residuals and parameter counts are recorded.

`spectral_dependencies.py` extends the generic coefficient-table layer with subset enumeration, selection, invariance diagnostics and serialization. `DependencyCoefficientModel.coefficient(name, **raw_coordinates)` sends only the frozen dependency tuple to its spline. Unused declared coordinates do not affect prediction or domain validation; missing required and unknown coordinates are rejected. Coefficient names and dependency sets come from configuration, not Mitscherling-specific conditionals. `mits_dc_dependencies_run.py` handles reuse, freezes, exposure and the unchanged raw Kubo/geometry backends.

## Empirical invariance (exposed rows only)

| Coefficient | Fixed coordinate | Repeated groups | Max within-group range | RMS within-group std | Normalized dispersion |
|---|---|---:|---:|---:|---:|
{invariance}

Dispersion uses population standard deviations within exact-equal-coordinate groups with at least two rows, then an unweighted RMS over such groups. Normalization uses the global RMS over the 178 exposed coefficient values. These finite-table diagnostics support the selected dependency structure but are not a proof of exact independence.

## Reserved spectral coefficient test

The dependency freeze was written before any of the 19 reserved coefficient targets were measured. The unchanged eight-jet raw Kubo/projector pipeline then generated 152 new local labels. Every reserved tomography rank, condition, reconstruction and independent-subset check passed. No refitting occurred.

| Coefficient | Spectral-final relative L2 | Absolute RMS | Gate (<2%) |
|---|---:|---:|---|
{spectral}

All reference norms are outside the preexisting near-zero branch. Both `DEPENDENCY_SELECTION_FREEZE.json` and `COEFFICIENT_FUNCTION_FREEZE.json` are valid records of the gates actually passed; their continued existence does **not** mean global transfer passed. The dependency freeze includes chosen classes/lambdas, knots, domains, warp, scales, coefficient arrays, data/split hashes and source hashes. `events.jsonl` records the ordering and immutable exposure.

`coefficient_surface_samples.csv` contains 81x81 samples of the frozen coefficient functions and the gap>1 physical-domain mask, generated only after the coefficient-function freeze. Outside that mask, the rectangular spline values have no physical validation claim. These functions passed the finite spectral test but failed the subsequent global test.

## Frozen M7/M8 response test

Both global Hamiltonians were unchanged from their reserved specifications. Settings: N=64, T=0.15, Gamma=0.18, mu=-1.5,-0.8,0,0.8,1.7, GL160 on [-4,4], e=hbar=k_B=1. Raw energies and the accepted spectral-projector metric backend supply the same three structures. Predictions use the frozen coefficients in the fixed order C_plus, C_minus, C_g. The matrix-resolvent labels remain independent of this decomposition. Errors are relative L2 over each block's 4,096 pointwise Yxx samples, not integrated-response errors.

| Model | mu | Relative L2 | Absolute RMS | Gate (<1%) |
|---|---:|---:|---:|---|
{global_rows}

Equal-block RMS relative L2: {100*m['final_summary']['equal_block_rms']:.9f}%; worst block: {100*m['final_summary']['worst_block']:.9f}%. One block passes and nine fail. As specified in the configuration before execution, all ten frozen blocks were retained and the global acceptance check ran at the end of M8. The M7 stage's process pass means its five evaluations completed, not that its response accuracy passed. The failed final acceptance test and traceback are preserved. M7/M8 are permanently exposed and cannot be used as fresh tests after retuning.

## Tests, reproduction and budget

Twelve preflight tests passed, covering first/second-coordinate selection, a genuine interaction requiring both coordinates, constant selection, unused-coordinate invariance, frozen serialization, stability exclusion, reserved-data gates, unchanged T003R tomography integrity and source boundaries, and diagnostic grouping. Synthetic functions are unrelated to Mitscherling. Later stages check saved evidence without repeating those fixtures. Across five test processes: {sum(t['passed'] for t in tests)} passing executions, {sum(t['skipped'] for t in tests)} intentional skips, one scientific acceptance failure, no test errors. Recorded numerical checks: {summary['numeric_checks_passed']} pass, {summary['numeric_checks_failed']} fail. No repair cycle was consumed.

Actually executed commands from the canonical repository:

```powershell
{commands}
```

The final command returned exit code 1 with `Required check failed: final_response_acceptance`. Exact argv, thread environment, timeout, stdout/stderr, elapsed time and exit status are under `logs/`. These commands document the executed reproduction path; guards deliberately refuse replay in the current stopped workspace. A separately authorized clean reconstruction would require the saved config, reused evidence and executed-source snapshot. All measured data and fitted parameters needed for reviewing this return are included; regeneration is unnecessary.

Task use: **{spent:.9f}/65 s**. Prior project use: {plan['prior_budget']:.9f} s. Cumulative use: **{total:.9f}/600 s**; remaining project allowance {600-total:.9f} s. All commands stayed below 30 s, using two numerical threads, one worker and no GPU. Remaining allowance is not authorization for another fit. All failed and control subprocess time is included in the append-only ledger. AI interaction usage is unavailable and not invented.

Versions/configuration, source/parent/data/split/state/ledger hashes, Git before/after status, task-local code diff, both freezes, raw datasets and saved test output are included. Git base is `{plan['base_commit']}`; the preexisting dirty repository was preserved. No dependency installs, source-formula lookup, neural training, symbolic regression, push, merge or next task occurred.

## Interpretation and remaining uncertainties

The data support numerical identification of the sampled coefficients and automatic selection of their raw-variable dependencies. Small aggregate errors on the fixed 36-point validation and 19-point spectral test do not establish accurate coefficient interpolation over all spectra visited by full Hamiltonians. The global failure is decisive for this ticket. Absolute block errors are included because relative errors can be sensitive to small response norms; this does not excuse or change the thresholds. The source of the transfer error has not been isolated by an additional calculation, and no new diagnostic experiment was run after failure.

This is not a symbolic identity, analytical proof, source-blind discovery, or accepted general formula. The supplied online review is external guidance, not a substitute for the local measurements. Historical source exposure prevents a source-blind claim, although no published final formula or T001/T002 fitted constants entered this learner. Preserve the passed intermediate gates and failed final test together. Return for review and stop; no symbolic distillation or further task is authorized.
'''
    # Package only saved numerical evidence; no scientific library is imported here.
    OUT.mkdir(); shutil.copytree(WORK/'executed_source',OUT/'executed_source'); shutil.copytree(WORK/'before',OUT/'before')
    for p in WORK.iterdir():
        if p.is_file(): copy(p,OUT/p.name)
    for row in rows:
        folder=ROOT/json.loads(row['notes'])['output']; shutil.copytree(folder,OUT/'logs'/folder.name)
    for name,record in plan['reused_files'].items(): copy(ROOT/record['path'],OUT/'reused_evidence'/name)
    shutil.copytree(ROOT/'workflow/inbox/mits_dc_t003r2_handoff',OUT/'incoming_handoff')
    copy(ROOT/f'configs/{TASK}.json',OUT/'configuration.json'); copy(ROOT/f'workflow/inbox/{TASK}.md',OUT/'task.md')
    copy(WORK/'scientific_state.json',OUT/'metrics.json'); write(OUT/'summary.json',summary)
    write(OUT/'versions.json',plan['versions']); write(OUT/'resource_accounting.json',accounting)
    with zipfile.ZipFile(WORK/'tomography_spectral_final.npz') as data:
        ids,_=saved_npy(data,'point_ids'); values,shape=saved_npy(data,'coefficients'); coordinates,_=saved_npy(data,'spectral')
    assert shape==(19,3)
    point_rows=[dict(point_id=pid,xi_plus=coordinates[2*i],xi_minus=coordinates[2*i+1],
        **{n:values[3*i+j] for j,n in enumerate(plan['config']['coefficient_names'])}) for i,pid in enumerate(ids)]
    table(OUT/'spectral_test_points.csv',point_rows,list(point_rows[0]))
    dataset_manifest={p.name:dict(sha256=sha(p),bytes=p.stat().st_size) for p in WORK.glob('*.npz')}
    write(OUT/'dataset_provenance.json',dict(generated=dataset_manifest,reused=plan['reused_files'],
        global_arrays=dict(spectral=[4096],structures=[4096,3],target=[4096],prediction=[4096]),
        spectral_tomography_arrays=dict(point_ids=[19],spectral=[19,2],structures=[19,8,3],labels=[19,8],coefficients=[19,3],subset_coefficients=[19,2,3]),
        raw_train_validation_labels_regenerated=0,full_2d_refits=0))
    state['state_version']+=1; state['scientific_status']='FAILED'; state['latest_return_path']=f'workflow/outbox/{TASK}/report.md'
    state['repository_version_or_hash']='sha256:'+sha(WORK/'source_manifest.json')
    state['current_summary']='MITS_DC_T003R2 dependency selection and spectral coefficient tests passed; frozen M7/M8 transfer FAILED (57.70755% equal-block RMS, 9/10 blocks fail). Both freezes preserved. Spectral-final and M7/M8 now exposed. Stop for review.'
    state['per_task_consumption'][TASK].update(status='FAILED',tests_passed=sum(t['passed'] for t in tests),tests_failed=1,
        tests_skipped=sum(t['skipped'] for t in tests),numeric_checks_passed=summary['numeric_checks_passed'],numeric_checks_failed=1,
        reused_tomography_points=178,reused_full_2d_path_results=21,dependency_candidate_records=66,
        new_train_validation_labels=0,new_spectral_final_labels=152,final_test_evaluations=10,scientific_failure=m['stop_reason'])
    state['branches']['MITS_DC']=dict(task_id=TASK,status='FAILED',scientifically_accepted=False,prior_task_record=state['branches']['MITS_DC'],
        functional_method='coefficient tomography, generic raw-variable dependency selection, smooth coefficient learning',
        dependency_selection=m['dependency_selection'],coefficient_spectral_test=m['coefficient_spectral_test'],final_summary=m['final_summary'],
        coefficient_function_frozen=True,global_transfer_passed=False,reserved_final_models=[],
        previously_exposed_models=['M1','M2','M3','M4','M5','M6','M7','M8'],final_response_feature_exposure=True,
        spectral_final_exposure=True,spectral_final_point_ids=ids,source_answer_comparison=False,report=f'workflow/outbox/{TASK}/report.md',
        exposure_log=f'workflow/outbox/{TASK}/events.jsonl',exposure_sha256=sha(WORK/'events.jsonl'))
    state['measured_evidence_by_task'][TASK]=dict(report=f'workflow/outbox/{TASK}/report.md',status='FAILED',scientifically_accepted=False,
        dependency_gate_passed=True,spectral_gate_passed=True,global_transfer_passed=False,final_models_exposed=['M7','M8'])
    state.setdefault('exposure_records_by_task',{})[TASK]=dict(spectral_point_ids=ids,global_models=['M7','M8'],
        fresh_for_subsequently_retuned_models=False,events_sha256=sha(WORK/'events.jsonl'))
    state['decision_history'].append(dict(date='2026-10-17',actor='local_executor',task_id=TASK,
        decision='RETURN_FAILED_GLOBAL_TRANSFER_WITH_INTERMEDIATE_FREEZES_PRESERVED',numerical_seconds=spent,cumulative_seconds=total,
        parameters_retuned=False,exposed_models=['M7','M8'],spectral_final_points=19))
    write(ROOT/'workflow/state.json',state); copy(ROOT/'workflow/state.json',OUT/'state.json'); copy(ledger_path,OUT/'budget_ledger.csv')
    (OUT/'report.md').write_text(report,encoding='utf-8')
    write(OUT/'source_state_hashes.json',dict(base_commit=plan['base_commit'],incoming_archive_sha256=plan['archive_sha256'],
        ticket_sha256=plan['ticket_sha256'],configuration_sha256=plan['config_sha256'],split_sha256=plan['split_sha256'],
        source_manifest_sha256=sha(WORK/'source_manifest.json'),parent_archive_sha256=plan['parent_archive_sha256'],
        dependency_freeze_sha256=m['dependency_freeze_sha256'],coefficient_freeze_sha256=m['coefficient_freeze_sha256'],
        state_before_sha256=sha(WORK/'before/workflow/state.json'),state_after_sha256=sha(ROOT/'workflow/state.json'),
        ledger_before_sha256=sha(WORK/'before/workflow/budget_ledger.csv'),ledger_after_sha256=sha(ledger_path)))
    doc='''# Automatic spectral dependency selection (T003R2)

The generic selector compares constant, first-coordinate, second-coordinate,
and full two-coordinate spline classes for every coefficient. It reuses the
T003R measured table and full-2D path, with a retained design condition <=1e4.
Among validation-acceptable classes it chooses fewest raw coordinates, then
validation error, parameter count and larger smoothness for exact ties.

The data selected C_plus(xi_plus), C_minus(xi_minus), and C_g(xi_plus,xi_minus).
Validation errors were 0.138417555%, 0.028427487%, and 0.918710140%; reserved
spectral errors were 0.047764728%, 0.016962181%, and 0.369767774%. Both freezes
were written before the next reserved evaluation and remain valid records.

The task nevertheless FAILED frozen M7/M8 transfer: nine of ten blocks exceed
1%, with 57.707548783% equal-block RMS against <0.5%. The functions are not an
accepted general response formula. Both Hamiltonians and the 19 spectral-final
points are exposed and cannot be fresh tests after retuning. No parameters or
thresholds were changed after exposure; all errors and datasets are preserved.

Read workflow/outbox/MITS_DC_T003R2/report.md for the complete evidence, exact
commands, provenance and limits. The new generic module is spectral_dependencies.py,
using the unchanged coefficient-table spline and tomography modules. Common API:
model.coefficient(name, **raw_coordinates), model.predict(spectral), save/load.
Only each coefficient's frozen coordinates reach its spline; irrelevant declared
coordinates are ignored. This is functional variable selection, not selection
over supplied energy functions. No neural or symbolic method is introduced.

Do not rerun the completed stages, bypass STOP, refit exposed tests, or start
symbolic distillation. Return for review; no next task is authorized.
'''
    (ROOT/'docs/SPECTRAL_DEPENDENCY_SELECTION.md').write_text(doc,encoding='utf-8')
    with (ROOT/'AGENTS.md').open('a',encoding='utf-8') as f:
        f.write('''\n## Automatic spectral-dependency revision (T003R2)\n\nWen authorized MITS_DC_T003R2 via mits_dc_t003r2_handoff.zip. Read live state\nand docs/SPECTRAL_DEPENDENCY_SELECTION.md. The generic selector reused all\n178 train/validation tomography rows and the full-2D path. Selection and the\n19-point spectral coefficient test passed, with dependencies xi_plus, xi_minus,\nand both selected from data for C_plus, C_minus and C_g respectively. Both\nfreeze files are preserved. The task FAILED global transfer: nine of ten\nM7/M8 blocks exceed 1%, with 57.70755% equal-block RMS (limit <0.5%).\nM7/M8 and all 19 spectral-final targets are now exposed; they are never fresh\ntests after retuning. Preserve all failures, prior returns, models, freezes and\ncumulative accounting. No next task, retuning, rerun, symbolic distillation,\nneural training, source-formula comparison, push or merge is authorized.\n''')
    with (ROOT/'README.md').open('a',encoding='utf-8') as f:
        f.write('''\n## Latest dependency-selection revision\n\nMITS_DC_T003R2 automatically selected which raw energies each coefficient uses.\nValidation and the reserved spectral coefficient test passed, but frozen M7/M8\nresponse prediction FAILED: 57.70755% equal-block RMS and nine failing blocks.\nThe two intermediate freezes are preserved; M7/M8 and the spectral-final points\nare now exposed. See [method and limits](docs/SPECTRAL_DEPENDENCY_SELECTION.md)\nand [the return](workflow/outbox/MITS_DC_T003R2/report.md). No next task is authorized.\n''')
    changed=['AGENTS.md','README.md','scripts/run_task.py','scripts/prepare_mits_dc_dependencies.py',
        'scripts/package_mits_dc_dependencies.py','src/qgeom/spectral_dependencies.py','src/qgeom/mits_dc_dependencies_run.py',
        'tests/test_mits_dc_dependencies.py','docs/SPECTRAL_DEPENDENCY_SELECTION.md','configs/MITS_DC_T003R2.json']
    patches=[]
    for name in changed:
        old=WORK/'before'/name; original=old.read_text(encoding='utf-8').splitlines(keepends=True) if old.exists() else []
        current=(ROOT/name).read_text(encoding='utf-8').splitlines(keepends=True)
        patches.extend(difflib.unified_diff(original,current,fromfile='a/'+name if old.exists() else '/dev/null',tofile='b/'+name))
        copy(ROOT/name,OUT/'code_changes'/name)
    copy(ROOT/'scripts/package_mits_dc_tomography.py',OUT/'packaging_dependencies/package_mits_dc_tomography.py')
    (OUT/'code_changes.diff').write_text(''.join(patches),encoding='utf-8')
    (OUT/'git_status_after.txt').write_text(subprocess.check_output(['git','status','--short'],cwd=ROOT,text=True),encoding='utf-8')
    write(OUT/'PACKAGE_AUDIT.json',dict(protected_prior_files_verified=len(plan['protected_sha256']),executed_sources_match=True,
        ledger_prefix_preserved=True,ledger_reconciled=True,split_unchanged=True,settings_unchanged=True,
        exposure_order_verified=True,dependency_and_coefficient_freezes_valid=True,M7_M8_exposed=True,
        scientific_acceptance=False,packaging_dependencies='Python standard library only'))
    manifest={p.relative_to(OUT).as_posix():sha(p) for p in sorted(OUT.rglob('*')) if p.is_file()}
    write(OUT/'MANIFEST.sha256.json',manifest)
    with zipfile.ZipFile(archive,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=6) as packet:
        for p in sorted(OUT.rglob('*')):
            if p.is_file(): packet.write(p,TASK+'/'+p.relative_to(OUT).as_posix())
    with zipfile.ZipFile(archive) as packet:
        assert packet.testzip() is None
        for name,digest in manifest.items(): assert hashlib.sha256(packet.read(TASK+'/'+name)).hexdigest()==digest,name
    result=dict(task_id=TASK,status='FAILED',archive=str(archive),sha256=sha(archive),bytes=archive.stat().st_size,
        verified_files=len(manifest),task_seconds=spent,project_seconds=total,project_remaining_seconds=600-total)
    write(archive.with_suffix('.validation.json'),result); print(json.dumps(result,indent=2))

if __name__=='__main__': main()
