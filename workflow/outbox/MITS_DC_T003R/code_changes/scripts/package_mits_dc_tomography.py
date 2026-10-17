"""Package the stopped T003R run; formatting and integrity checks only (stdlib)."""
import ast
import csv
import difflib
import hashlib
import json
from pathlib import Path
import re
import shutil
import struct
import subprocess
import zipfile

ROOT=Path(__file__).resolve().parents[1]; TASK='MITS_DC_T003R'
WORK=ROOT/'workflow/work'/TASK; OUT=ROOT/'workflow/outbox'/TASK

def read(path): return json.loads(path.read_text(encoding='utf-8'))
def sha(path): return hashlib.sha256(path.read_bytes()).hexdigest()
def write(path,value):
    path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(json.dumps(value,indent=2,allow_nan=False)+'\n',encoding='utf-8')
def copy(source,target):
    target.parent.mkdir(parents=True,exist_ok=True); shutil.copy2(source,target)
def table(path,rows,fields):
    with path.open('w',newline='',encoding='utf-8') as stream:
        writer=csv.DictWriter(stream,fieldnames=fields); writer.writeheader(); writer.writerows(rows)

def saved_npy(archive,name):
    """Decode saved scalar arrays for CSV serialization, with no numerical library."""
    raw=archive.read(name+'.npy'); assert raw[:6]==b'\x93NUMPY'
    version=tuple(raw[6:8]); length_size=2 if version==(1,0) else 4
    size=struct.unpack('<H' if length_size==2 else '<I',raw[8:8+length_size])[0]
    start=8+length_size
    header=ast.literal_eval(raw[start:start+size].decode('latin1'))
    assert not header['fortran_order']
    dtype=header['descr']; assert dtype in ('<f8','<i8','<i4')
    code={'<f8':'d','<i8':'q','<i4':'i'}[dtype]
    values=[v[0] for v in struct.iter_unpack('<'+code,raw[start+size:])]
    return values,header['shape']

def main():
    archive=OUT.with_name(TASK+'_return.zip')
    assert not archive.exists() and not OUT.exists(),'Preserve completed return; do not overwrite'
    plan=read(WORK/'prepared_plan.json'); m=read(WORK/'scientific_state.json')
    state=read(ROOT/'workflow/state.json'); before=read(WORK/'before/workflow/state.json')
    assert m['status']=='FAILED' and m['stop_reason']=='Required check failed: coefficient_validation'
    assert not (WORK/'SPECTRAL_SELECTION_LOCK.json').exists()
    assert not (WORK/'COEFFICIENT_FUNCTION_FREEZE.json').exists()
    assert not any('EXPOSURE_START' in e['event'] for e in m['events'])
    assert m['raw_local_label_rows']==1424 and m['raw_global_label_blocks']==m['reused_global_blocks']==0
    assert m['spectral_test']==[] and m['response_errors']==[]
    for name,digest in plan['protected_sha256'].items(): assert sha(ROOT/name)==digest,name
    sources=read(WORK/'source_manifest.json')
    for name,digest in sources.items(): assert sha(ROOT/name)==sha(WORK/'executed_source'/name)==digest,name
    assert sha(WORK/'SPECTRAL_SPLIT_FREEZE.json')==plan['split_sha256']
    assert sha(WORK/'tomography_train_validation.npz')==m['tomography_train_validation_sha256']
    ledger_path=ROOT/'workflow/budget_ledger.csv'
    assert ledger_path.read_bytes().startswith((WORK/'before/workflow/budget_ledger.csv').read_bytes())
    with ledger_path.open(newline='',encoding='utf-8') as stream: ledger=list(csv.DictReader(stream))
    starts=[r['command_id'] for r in ledger if r['status']=='STARTED']
    ends=[r for r in ledger if r['status']!='STARTED']
    assert sorted(starts)==sorted(r['command_id'] for r in ends) and len(starts)==len(set(starts))
    rows=[r for r in ends if r['task_id']==TASK]
    spent=state['per_task_consumption'][TASK]['numerical_subprocess_seconds']
    total=state['cumulative_numerical_subprocess_seconds']
    assert abs(sum(float(r['elapsed_seconds']) for r in ends)-total)<1e-8
    assert abs(total-before['cumulative_numerical_subprocess_seconds']-spent)<1e-8
    assert spent<=95 and total<=600 and all(float(r['elapsed_seconds'])<=30 for r in rows)
    tests=[]
    for row in rows:
        folder=ROOT/json.loads(row['notes'])['output']; log=(folder/'test_output.txt').read_text(encoding='utf-8')
        def count(pattern):
            match=re.search(pattern,log); return int(match.group(1)) if match else 0
        ran=count(r'Ran (\d+) tests'); skipped=count(r'skipped=(\d+)')
        failed=count(r'failures=(\d+)'); errors=count(r'errors=(\d+)')
        tests.append(dict(attempt=row['attempt_id'],status=row['status'],run=ran,skipped=skipped,
                          failed=failed,errors=errors,passed=ran-skipped-failed-errors))
    accounting=dict(task_seconds=spent,task_limit=95,project_seconds=total,project_limit=600,
        prior_project_seconds=plan['prior_budget'],task_remaining_seconds=95-spent,project_remaining_seconds=600-total,
        command_limit=30,threads=2,workers=1,repair_cycles=state['per_task_consumption'][TASK]['repair_cycles_consumed'],
        peak_working_set_bytes=max(int(r['peak_memory_bytes']) for r in rows if r['peak_memory_bytes']),
        tests=tests,commands=rows,ai_usage='Unavailable; no token count invented',
        accounting_definition='All numerical/test subprocess wall time, including forced-timeout controls and failed acceptance test; standard-library editing/formatting/hashing excluded.')
    checks=m['tomography_checks']
    summary=dict(task_id=TASK,status='FAILED',reason=m['stop_reason'],point_counts=m['point_counts'],
        tomography_points_measured=len(checks),raw_local_jet_labels=m['raw_local_label_rows'],
        condition_max=max(r['condition'] for r in checks),
        reconstruction_relative_max=max(r['reconstruction_relative_l2'] for r in checks),
        subset_discrepancy_relative_max=max(r['subset_relative_discrepancy'] for r in checks),
        kkt_max=max(r['kkt_normalized'] for r in m['fit_path']),validation=m['validation'],
        validation_passed=False,coefficient_function_frozen=False,spectral_final_exposed=False,
        M7_M8_exposed=False,source_answer_used=False,source_blind_claim=False,
        numeric_checks_passed=sum(r['passed'] for r in m['checks']),numeric_checks_failed=sum(not r['passed'] for r in m['checks']))
    commands='\n'.join("& 'C:/Users/goose/AppData/Local/Programs/Python/Python313/python.exe' -B scripts/run_task.py --task MITS_DC_T003R --phase "+r['attempt_id'].rsplit('-',1)[0] for r in rows)
    selected='\n'.join(f"| {r['coefficient']} | {r['lambda_s']:.0e} | {100*r['relative_l2']:.9f}% | {r['absolute_rms']:.12g} | {'PASS' if r['relative_l2']<.01 else 'FAIL'} |" for r in m['validation'])
    qa=m['tomography_train_validation_label_qa']
    report=f'''# MITS_DC_T003R return — ticket version 1.0

Status: **FAILED: coefficient validation.** Implementation and bounded verification are complete. The fixed spline path misses the required C_plus accuracy. No settings were changed, no failed check was discarded, and no repair or further experiment was run.

## Measured result

| Coefficient | Selected lambda_s | Validation relative L2 | Absolute RMS | Gate (<1%) |
|---|---:|---:|---:|---|
{selected}

The failure is 1.072816570% for C_plus against the unchanged strict 1% threshold. C_minus and C_g pass validation, but all three must pass. No coefficient-function freeze or spectral-selection lock was written. The 19 spectral-final coefficient targets, M4 diagnostic predictions, and all M7/M8 features and responses remain uncomputed. M7/M8 remain reserved. M4 caches were verified as reusable, then left unused because the gate did not open.

## Coefficient tomography

The frozen 197-point manifest has 142 training, 36 validation, and 19 reserved spectral-final points. Membership uses 32-bit FNV-1a on the little-endian signed integer hundredths of the two raw energies; exact integer filtering enforces the strict gap >1 condition. The split was saved before any coefficients were measured.

At each of the 178 train/validation points, eight fixed Hermitian jets supply 1,424 independent raw matrix-resolvent labels in total. The three structures are a squared, b squared, and the metric computed using the existing generic spectral projector derivative. Off-diagonal jet entries are scaled by the local gap solely to condition the measurement design; no gap or inverse-gap feature enters the spline. Two disjoint four-jet subsets provide independent inversions. Their ranks and coefficients are saved.

All local matrices have rank 3. Maximum condition number is {summary['condition_max']:.12g} (target <10, required <=30). Maximum reconstruction relative L2 is {summary['reconstruction_relative_max']:.12g}; maximum independent-subset coefficient relative discrepancy is {summary['subset_discrepancy_relative_max']:.12g}. The thresholds remain 1e-10 and 1e-8. The near-zero norm branch was fixed at 1e-12 before execution. All measured points passed.

Raw labels use the unchanged matrix backend, T=0.15, Gamma=0.18, GL160 on [-4,4], and e=hbar=k_B=1. Maximum inverse residual is {qa['inverse_residual_max']:.12g}; label imaginary magnitude {qa['label_imaginary_max']:.12g}; minimum label {qa['label_minimum']:.12g}. No decomposed response or source coefficients were used.

## Generic implementation and fitting

`tomography.py` contains physics-independent overdetermined inversion and subset diagnostics. `coefficient_table.py` accepts only named raw spectral coordinates and measured coefficient tables. `mits_dc_tomography_run.py` supplies the benchmark jets, raw labels, fixed split, and exposure gates. The earlier sparse, neural, spectral-backend and failed T003 source/results remain unchanged.

Each output uses a cubic 18x18 tensor B-spline in asinh(xi/0.18), with uniformly spaced clamped knots on the ticket's fixed warped domains. The shared C-order second-difference roughness is retained. The objective is mean squared coefficient residual/2 plus lambda_s times squared second differences/2. Training RMS normalization is undone in physical predictions and introduces no intercept or extra ridge. epsilon_C is 1e-8 times max(training RMS,1e-30); every validation reference is outside the near-zero branch.

All seven prescribed lambda values were solved using augmented-design SVD least squares. Lambda zero uses the minimum Euclidean norm solution. SVD cutoff is machine epsilon times the larger design dimension. Selection minimizes validation relative L2 independently for each output, with larger lambda preferred only for exact ties. There was no final-test input to fitting or selection.

Maximum normalized KKT residual over all 21 coefficient/path results is {summary['kkt_max']:.12g}, below 1e-10. The lambda-zero data design has 142 rows, 324 coefficients and measured rank 141; positive-penalty augmented designs have rank 324. Solver convergence therefore does not establish the required interpolation accuracy. `coefficient_fit_path.csv` preserves the entire path and train/validation errors.

`coefficient_surface_samples.csv` samples the validation-selected **unaccepted candidate** on the predeclared 81x81 raw-coordinate grid without computing any new labels. Rows include the gap>1 physical-domain mask. Values outside that mask are unsupported spline continuations within its rectangular basis domain, with no physical claim. These are not frozen or validated coefficient functions. Model parameters and all seven candidate tensors are included.

## Tests, commands and accounting

The control probe verified the two-thread, one-worker timeout enforcement. Eight preflight tests passed: generic inversion and rank/zero failures; spectral/interband metric and phase agreement; basis partition/domain rejection and shared roughness; synthetic spline recovery, constant output scaling and serialization; information boundaries; frozen split and exposure gate. Subsequent stages checked saved evidence without repeating these fixtures. Across three test processes there are {sum(t['passed'] for t in tests)} passing test executions, {sum(t['skipped'] for t in tests)} intentional skips, one scientific acceptance failure, and no test errors. The saved failure is the required validation gate, not a hidden exception. There are {summary['numeric_checks_passed']} passing and {summary['numeric_checks_failed']} failing recorded numerical checks.

Actually executed commands, from the canonical repository (exact subprocess argv, environment, output and exit status are under `logs/`):

```powershell
{commands}
```

The last command returned exit code 1 with `Required check failed: coefficient_validation`. No later scientific command was executed. These are the reproduction commands for the recorded run, not permission to rerun in the live repository: existing-result and STOP guards deliberately refuse repetition. A separately authorized clean reconstruction needs the supplied config, split, executed sources and matching parent evidence listed in `prepared_plan.json`. Saved data and all candidate models are included for review without regeneration.

Task use: {spent:.9f}/95 seconds. Prior cumulative use: {plan['prior_budget']:.9f} seconds. New cumulative use: {total:.9f}/600 seconds; project remainder: {600-total:.9f} seconds. Task remainder {95-spent:.9f} seconds is not permission to retune. Every command stayed below 30 seconds. Repair cycles: 0. No dependencies installed; no GPU, neural training, symbolic regression, source-formula lookup, push, or merge.

Python, NumPy, SciPy, Matplotlib and platform versions are in `versions.json`; configuration, incoming/archive, split, executed-source, state and ledger hashes are recorded. Git base: `{plan['base_commit']}`. The repository was already dirty; `git_status_before.txt`, `git_status_after.txt`, before snapshots and the task-local code diff distinguish these changes from prior work. All 147 files in the T003 parent return were checked before execution, and protected prior sources and returns plus the ledger byte prefix were checked again at packaging.

## Limits and remaining uncertainty

The evidence supports stable local coefficient identification for the sampled fixed-broadening points. It does not establish an accepted global coefficient function, symbolic identity, source-blind discovery, continuum accuracy, or transfer to M7/M8. The unexecuted spectral-final/global orchestration remains gated code; its real-data acceptance path was not exercised. The supplied online review is preserved as external guidance and is not counted as local computation or new checkpoint acceptance. Historical source exposure prevents a source-blind claim even though no source final formula was used here.

The C_plus miss is near the threshold but remains a failure. Changing knots, sampling, split, smoothness path or thresholds would require a separately authorized task; no such change was made. Return for review and stop.
'''
    # All report construction and integrity checks precede live state mutation.
    OUT.mkdir()
    shutil.copytree(WORK/'executed_source',OUT/'executed_source')
    shutil.copytree(WORK/'before',OUT/'before')
    for path in WORK.iterdir():
        if path.is_file(): copy(path,OUT/path.name)
    for row in rows:
        folder=ROOT/json.loads(row['notes'])['output']
        shutil.copytree(folder,OUT/'logs'/folder.name)
    copy(WORK/'scientific_state.json',OUT/'metrics.json')
    copy(ROOT/f'configs/{TASK}.json',OUT/'configuration.json')
    copy(ROOT/f'workflow/inbox/{TASK}.md',OUT/'task.md')
    shutil.copytree(ROOT/'workflow/inbox/mits_dc_t003r_handoff',OUT/'incoming_handoff')
    write(OUT/'versions.json',plan['versions']); write(OUT/'summary.json',summary)
    write(OUT/'resource_accounting.json',accounting)
    # Append measured values to the return's point manifest; reserved rows stay blank.
    with zipfile.ZipFile(WORK/'tomography_train_validation.npz') as data:
        ids,_=saved_npy(data,'point_ids'); values,shape=saved_npy(data,'coefficients')
    assert shape==(178,3)
    measured={pid:values[3*i:3*i+3] for i,pid in enumerate(ids)}
    point_rows=[]
    for point in read(WORK/'SPECTRAL_SPLIT_FREEZE.json')['points']:
        row=dict(point); row['measured']=point['point_id'] in measured
        row.update(zip(plan['config']['coefficient_names'],measured.get(point['point_id'],['','',''])))
        point_rows.append(row)
    table(OUT/'tomography_points.csv',point_rows,list(point_rows[0]))
    write(OUT/'UNPRODUCED_ARTIFACTS.json',{
        'COEFFICIENT_FUNCTION_FREEZE.json':'Required coefficient validation failed; creating a freeze would bypass the gate.',
        'SPECTRAL_SELECTION_LOCK.json':'Training/validation selection did not pass all coefficient thresholds.',
        'coefficient_spectral_test.csv':'Header-only because all 19 reserved spectral-final coefficient targets remain uncomputed.',
        'global_response_errors.csv':'M4 predictions and M7/M8 features/responses are gated and uncomputed.'})
    write(OUT/'dataset_provenance.json',dict(
        tomography=dict(path='tomography_train_validation.npz',sha256=sha(WORK/'tomography_train_validation.npz'),
            arrays=dict(point_ids=[178],spectral=[178,2],structures=[178,8,3],labels=[178,8],coefficients=[178,3],subset_coefficients=[178,2,3]),
            coefficient_names=plan['config']['coefficient_names'],structure_names=plan['config']['structures']),
        point_csv='Serialized saved coefficients without recalculation; reserved values blank',
        M4_verified_unused=plan['reused_M4_blocks'],M4_geometry_verified_unused=plan['reused_M4_geometry']))
    state['state_version']+=1; state['scientific_status']='FAILED'
    state['latest_return_path']=f'workflow/outbox/{TASK}/report.md'
    state['repository_version_or_hash']='sha256:'+sha(WORK/'source_manifest.json')
    state['current_summary']='MITS_DC_T003R tomography passed; prescribed coefficient-table spline FAILED C_plus validation (1.072816570% vs <1%). No freeze; spectral-final and M7/M8 unexposed. Return and stop.'
    state['per_task_consumption'][TASK].update(status='FAILED',tests_passed=sum(t['passed'] for t in tests),
        tests_failed=1,tests_skipped=sum(t['skipped'] for t in tests),numeric_checks_passed=summary['numeric_checks_passed'],
        numeric_checks_failed=1,tomography_points=178,raw_local_jet_labels=1424,smoothness_values=7,
        coefficient_path_results=21,final_test_evaluations=0,scientific_failure=m['stop_reason'])
    state['branches']['MITS_DC']=dict(task_id=TASK,status='FAILED',scientifically_accepted=False,
        prior_task_record=state['branches']['MITS_DC'],functional_method='local-jet coefficient tomography then smooth coefficient-table spline',
        accepted_model=None,validation_outcome=summary,reserved_final_models=['M7','M8'],
        previously_exposed_models=['M1','M2','M3','M4','M5','M6'],final_response_feature_exposure=False,
        spectral_final_exposure=False,source_answer_comparison=False,report=f'workflow/outbox/{TASK}/report.md')
    state['measured_evidence_by_task'][TASK]=dict(report=f'workflow/outbox/{TASK}/report.md',status='FAILED',scientifically_accepted=False)
    state['decision_history'].append(dict(date='2026-10-17',actor='local_executor',task_id=TASK,
        decision='RETURN_FAILED_COEFFICIENT_VALIDATION_WITH_RESERVED_DATA_UNEXPOSED',
        numerical_seconds=spent,cumulative_seconds=total,parameters_retuned=False))
    write(ROOT/'workflow/state.json',state)
    copy(ROOT/'workflow/state.json',OUT/'state.json'); copy(ledger_path,OUT/'budget_ledger.csv')
    (OUT/'report.md').write_text(report,encoding='utf-8')
    write(OUT/'source_state_hashes.json',dict(base_commit=plan['base_commit'],incoming_archive_sha256=plan['archive_sha256'],
        ticket_sha256=plan['ticket_sha256'],configuration_sha256=plan['config_sha256'],split_sha256=plan['split_sha256'],
        source_manifest_sha256=sha(WORK/'source_manifest.json'),parent_return_sha256=plan['parent_return_sha256'],
        state_before_sha256=sha(WORK/'before/workflow/state.json'),state_after_sha256=sha(ROOT/'workflow/state.json'),
        ledger_before_sha256=sha(WORK/'before/workflow/budget_ledger.csv'),ledger_after_sha256=sha(ledger_path)))
    doc='''# Coefficient tomography and smooth energy dependence (T003R)

MITS_DC_T003R separates coefficient identifiability from functional learning.
Eight fixed local Hermitian current jets at each spectrum yield three coefficients
through unregularized overdetermined inversion of independently computed matrix
Kubo labels against velocity squares and projector metric. A generic cubic tensor
spline learns only the resulting coefficient table using raw individual energies
and the ticket's internal asinh coordinate warp.

The fixed run FAILED validation: C_plus 1.072816570%, C_minus 0.612539354%,
and C_g 0.917560404%, against a strict 1% requirement for each. All 178 measured
spectra passed tomography and every spline solve passed its KKT criterion. This
supports local coefficient identification but does not establish an accepted
energy-dependent function. No thresholds or settings were changed.

Read `workflow/outbox/MITS_DC_T003R/report.md` and its machine-readable evidence.
The 19 spectral-final points and M7/M8 remain unexposed. The saved candidate model
and numeric surface samples are unaccepted diagnostics; no coefficient freeze
exists. Generic inversion, spline fitting, basis/geometry/scaling, serialization,
and gate tests passed. The real spectral-final/global branches were not executed.

New generic APIs are `qgeom.tomography.coefficient_tomography` and
`qgeom.coefficient_table.SmoothCoefficientTableModel`. Benchmark orchestration
lives in `qgeom.mits_dc_tomography_run`. The baseline and failed T003 are preserved.
Do not rerun the stopped task or discover all scientific tests. No next task is
authorized; return for review.
'''
    (ROOT/'docs/COEFFICIENT_TOMOGRAPHY.md').write_text(doc,encoding='utf-8')
    with (ROOT/'AGENTS.md').open('a',encoding='utf-8') as stream:
        stream.write('''\n## T003 coefficient tomography revision\n\nWen authorized MITS_DC_T003R through mits_dc_t003r_handoff.zip. The separate\ngeneric tomography and coefficient-table spline implementation is complete.\nRead docs/COEFFICIENT_TOMOGRAPHY.md and the live state/return. Tomography passed\nat all 178 train/validation spectra, but C_plus validation is 1.072816570%,\nfailing the unchanged strict 1% criterion. C_minus and C_g passed validation.\nNo accepted model, spectral-selection lock, or coefficient-function freeze\nexists. All 19 reserved spectral-final targets and M7/M8 remain unexposed.\nThe saved 81x81 coefficient samples describe an unaccepted candidate only.\nPreserve this STOP, every prior return and the cumulative ledger. No retuning,\nrerun, next task, final-data exposure, training, symbolic work or push is authorized.\n''')
    with (ROOT/'README.md').open('a',encoding='utf-8') as stream:
        stream.write('''\n## Latest DC coefficient-function revision\n\nMITS_DC_T003R implements generic local-jet coefficient tomography followed by\na smooth coefficient-table spline. Tomography passed; the fixed functional fit\nFAILED C_plus validation (1.072816570% against <1%). There is no accepted\ncoefficient-function freeze. Reserved spectral targets and M7/M8 remain unexposed.\nSee [the method and limits](docs/COEFFICIENT_TOMOGRAPHY.md) and\n[the complete return](workflow/outbox/MITS_DC_T003R/report.md). Preserve the\nfailed result; no further experiment is authorized.\n''')
    changed=['AGENTS.md','README.md','scripts/run_task.py','scripts/prepare_mits_dc_tomography.py',
        'scripts/package_mits_dc_tomography.py','src/qgeom/tomography.py','src/qgeom/coefficient_table.py',
        'src/qgeom/mits_dc_tomography_run.py','tests/test_mits_dc_tomography.py','docs/COEFFICIENT_TOMOGRAPHY.md',
        'configs/MITS_DC_T003R.json']
    patches=[]
    for name in changed:
        old=WORK/'before'/name; original=old.read_text(encoding='utf-8').splitlines(keepends=True) if old.exists() else []
        current=(ROOT/name).read_text(encoding='utf-8').splitlines(keepends=True)
        patches.extend(difflib.unified_diff(original,current,fromfile='a/'+name if old.exists() else '/dev/null',tofile='b/'+name))
        copy(ROOT/name,OUT/'code_changes'/name)
    (OUT/'code_changes.diff').write_text(''.join(patches),encoding='utf-8')
    status=subprocess.check_output(['git','status','--short'],cwd=ROOT,text=True)
    (OUT/'git_status_after.txt').write_text(status,encoding='utf-8')
    audit=dict(protected_prior_files_verified=len(plan['protected_sha256']),executed_sources_match=True,
        ledger_prefix_preserved=True,ledger_reconciled=True,split_unchanged=True,settings_unchanged=True,
        reserved_spectral_targets_blank=True,M7_M8_unexposed=True,scientific_acceptance=False,
        packaging_dependencies='Python standard library only')
    write(OUT/'PACKAGE_AUDIT.json',audit)
    manifest={p.relative_to(OUT).as_posix():sha(p) for p in sorted(OUT.rglob('*')) if p.is_file()}
    write(OUT/'MANIFEST.sha256.json',manifest)
    with zipfile.ZipFile(archive,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=6) as output:
        for path in sorted(OUT.rglob('*')):
            if path.is_file(): output.write(path,TASK+'/'+path.relative_to(OUT).as_posix())
    with zipfile.ZipFile(archive) as packet:
        assert packet.testzip() is None
        for name,digest in manifest.items(): assert hashlib.sha256(packet.read(TASK+'/'+name)).hexdigest()==digest,name
    result=dict(task_id=TASK,status='FAILED',archive=str(archive),sha256=sha(archive),bytes=archive.stat().st_size,
                verified_files=len(manifest),task_seconds=spent,project_seconds=total,project_remaining_seconds=600-total)
    write(archive.with_suffix('.validation.json'),result)
    print(json.dumps(result,indent=2))

if __name__=='__main__': main()
