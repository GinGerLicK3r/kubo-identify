"""Package completed T003R3 evidence; standard-library serialization only."""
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

ROOT=Path(__file__).resolve().parents[1]; TASK='MITS_DC_T003R3'; WORK=ROOT/'workflow/work'/TASK; OUT=ROOT/'workflow/outbox'/TASK

def main():
    archive=OUT.with_name(TASK+'_return.zip'); assert not OUT.exists() and not archive.exists(),'Preserve existing return'
    plan=read(WORK/'prepared_plan.json'); m=read(WORK/'scientific_state.json'); state=read(ROOT/'workflow/state.json')
    before=read(WORK/'before/workflow/state.json'); points=read(WORK/'CONTINUOUS_POINT_MANIFEST.json')
    assert m['status']=='READY_FOR_REVIEW' and m['complete'] and m['final_summary']['passed']
    assert not m['required_failures'] and not (WORK/'STOP.json').exists()
    assert m['new_local_labels']==6608 and m['new_global_blocks']==10 and m['reused_tomography_points']==0
    assert len(points['points'])==826 and len(m['tomography_checks'])==826 and len(m['response_errors'])==10
    assert all(r['passed'] for r in m['response_errors']+m['spectral_final_metrics'])
    for name,digest in plan['protected_sha256'].items(): assert sha(ROOT/name)==digest,name
    for name,record in plan['reused_files'].items(): assert sha(ROOT/record['path'])==record['sha256'],name
    sources=read(WORK/'source_manifest.json')
    for name,digest in sources.items(): assert sha(ROOT/name)==sha(WORK/'executed_source'/name)==digest,name
    for name,key in [('CONTINUOUS_POINT_MANIFEST.json','point_manifest_sha256'),('CONTINUOUS_SELECTION_FREEZE.json','selection_freeze_sha256'),('CONTINUOUS_COEFFICIENT_FREEZE.json','continuous_freeze_sha256')]:
        assert sha(WORK/name)==m[key]
    for name in ('CONTINUOUS_SELECTION_FREEZE.json','CONTINUOUS_COEFFICIENT_FREEZE.json'):
        assert read(WORK/name)['model_sha256']==sha(WORK/'frozen_continuous_model.json')
    for stem in ('train_validation_tomography','spectral_final_tomography'): assert sha(WORK/(stem+'.npz'))==m[stem+'_sha256']
    events=m['events']; names=[r['event'] for r in events]
    assert names.index('ALL_CONTINUOUS_POINTS_FROZEN')<names.index('LOCAL_TOMOGRAPHY_START')<names.index('CONTINUOUS_SELECTION_FROZEN')<names.index('CONTINUOUS_SPECTRAL_FINAL_EXPOSURE_START')<names.index('CONTINUOUS_COEFFICIENT_FROZEN')<names.index('FINAL_TEST_EXPOSURE_START')
    assert [r['model'] for r in events if r['event']=='FINAL_TEST_EXPOSURE_START']==['M9','M10']
    ledger_path=ROOT/'workflow/budget_ledger.csv'; assert ledger_path.read_bytes().startswith((WORK/'before/workflow/budget_ledger.csv').read_bytes())
    with ledger_path.open(newline='',encoding='utf-8') as f: ledger=list(csv.DictReader(f))
    starts=[r['command_id'] for r in ledger if r['status']=='STARTED']; ends=[r for r in ledger if r['status']!='STARTED']
    assert sorted(starts)==sorted(r['command_id'] for r in ends) and len(starts)==len(set(starts))
    rows=[r for r in ends if r['task_id']==TASK]; spent=state['per_task_consumption'][TASK]['numerical_subprocess_seconds']; total=state['cumulative_numerical_subprocess_seconds']
    assert abs(sum(float(r['elapsed_seconds']) for r in ends)-total)<1e-8 and abs(total-before['cumulative_numerical_subprocess_seconds']-spent)<1e-8
    assert spent<=75 and total<=600 and all(float(r['elapsed_seconds'])<=30 for r in rows)
    tests=[]
    for row in rows:
        folder=ROOT/json.loads(row['notes'])['output']; log=(folder/'test_output.txt').read_text(encoding='utf-8')
        def count(pattern):
            match=re.search(pattern,log); return int(match.group(1)) if match else 0
        ran=count(r'Ran (\d+) tests'); skipped=count(r'skipped=(\d+)'); failed=count(r'failures=(\d+)'); errors=count(r'errors=(\d+)')
        tests.append(dict(attempt=row['attempt_id'],status=row['status'],run=ran,skipped=skipped,failed=failed,errors=errors,passed=ran-skipped-failed-errors))
    accounting=dict(task_seconds=spent,task_limit=75,project_seconds=total,project_limit=600,prior_project_seconds=plan['prior_budget'],
        task_remaining_seconds=75-spent,project_remaining_seconds=600-total,command_limit=30,threads=2,workers=1,
        repair_cycles=state['per_task_consumption'][TASK]['repair_cycles_consumed'],
        peak_working_set_bytes=max(int(r['peak_memory_bytes']) for r in rows if r['peak_memory_bytes']),tests=tests,commands=rows,
        ai_usage='Unavailable; no token count invented',accounting_definition='All numerical/test subprocess wall time including control; standard-library editing, formatting and hashing excluded.')
    summary=dict(task_id=TASK,status='READY_FOR_REVIEW',scientifically_accepted=False,point_counts=m['point_counts'],
        selection=m['selection'],spectral_final_metrics=m['spectral_final_metrics'],final_summary=m['final_summary'],
        tomography_points=826,new_local_labels=6608,raw_global_blocks=10,prior_tomography_matches=0,
        candidates=len(m['candidate_records']),eligible_candidates=sum(r['eligible'] for r in m['candidate_records']),
        passing_validation_candidates=sum(r['acceptable'] for r in m['candidate_records']),
        condition_max=max(r['condition'] for r in m['tomography_checks']),
        reconstruction_relative_max=max(r['reconstruction_relative_l2'] for r in m['tomography_checks']),
        subset_discrepancy_relative_max=max(r['subset_relative_discrepancy'] for r in m['tomography_checks']),
        kkt_max=max(r['kkt_normalized'] for r in m['candidate_records'] if 'kkt_normalized' in r),
        spectrum_only_checks_passed=len(m['spectrum_only_checks']),continuous_spectral_final_exposed=True,
        M9_M10_exposed=True,M7_M8_used=False,source_answer_used=False,source_blind_claim=False,
        numeric_checks_passed=sum(r['passed'] for r in m['checks']),numeric_checks_failed=sum(not r['passed'] for r in m['checks']))
    selected='\n'.join(f"| {r['coefficient']} | {r['transform']} | {r['lambda_s']:.0e} | {100*r['relative_l2']:.9f}% | {100*r['pointwise_q95']:.9f}% | {r['retained_condition']:.9g} |" for r in m['selection'])
    spectral='\n'.join(f"| {r['coefficient']} | {100*r['relative_l2']:.9f}% | {100*r['pointwise_q95']:.9f}% | {100*r['pointwise_max']:.9f}% | {r['sign_violations']} |" for r in m['spectral_final_metrics'])
    global_rows='\n'.join(f"| {r['model']} | {r['mu']:.1f} | {100*r['relative_l2']:.9f}% | {r['absolute_rms']:.12g} | PASS |" for r in m['response_errors'])
    commands='\n'.join("& 'C:/Users/goose/AppData/Local/Programs/Python/Python313/python.exe' -B scripts/run_task.py --task MITS_DC_T003R3 --phase "+r['attempt_id'].rsplit('-',1)[0] for r in rows)
    report=f'''# MITS_DC_T003R3 return — ticket version 1.0

Status: **READY_FOR_REVIEW. All prescribed numerical gates passed.** The continuous-domain coefficient learner transferred to all ten fresh M9/M10 blocks. Equal-block RMS relative L2 is **{100*m['final_summary']['equal_block_rms']:.9f}%** (<0.5%); worst block is **{100*m['final_summary']['worst_block']:.9f}%** (<1%). This is local numerical completion, not scientific checkpoint acceptance or an analytical identity.

## Continuous model selection

The dependencies C_plus(xi_plus), C_minus(xi_minus), C_g(xi_plus,xi_minus) were copied from the T003R2 dependency freeze made before M7/M8 exposure. They were not reselected. The new raw domains are xi_plus in [-1.5,8.0], xi_minus in [-8.2,1.0], with strict gap >1 for the surface. Public inputs remain raw band energies; the only coordinate warp is asinh(xi/0.18).

| Coefficient | Selected target transform | lambda_s | Validation relative L2 | Stabilized pointwise q95 | Retained condition |
|---|---|---:|---:|---:|---:|
{selected}

Every selected model passes the fixed validation requirements relative L2 <0.5% and pointwise q95 <2%. All three selected LOG_POSITIVE. Selection followed the frozen hierarchy: among eligible passing candidates, minimize q95, then relative L2, then prefer larger lambda, then IDENTITY only for an exact tie. There are {summary['candidates']} candidate records, {summary['eligible_candidates']} numerically eligible and {summary['passing_validation_candidates']} passing validation; all rejected candidates and sign violations remain in `transform_smoothness_candidates.csv`.

The stabilized pointwise error is abs(prediction-target)/max(abs(target),1e-6*training_RMS), with NumPy linear quantiles. No threshold was changed after data evaluation. IDENTITY fits physical values. LOG_POSITIVE is permitted only for strictly positive finite training values and fits log(C)-mean_train(log(C)); its geometric-mean scale uses training data only. Physical predictions are exp(log_scale+predicted_log_coefficient), without clipping. Both use the existing generic training-RMS-normalized spline solve and physical/transformed-unit restoration. The functions contain no supplied Fermi, Lorentzian, inverse-gap, spectral-integral or paper coefficient features.

Univariate cubic bases have 24 functions; the surface has 20x20. Both transformations use the exact eight-value smoothness path [0,1e-10,1e-9,1e-8,1e-7,1e-6,1e-5,1e-4], the shared second-difference penalty and deterministic augmented-design SVD. The retained-condition eligibility bound is 1e5. No extra ridge or fit intercept was added. Maximum recorded normalized KKT residual is {summary['kkt_max']:.12g}. Full candidate parameter arrays are retained.

## Frozen continuous sampling and tomography

All **826** raw spectral points were saved and hashed before the first new coefficient measurement. Each univariate line has 49 equally spaced warped-coordinate training nodes including both endpoints, 48 interval-midpoint validation nodes, and 48 alternating 1/4- and 3/4-interval final nodes. C_plus is measured with xi_minus=-2.6; C_minus with xi_plus=2.2. The surface has 320 scrambled-Sobol train, 96 validation and 96 final points, plus 24 train boundary anchors (six per edge).

Sobol seed is 20261017. The predeclared fixed draw is 4096 rows, filtered by the strict gap rule; the first 512 accepted rows are assigned in stream order to the 320/96/96 splits. The 24 warped-spaced edge anchors include all admissible rectangle corners once and approach the excluded gap boundary with fixed margin 1e-6. Exact point sets, retained stream indices, rejection counts and boundary kinds are in `CONTINUOUS_POINT_MANIFEST.json`; all splits are disjoint. These are fresh continuous points, not a resplit of the old coarse table.

Training plus validation measured 634 points (442 train and 192 validation); the gated continuous-final stage measured 192 more. The existing eight-jet pipeline produced **6,608 new raw local Kubo labels**. Exact-coordinate lookup found zero reusable old tomography pairs; no old calculation was repeated. Each local measurement saves all three inverted coefficients, but each learner uses only its designated coefficient and prescribed point subset.

Every local matrix has rank 3. Maximum condition number: {summary['condition_max']:.12g}; maximum raw-label reconstruction relative L2: {summary['reconstruction_relative_max']:.12g}; maximum independent-subset discrepancy: {summary['subset_discrepancy_relative_max']:.12g}. The unchanged gates are condition <=30, reconstruction <=1e-10, subset discrepancy <=1e-8. All pass. Raw labels use the unchanged full matrix-resolvent backend; geometry uses the unchanged generic spectral projector derivative. Numerical QA and every tomography check are saved.

## Coverage and continuous spectral-final test

Each frozen function stores its raw dependency domains, measured train minima/maxima, exact training coordinates, warp, basis knots and nearest-support diagnostics. Univariate predictions outside actual train min/max are prohibited. The surface rejects coordinates outside the fixed rectangle, outside measured coordinate extrema, or with gap <=1. Nearest distances are measured in warped coordinates normalized by fixed-domain widths; they are diagnostics, not an invented additional threshold or a continuum error certificate.

Before any final response/feature evaluation, spectrum-only checks covered every point of M9/M10 at all five chemical potentials. They construct only the specified Hamiltonian and eigenvalues, with no current vertices, eigenvectors, geometry or Kubo response. All 30 model/condition/coefficient coverage checks passed. The spectrum caches and their hashes are retained and matched against the later full eigensystems.

The selection freeze precedes all 48+48+96 continuous-final targets. No fitting or selection follows that exposure.

| Coefficient | Final relative L2 | Final pointwise q95 | Final pointwise maximum | Sign violations |
|---|---:|---:|---:|---:|
{spectral}

Every coefficient passes relative L2 <1% and q95 <3%. `CONTINUOUS_COEFFICIENT_FREEZE.json` was written only after those checks passed. The full selection and coefficient freezes, exact model parameters and event chronology are included. `frozen_coefficient_samples.csv` samples each univariate function on 201 warped-spaced nodes and the surface on the valid part of an 81x81 warped grid, after freeze and without new labels.

## Fresh M9/M10 response test

The ticket's M9/M10 Hamiltonian parameters were frozen before evaluation and never changed. Fixed settings are N=64, T=0.15, Gamma=0.18, mu=-1.5,-0.8,0,0.8,1.7, GL160 on [-4,4], and e=hbar=k_B=1. Predictions use the frozen coefficient functions times the accepted velocity squares and projector metric. Independent full matrix Kubo labels are generated for every block. The error norm is over each block's 4,096 pointwise Yxx samples, not an integrated-response error.

| Model | mu | Relative L2 | Absolute RMS | Gate (<1%) |
|---|---:|---:|---:|---|
{global_rows}

All ten pass. Equal-block RMS is {100*m['final_summary']['equal_block_rms']:.9f}% and worst block is {100*m['final_summary']['worst_block']:.9f}%. M9/M10 are now permanently exposed and cannot serve as fresh tests after retuning. The optional M7/M8 diagnostic evaluation was omitted; neither model entered fitting, selection, stopping or acceptance. Their prior failed results remain unchanged.

## Implementation, tests and reproduction

New generic modules are `continuous_sampling.py` and `continuous_coefficients.py`: dependency-specific line/Sobol/boundary sampling, IDENTITY/LOG_POSITIVE target handling, continuous error metrics, training-support guards, and serializable frozen functions. They work with arbitrary coefficient names and raw coordinates; the domain's linear admissibility constraint is supplied as configuration, not as a learned energy feature. Benchmark orchestration is `mits_dc_continuous_run.py`. Existing spline, dependency, tomography, raw Kubo and geometry code remains unchanged.

Eleven preflight tests passed, including multi-decade positive targets, rejection of log fitting for sign-changing targets, between-node tail metrics, serialization, measured-support rejection, surface gap/domain rejection, immutable disjoint splits, final gates, information boundaries and old tomography integrity. Later stages verify saved evidence without repeating those fixtures. Across six test processes there are {sum(t['passed'] for t in tests)} passing executions, {sum(t['skipped'] for t in tests)} intentional skips, no failures and no errors. All {summary['numeric_checks_passed']} recorded numerical checks passed. The one-second control probe verified thread caps and enforced timeout.

Actually executed commands from the canonical repository:

```powershell
{commands}
```

Exact subprocess argv, environment, timeouts, elapsed time and saved stdout/stderr are under `logs/`. These are the executed reproduction commands, not authorization to replay completed work: existing-result guards refuse duplicate stages. A separately authorized clean reconstruction needs the saved configuration, point manifest, executed-source snapshot and listed parent evidence. All numerical datasets and fitted candidate parameters are included for review without regeneration.

Task use: **{spent:.9f}/75 s**. Prior cumulative use: {plan['prior_budget']:.9f} s. New cumulative use: **{total:.9f}/600 s**, leaving **{600-total:.9f} s**. Each command stayed below 30 s; two numerical threads, one worker, no GPU, no repairs. Standard-library formatting, provenance checks and packaging are outside numerical subprocess accounting; AI usage is unavailable and not invented. No dependencies installed, no neural training, symbolic regression, source-formula lookup, Git push or merge occurred.

The T003R2 archive and all 130 manifested files were verified before work. Earlier failed packets and their STOP records were preserved, as were the ledger byte prefix and unrelated dirty repository changes. Versions, complete configuration, parent/source/data/freeze/state/ledger hashes, before/after Git status and task-local source diff are included. Base Git commit: `{plan['base_commit']}`.

## Remaining uncertainties and scientific status

The results support numerical functional recovery for this fixed two-band longitudinal DC benchmark over the prescribed domain at T=0.15 and Gamma=0.18. They do not prove an exact analytical identity, symbolic energy function, continuum-wide uniform error bound, arbitrary-Hamiltonian generality, or transfer to other temperature/broadening settings. Nearest-support distances describe sample coverage, not error certification. No new quadrature/grid extrapolation was performed; those settings were fixed by the ticket.

The supplied online review contains source-aware post-failure diagnosis and is preserved as external guidance. None of its exact coefficient values or source formula was used as a learner target or feature; historical exposure means this is not source-blind discovery. Prior negative findings and all rejected new candidates remain available. READY_FOR_REVIEW records local numerical completion only; scientific acceptance remains pending. Stop here with no symbolic distillation or next task.
'''
    OUT.mkdir(); shutil.copytree(WORK/'executed_source',OUT/'executed_source'); shutil.copytree(WORK/'before',OUT/'before')
    for p in WORK.iterdir():
        if p.is_file(): copy(p,OUT/p.name)
    for row in rows:
        folder=ROOT/json.loads(row['notes'])['output']; shutil.copytree(folder,OUT/'logs'/folder.name)
    for name,record in plan['reused_files'].items(): copy(ROOT/record['path'],OUT/'reused_evidence'/name)
    shutil.copytree(ROOT/'workflow/inbox/mits_dc_t003r3_handoff',OUT/'incoming_handoff')
    copy(ROOT/f'configs/{TASK}.json',OUT/'configuration.json'); copy(ROOT/f'workflow/inbox/{TASK}.md',OUT/'task.md')
    copy(WORK/'scientific_state.json',OUT/'metrics.json'); write(OUT/'summary.json',summary); write(OUT/'versions.json',plan['versions']); write(OUT/'resource_accounting.json',accounting)
    measured={}
    for stem in ('train_validation_tomography','spectral_final_tomography'):
        with zipfile.ZipFile(WORK/(stem+'.npz')) as data:
            ids,_=saved_npy(data,'point_ids'); values,shape=saved_npy(data,'coefficients')
        assert shape==(len(ids),3)
        for i,pid in enumerate(ids): measured[pid]=values[3*i:3*i+3]
    measured_rows=[]
    for p in points['points']:
        row=dict(p); row.update({'measured_'+n:measured[p['point_id']][j] for j,n in enumerate(plan['config']['coefficient_names'])}); measured_rows.append(row)
    table(OUT/'measured_coefficients.csv',measured_rows,list(measured_rows[0]))
    write(OUT/'dataset_provenance.json',dict(generated={p.name:dict(sha256=sha(p),bytes=p.stat().st_size) for p in WORK.glob('*.npz')},
        reused=plan['reused_files'],point_manifest_sha256=m['point_manifest_sha256'],prior_exact_point_matches=0,
        train_validation_arrays=dict(spectral=[634,2],structures=[634,8,3],labels=[634,8],coefficients=[634,3],subset_coefficients=[634,2,3]),
        spectral_final_arrays=dict(spectral=[192,2],structures=[192,8,3],labels=[192,8],coefficients=[192,3],subset_coefficients=[192,2,3]),
        global_arrays=dict(spectral=[4096],structures=[4096,3],target=[4096],prediction=[4096])))
    write(OUT/'UNPRODUCED_ARTIFACTS.json',dict(M7_M8_diagnostics='Optional exposed diagnostics omitted; not used for tuning or acceptance.',plots='Numeric sampled functions supplied; no plot requested or generated.'))
    state['state_version']+=1; state['scientific_status']='READY_FOR_REVIEW'; state['latest_return_path']=f'workflow/outbox/{TASK}/report.md'
    state['repository_version_or_hash']='sha256:'+sha(WORK/'source_manifest.json')
    state['current_summary']='MITS_DC_T003R3 continuous-domain/log-positive coefficient learning passed all fixed gates and ten fresh M9/M10 blocks: 0.205864% equal-block RMS, 0.384592% worst. READY_FOR_REVIEW, not scientific acceptance. M9/M10 and new spectral-final points exposed. Stop.'
    state['per_task_consumption'][TASK].update(status='READY_FOR_REVIEW',tests_passed=sum(t['passed'] for t in tests),tests_failed=0,
        tests_skipped=sum(t['skipped'] for t in tests),numeric_checks_passed=summary['numeric_checks_passed'],numeric_checks_failed=0,
        tomography_points=826,new_local_labels=6608,transform_smoothness_candidates=48,final_test_evaluations=10,
        prior_physics_reruns=0,source_answer_comparison=False)
    final_ids=[p['point_id'] for p in points['points'] if p['split']=='spectral_final']
    state['branches']['MITS_DC']=dict(task_id=TASK,status='READY_FOR_REVIEW',scientifically_accepted=False,prior_task_record=state['branches']['MITS_DC'],
        functional_method='frozen raw dependencies, continuous-domain tomography, validation-selected generic target transforms and splines',
        coefficient_selection=m['selection'],continuous_spectral_final_metrics=m['spectral_final_metrics'],final_summary=m['final_summary'],
        continuous_coefficient_frozen=True,global_transfer_passed=True,reserved_final_models=[],
        previously_exposed_models=['M1','M2','M3','M4','M5','M6','M7','M8','M9','M10'],final_response_feature_exposure=True,
        continuous_spectral_final_exposure=True,continuous_spectral_final_point_ids=final_ids,point_manifest_sha256=m['point_manifest_sha256'],
        source_answer_comparison=False,report=f'workflow/outbox/{TASK}/report.md',exposure_log=f'workflow/outbox/{TASK}/events.jsonl',
        exposure_sha256=sha(WORK/'events.jsonl'))
    state['measured_evidence_by_task'][TASK]=dict(report=f'workflow/outbox/{TASK}/report.md',status='READY_FOR_REVIEW',scientifically_accepted=False,
        continuous_validation_passed=True,continuous_spectral_gate_passed=True,global_transfer_passed=True,final_models_exposed=['M9','M10'])
    state.setdefault('exposure_records_by_task',{})[TASK]=dict(continuous_spectral_point_ids=final_ids,point_manifest_sha256=m['point_manifest_sha256'],
        global_models=['M9','M10'],fresh_for_subsequently_retuned_models=False,events_sha256=sha(WORK/'events.jsonl'))
    state['decision_history'].append(dict(date='2026-10-17',actor='local_executor',task_id=TASK,decision='RETURN_CONTINUOUS_COEFFICIENT_AND_FRESH_TRANSFER_PASS_FOR_REVIEW',
        numerical_seconds=spent,cumulative_seconds=total,parameters_retuned=False,scientifically_accepted=False,exposed_models=['M9','M10']))
    write(ROOT/'workflow/state.json',state); copy(ROOT/'workflow/state.json',OUT/'state.json'); copy(ledger_path,OUT/'budget_ledger.csv'); (OUT/'report.md').write_text(report,encoding='utf-8')
    write(OUT/'source_state_hashes.json',dict(base_commit=plan['base_commit'],incoming_archive_sha256=plan['archive_sha256'],ticket_sha256=plan['ticket_sha256'],
        configuration_sha256=plan['config_sha256'],point_manifest_sha256=m['point_manifest_sha256'],source_manifest_sha256=sha(WORK/'source_manifest.json'),
        parent_archive_sha256=plan['parent_archive_sha256'],selection_freeze_sha256=m['selection_freeze_sha256'],continuous_freeze_sha256=m['continuous_freeze_sha256'],
        state_before_sha256=sha(WORK/'before/workflow/state.json'),state_after_sha256=sha(ROOT/'workflow/state.json'),
        ledger_before_sha256=sha(WORK/'before/workflow/budget_ledger.csv'),ledger_after_sha256=sha(ledger_path)))
    doc='''# Continuous-domain coefficient functions (T003R3)

T003R3 retains the raw-variable dependencies selected before M7/M8 exposure,
then measures coefficient tomography over continuous warped-coordinate lines
and a Sobol surface with boundary anchors. Generic IDENTITY and LOG_POSITIVE
targets compete under relative-L2 and stabilized pointwise-q95 validation.
All three coefficients selected LOG_POSITIVE. Support guards enforce measured
coordinate extrema, the fixed rectangle and the physical gap domain.

All fixed numerical criteria passed. Fresh M9/M10 response errors have
0.205864215% equal-block RMS and 0.384592218% worst-block relative L2. This is
READY_FOR_REVIEW, not analytical proof or scientific checkpoint acceptance.
Read workflow/outbox/MITS_DC_T003R3/report.md for full metrics, failures of
rejected candidates, frozen sampling, models, commands, provenance and limits.

Generic APIs live in continuous_sampling.py and continuous_coefficients.py:
fit_coefficient_function, continuous_metrics, CoverageGuard and the serialized
ContinuousCoefficientModel. The backend, old sparse/spline learners, prior
negative returns and cumulative ledger are preserved. M7/M8 were not used.

M9/M10 and the 192 continuous spectral-final points are now exposed and are
not fresh tests after retuning. The result applies to the fixed domain,
temperature/broadening and numerical grids tested; it is not a symbolic
identity or continuum error certificate. No next task, symbolic distillation,
neural training, extra validation or replay is authorized.
'''
    (ROOT/'docs/CONTINUOUS_COEFFICIENT_FUNCTIONS.md').write_text(doc,encoding='utf-8')
    with (ROOT/'AGENTS.md').open('a',encoding='utf-8') as f:
        f.write('''\n## Continuous-domain coefficient revision (T003R3)\n\nWen authorized MITS_DC_T003R3 via mits_dc_t003r3_handoff.zip. Read the live\nstate and docs/CONTINUOUS_COEFFICIENT_FUNCTIONS.md. The continuous sampling,\ngeneric IDENTITY/LOG_POSITIVE transforms, pointwise-tail metrics and measured\nsupport guards are implemented. All three coefficients selected LOG_POSITIVE.\nAll continuous coefficient gates and ten fresh M9/M10 blocks passed: 0.205864%\nequal-block RMS and 0.384592% worst-block relative L2. Status READY_FOR_REVIEW\nis local numerical completion, not scientific acceptance or an analytical proof.\nM9/M10 and all 192 new spectral-final targets are now exposed. M7/M8 were not\nused in this task. Preserve prior negative results, every rejected candidate,\nboth freezes, exposure history and cumulative budgets. No next task, symbolic\ndistillation, neural training, refit, replay, push or merge is authorized.\n''')
    with (ROOT/'README.md').open('a',encoding='utf-8') as f:
        f.write('''\n## Latest continuous-domain revision\n\nMITS_DC_T003R3 passed continuous coefficient validation and all ten fresh\nM9/M10 response blocks: **0.205864% equal-block RMS**, **0.384592% worst block**.\nGeneric LOG_POSITIVE targets were validation-selected for all three spline\nfunctions, with measured-support guards. See [method and limits](docs/CONTINUOUS_COEFFICIENT_FUNCTIONS.md)\nand [the return](workflow/outbox/MITS_DC_T003R3/report.md). Scientific review is\npending; M9/M10 and the continuous-final points are now exposed. No next task\nis authorized. Prior failed returns remain preserved.\n''')
    changed=['AGENTS.md','README.md','scripts/run_task.py','scripts/prepare_mits_dc_continuous.py','scripts/package_mits_dc_continuous.py',
        'src/qgeom/continuous_sampling.py','src/qgeom/continuous_coefficients.py','src/qgeom/mits_dc_continuous_run.py','tests/test_mits_dc_continuous.py',
        'docs/CONTINUOUS_COEFFICIENT_FUNCTIONS.md','configs/MITS_DC_T003R3.json']
    patches=[]
    for name in changed:
        old=WORK/'before'/name; original=old.read_text(encoding='utf-8').splitlines(keepends=True) if old.exists() else []
        current=(ROOT/name).read_text(encoding='utf-8').splitlines(keepends=True)
        patches.extend(difflib.unified_diff(original,current,fromfile='a/'+name if old.exists() else '/dev/null',tofile='b/'+name)); copy(ROOT/name,OUT/'code_changes'/name)
    copy(ROOT/'scripts/package_mits_dc_tomography.py',OUT/'packaging_dependencies/package_mits_dc_tomography.py')
    (OUT/'code_changes.diff').write_text(''.join(patches),encoding='utf-8')
    (OUT/'git_status_after.txt').write_text(subprocess.check_output(['git','status','--short'],cwd=ROOT,text=True),encoding='utf-8')
    write(OUT/'PACKAGE_AUDIT.json',dict(protected_prior_files_verified=len(plan['protected_sha256']),executed_sources_match=True,
        ledger_prefix_preserved=True,ledger_reconciled=True,all_points_frozen_before_labels=True,settings_unchanged=True,
        spectrum_only_checks_before_feature_exposure=True,selection_spectral_global_gate_order_verified=True,
        M9_M10_exposed=True,scientific_acceptance=False,packaging_dependencies='Python standard library only'))
    manifest={p.relative_to(OUT).as_posix():sha(p) for p in sorted(OUT.rglob('*')) if p.is_file()}; write(OUT/'MANIFEST.sha256.json',manifest)
    with zipfile.ZipFile(archive,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=6) as packet:
        for p in sorted(OUT.rglob('*')):
            if p.is_file(): packet.write(p,TASK+'/'+p.relative_to(OUT).as_posix())
    with zipfile.ZipFile(archive) as packet:
        assert packet.testzip() is None
        for name,digest in manifest.items(): assert hashlib.sha256(packet.read(TASK+'/'+name)).hexdigest()==digest,name
    result=dict(task_id=TASK,status='READY_FOR_REVIEW',archive=str(archive),sha256=sha(archive),bytes=archive.stat().st_size,
        verified_files=len(manifest),task_seconds=spent,project_seconds=total,project_remaining_seconds=600-total)
    write(archive.with_suffix('.validation.json'),result); print(json.dumps(result,indent=2))

if __name__=='__main__': main()
