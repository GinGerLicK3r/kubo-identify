"""Compact T004 packaging of saved evidence; no scientific imports or new fits."""
import csv
import difflib
import hashlib
import json
from pathlib import Path
import shutil
import zipfile

ROOT=Path(__file__).resolve().parents[1];WORK=ROOT/'workflow/work/Q1_2B_T004'
OUT=ROOT/'workflow/outbox/Q1_2B_T004';ARCHIVE=ROOT/'workflow/outbox/Q1_2B_T004_return.zip'
REVIEW=ROOT/'workflow/inbox/Q1_2B_N256_refinement'
def read(p):return json.loads(p.read_text(encoding='utf-8'))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(p,v):p.parent.mkdir(parents=True,exist_ok=True);p.write_text(json.dumps(v,indent=2,allow_nan=False)+'\n',encoding='utf-8')
def copy(a,b):b.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(a,b)
def sizes():return {p.relative_to(ROOT).as_posix():p.stat().st_size for p in ROOT.rglob('*') if p.is_file() and '.git' not in p.parts and '__pycache__' not in p.parts}
def table(head,rows):return '| '+' | '.join(head)+' |\n| '+' | '.join('---' for _ in head)+' |\n'+''.join('| '+' | '.join(str(x) for x in row)+' |\n' for row in rows)
def csvfile(path,rows):
    with path.open('w',newline='',encoding='utf-8') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader()
        for row in rows:writer.writerow({k:json.dumps(v) if isinstance(v,(dict,list)) else v for k,v in row.items()})


def main():
    assert not ARCHIVE.exists() and not (OUT/'report.md').exists(),'Preserve completed returns'
    runs=sorted(WORK.glob('science-*'));controls=sorted(WORK.glob('controls-*'));assert len(runs)==len(controls)==1
    run,control=runs[0],controls[0];m=read(run/'metrics.json');execution=read(run/'execution.json');probe=read(control/'execution.json')
    assert m['complete'] and m['numerical_quality'] and not m['required_failures'] and execution['status']=='PASSED'
    assert probe['status']=='CONTROL_VERIFIED' and m['solver_calls']==6 and m['fit_calls']==m['raw_svd_calls']==1
    assert 'Ran 8 tests' in (run/'test_output.txt').read_text() and (run/'test_output.txt').read_text().strip().endswith('OK')
    plan=read(WORK/'evaluation_plan.json');cfg=plan['config'];old=read(WORK/'old_file_manifest.json')
    for rel,h in {**plan['input_sha256'],**plan['code_sha256'],**plan['protected_scientific_files']}.items():assert sha(ROOT/rel)==h,rel
    unchanged=[p for p in old['files'] if p not in plan['mutable_old_paths']]
    for p in unchanged:assert sha(ROOT/p)==old['files'][p]['sha256'],p
    for w in m['witnesses']:assert sha(ROOT/w['path'])==w['sha256']
    assert sha(OUT/'FIT_FREEZE_N256.json')==m['fit_freeze_sha256']
    assert sha(OUT/'RICHARDSON_FREEZE.json')==m['richardson_freeze_sha256']
    assert sha(OUT/'fit_sufficient_stats.json')==m['fit']['sufficient_stats_sha256']
    ledger=ROOT/'workflow/budget_ledger.csv';assert ledger.read_bytes().startswith((WORK/'before/workflow/budget_ledger.csv').read_bytes())
    with ledger.open(newline='',encoding='utf-8') as f:events=list(csv.DictReader(f))
    starts={r['command_id'] for r in events if r['status']=='STARTED'};ends=[r for r in events if r['status']!='STARTED']
    assert starts=={r['command_id'] for r in ends} and len(starts)==len(ends)
    task_ends=[r for r in ends if r['task_id']=='Q1_2B_T004'];assert len(task_ends)==2
    state=read(ROOT/'workflow/state.json');before=read(WORK/'before/workflow/state.json');task=state['per_task_consumption']['Q1_2B_T004']
    spent=task['numerical_subprocess_seconds'];total=state['cumulative_numerical_subprocess_seconds']
    assert abs(total-before['cumulative_numerical_subprocess_seconds']-spent)<1e-7
    assert abs(spent-sum(float(r['elapsed_seconds']) for r in task_ends))<1e-7
    digest=hashlib.sha256(json.dumps(plan['code_sha256'],sort_keys=True).encode()).hexdigest()
    flags={k:m[k] for k in ('numerical_quality','refinement_quality_success','recovery_success','exposed_transfer_success')}
    exposure=dict(task_id='Q1_2B_T004',N=256,case_ids=m['exposed_cases'],status='EXPOSED',
        transfer_case_ids=['Tmix','Tani','Tcoupled'],transfer_role='Previously exposed in T003; refinement diagnostics only',
        event_log='workflow/work/Q1_2B_T004/evaluation_events.jsonl',event_log_sha256=sha(WORK/'evaluation_events.jsonl'),
        prior_T003_exposure=plan['prior_transfer_exposure'])
    task.update(status='READY_FOR_REVIEW',solver_calls=6,matrix_samples=393216,fitting_problems=1,raw_svd_diagnostics=1,
        physics_reruns=0,shifted_solves=0,test_methods_passed=8,checks_passed=len(m['checks']),**flags)
    state.update(state_version=19,scientific_status='READY_FOR_REVIEW',latest_return_path='workflow/outbox/Q1_2B_T004/report.md',
        repository_version_or_hash='sha256:'+digest,
        current_summary='Q1_2B stages 1-3 accepted within scoped tasks. N256 refinement completed six base solves and one calibration fit, with all predeclared targets passing. READY_FOR_REVIEW; exposed transfer diagnostics remain exposed and no later task is authorized.')
    state['branches']['Q1_2B'].update(status='READY_FOR_REVIEW',accepted_stages=[1,2,3],active_task_id='Q1_2B_T004',
        latest_return_path=state['latest_return_path'],pending_review='N256 refinement, one new calibration fit and exposed transfer diagnostics',
        refinement_fit_id='FULL_N256',refinement_beta=m['fit']['beta'],
        refinement_fit_freeze_path='workflow/outbox/Q1_2B_T004/FIT_FREEZE_N256.json',refinement_fit_freeze_sha256=m['fit_freeze_sha256'],
        refinement_exposure=exposure,later_steps_authorized=False,
        unresolved_issues=['T004 scientific review pending.','Three-grid orders and Richardson estimates are diagnostics, not a continuum proof.','Previously exposed transfer cases cannot establish untouched generalization.'])
    state['measured_evidence_by_task']['Q1_2B_T004']=dict(task_id='Q1_2B_T004',scientifically_accepted=False,
        tests_passed=8,checks_passed=len(m['checks']),checks_failed=0,base_solves=6,shifted_solves=0,fitting_problems=1,
        beta256=m['fit']['beta'],coefficient_observed_orders=[r['observed_p'] for r in m['coefficient_convergence']],
        source_deviations=m['coefficient_source_comparison']['absolute_deviation'],exposure=exposure,
        metrics_path='workflow/outbox/Q1_2B_T004/metrics.json',**flags)
    state['decision_history'].append(dict(date='2026-10-15',actor='local_executor',decision='RETURN_Q1_2B_T004_READY_FOR_REVIEW_AND_STOP',
        scientific_batches=1,repairs=0,base_solves=6,fitting_problems=1,scientifically_accepted=False,**flags))
    state['unresolved_questions']=[q for q in state['unresolved_questions'] if not q.startswith('Q1_2B_T004 numerical')]
    state['unresolved_questions'].append('Online review of Q1_2B_T004 pending. No N512, later task or further coefficient fit authorized.')
    save(ROOT/'workflow/state.json',state)
    completion=('\n\nQ1_2B_T004 completed one control and one shared science/test batch: six N256\n'
        'base solves, zero shifted solves, one calibration OLS and one raw-design SVD\n'
        'diagnostic. Eight tests and 238 numerical checks passed without repairs.\n'
        'All refinement, recovery and exposed-transfer criteria passed. FULL_N256\n'
        'and diagnostic Richardson estimates were frozen before source comparison.\n'
        'Only compact statistics and witnesses persist; no full N256 arrays were\n'
        'cached. Stage 4 is READY_FOR_REVIEW, not scientifically accepted. Retain\n'
        'the stage-3 EXPOSED record and historical FULL_N128 freeze unchanged.\n'
        'Reuse `workflow/outbox/Q1_2B_T004/` and its return ZIP. No rerun, N512 or\n'
        'later work is authorized.\n')
    for name in ('AGENTS.md','README.md'):
        with (ROOT/name).open('a',encoding='utf-8') as f:f.write(completion)
    for p in run.iterdir():
        if p.is_file():copy(p,OUT/p.name)
    for p in control.iterdir():
        if p.is_file():copy(p,OUT/'control_probe'/p.name)
    for name in ('evaluation_plan.json','evaluation_plan.sha256','evaluation_events.jsonl','old_file_manifest.json','authorized_state.json','incoming_manifest.json'):
        copy(WORK/name,OUT/name)
    for a,b in ((WORK/'executed_source',OUT/'executed_source'),(WORK/'before',OUT/'before'),(REVIEW,OUT/'incoming_context')):shutil.copytree(a,b)
    for name in ('SOURCE_CONTRACT.md','SCOPE_AMENDMENT.md','ANALYTIC_NOTES.md'):copy(ROOT/'workflow/inbox/Q1_2B_restart'/name,OUT/'source_context'/name)
    copy(ROOT/cfg['historical_freeze'],OUT/'historical/FIT_FREEZE_T002.json')
    for taskid in ('Q1_2B_T001','Q1_2B_T003'):
        oldmetrics=read(ROOT/'workflow/outbox'/taskid/'metrics.json')
        save(OUT/f'historical/{taskid}_convergence_excerpt.json',dict(source_metrics_path=f'workflow/outbox/{taskid}/metrics.json',
            source_metrics_sha256=sha(ROOT/'workflow/outbox'/taskid/'metrics.json'),
            historical_inputs=[h for h in plan['historical_inputs'] if taskid in h['path']]))
    for rel in ('scripts/prepare_q1_refinement.py','scripts/package_q1_refinement.py','AGENTS.md','README.md'):copy(ROOT/rel,OUT/'administrative'/rel)
    copy(ROOT/'workflow/state.json',OUT/'state_after.json');copy(ledger,OUT/'budget_ledger_after.csv')
    save(OUT/'array_manifest.json',dict(full_arrays=m['arrays'],witnesses=m['witnesses'],grid_schema=cfg['grid_schema'],full_array_persistence=False))
    save(OUT/'exposure_summary.json',exposure)
    save(OUT/'immutability_checks.json',dict(old_files_verified=len(unchanged),all_unchanged=True,mutable_old_paths=plan['mutable_old_paths'],
        protected_scientific_files=plan['protected_scientific_files'],ledger_prefix_preserved=True,unmatched_starts=[],
        previous_fit_freeze_sha256=sha(ROOT/cfg['historical_freeze']),prior_exposure_sha256=sha(ROOT/'workflow/work/Q1_2B_T003/exposure_events.jsonl')))
    prov=dict(task_id='Q1_2B_T004',ticket_sha256=sha(ROOT/'workflow/inbox/Q1_2B_T004.md'),source_digest=digest,
        source_pdf_sha256=sha(ROOT/'workflow/inbox/Q1_2B_restart/source/Non_uniform_Hall_conductivity_and_hydrodynamics.pdf'),
        plan_sha256=sha(WORK/'evaluation_plan.json'),fit_freeze_sha256=m['fit_freeze_sha256'],richardson_freeze_sha256=m['richardson_freeze_sha256'],
        code_sha256=plan['code_sha256'],input_sha256=plan['input_sha256'],
        git='Pre-existing untracked project, no commits; exact executed snapshots and before/after diff supplied.',AI_usage='unavailable')
    save(OUT/'provenance.json',prov)
    changed=['src/qgeom/q1_refinement.py','tests/test_q1_refinement.py','configs/Q1_2B_T004.json',
        'scripts/prepare_q1_refinement.py','scripts/package_q1_refinement.py','scripts/run_task.py','AGENTS.md','README.md']
    diff=[]
    for rel in changed:
        p=WORK/'before'/rel;prior=p.read_text(encoding='utf-8').splitlines(keepends=True) if p.exists() else []
        diff.extend(difflib.unified_diff(prior,(ROOT/rel).read_text(encoding='utf-8').splitlines(keepends=True),fromfile='a/'+rel if prior else '/dev/null',tofile='b/'+rel))
    (OUT/'changes.diff').write_text(''.join(diff),encoding='utf-8')
    csvfile(OUT/'coefficient_convergence.csv',[dict(r,source_deviation=m['coefficient_source_comparison']['absolute_deviation'][i]) for i,r in enumerate(m['coefficient_convergence'])])
    csvfile(OUT/'source_fd_convergence.csv',[dict(case_id=b['case_id'],**b['source_fd_convergence']) for b in m['blocks']])
    csvfile(OUT/'evaluations.csv',[dict(case_id=b['case_id'],N=256,role=b['role'],predictor=k,**v) for b in m['blocks'] for k,v in b['predictions'].items()])
    csvfile(OUT/'geometry_errors.csv',[dict(case_id=b['case_id'],component=k,**v) for b in m['blocks'] for k,v in b['geometry_errors'].items()])
    csvfile(OUT/'checks.csv',[dict(case_id=c.get('case_id',''),N=c.get('N',''),**{k:v for k,v in c.items() if k not in ('case_id','N')}) for c in m['checks']])
    exe=read(run/'command.json')['argv'][0];commands=[f"& '{exe}' -B scripts/run_task.py --task Q1_2B_T004 --phase {phase}" for phase in ('controls','science')]
    (OUT/'reproduction_commands.txt').write_text('\n'.join(commands)+'\n\nCompleted commands; reuse saved evidence. Duplicate successful batches are refused.\n',encoding='utf-8')
    peak=max(int(r['peak_memory_bytes']) for r in task_ends)
    resource=dict(task_seconds=spent,project_seconds=total,task_remaining_seconds=60-spent,project_remaining_seconds=600-total,
        control_seconds=float(probe['elapsed_seconds']),science_seconds=float(execution['elapsed_seconds']),repairs=0,base_solves=6,
        shifted_solves=0,fit_calls=1,raw_SVD_diagnostics=1,matrix_samples=393216,workers=1,threads=2,
        peak_memory_bytes=peak,memory_target_bytes=2147483648,memory_cap_enforced=False,AI_usage='unavailable',
        baseline_project_bytes=old['total_bytes'],limits=cfg['limits'],final_storage_sidecar='workflow/outbox/Q1_2B_T004_return.validation.json')
    save(OUT/'resource_accounting.json',resource)
    coef_table=table(['coefficient','N64','N128','N256','abs deviation N256','observed p','Richardson (diagnostic)'],[
        [r['coefficient']]+[f"{r[k]:.17g}" for k in ('beta64','beta128','beta256')]+[f"{m['coefficient_source_comparison']['absolute_deviation'][i]:.10g}",f"{r['observed_p']:.9f}",f"{r['beta_infinity_diagnostic']:.17g}"] for i,r in enumerate(m['coefficient_convergence'])])
    prediction_table=table(['case / role','beta256 FD R','beta128 on N256 FD R','source FD R','beta256 analytic R','source analytic R'],[
        [b['case_id']+' / '+b['role']]+[f"{100*b['predictions'][k]['relative_l2']:.6f}%" if k!='source_diag' else f"{b['predictions'][k]['relative_l2']:.3e}" for k in ('beta256_FD','beta128_FD','source_FD','beta256_diag','source_diag')] for b in m['blocks']])
    convergence_table=table(['case','source FD E64','E128','E256','p64->128','p128->256','improves'],[
        [b['case_id']]+[f"{b['source_fd_convergence'][k]:.9g}" for k in ('E64','E128','E256','order64_128','order128_256')]+['PASS' if b['source_fd_improves'] else 'FAIL'] for b in m['blocks']])
    geom_table=table(['case N256','gxx relative L2','gxy relative L2','Dx(gxy) relative L2'],[
        [b['case_id']]+[f"{b['geometry_errors'][k]['relative_l2']:.9e}" for k in ('gxx','gxy','dgxy')] for b in m['blocks']])
    abs_table=table(['case','MSE','absolute RMS','max abs','label L2','label RMS','mean residual (real, imag)'],[
        [b['case_id']]+[f"{b['predictions']['beta256_FD'][k]:.9e}" for k in ('mse','absolute_rms','max_abs','label_l2','label_rms')]+[str(b['predictions']['beta256_FD']['mean_residual'])] for b in m['blocks']])
    quality_table=table(['check family','max normalized residual','limit'],[
        [prefix,f"{max(c['value'] for c in m['checks'] if c['name'].startswith(prefix)):.9e}",'1e-10'] for prefix in ('eigenpair','orthonormal','completeness','Sx_formula','Sy_formula','Y_K_imaginary','nested_N128_labels','nested_N128_analytic_features','source_analytic')])
    report=f'''# Return - Q1_2B_T004, version 1.0

Status: **READY_FOR_REVIEW**. Numerical quality, refinement quality, coefficient
recovery and exposed-transfer descriptive criteria all passed. Stages 1-3 retain
their scoped online acceptance; T004 is not scientifically accepted.
State: 17 before -> 18 authorized -> 19 returned.
Ticket SHA-256: `{prov['ticket_sha256']}`.
Source PDF SHA-256: `{prov['source_pdf_sha256']}`.
Plan SHA-256: `{prov['plan_sha256']}`.
N256 fit-freeze SHA-256: `{m['fit_freeze_sha256']}`.
Richardson-freeze SHA-256: `{m['richardson_freeze_sha256']}`.
Executed-source digest: `{digest}` (component hashes in provenance.json).

## 1. What actually ran

One control probe and one shared science/test batch completed C0,CX,CY at N256,
one three-column calibration OLS fit, then Tmix,Tani,Tcoupled at N256. Exactly six
batched eigensolves covered 393,216 two-by-two matrices. No shifted-q solve, old
grid recomputation, extra fit or old test-suite run occurred. One raw-design SVD
was used solely for the required conditioning diagnostic. Eight tests and all
{len(m['checks'])} numerical checks passed, with no repairs or missing dependencies.

Science attempt {execution['attempt_id']} / {execution['command_id']} ran
{execution['start_utc']} through {execution['end_utc']} UTC. The exact
commands, caps and logs are included. Four fixed witnesses per case (24 total)
are copied from those grids. Full N256 arrays existed only in RAM.

## 2. Scientific result

The new primary calibration fit, in original feature units, is

    beta_256 = (1.0005107947982423, -1.0009160310387715, -1.00193260082495).

**Measured:** each coefficient is closer to (1,-1,-1) than its N128 estimate.
The largest absolute deviation is {m['coefficient_source_comparison']['maximum_deviation']:.12g},
below 0.003. All calibration relative L2 errors are below 0.005 (0.5%). The
source-vector-on-FD error decreases from historical N128 for all six cases.
All three exposed transfer errors are also below 0.005.

**Source-defined:** the target remains the coefficient of i*qx in the symmetric
xy/yx reduced static interband paramagnetic kernel, with occupied k anchored and
midpoint currents. Phi1=(Sx/gap)gxy_FD, Phi2=(Sy/gap)gxx_FD and Phi3=Dx(gxy_FD).
Units e=hbar=a_lattice=1, mu=0 and T=0; no change to the supplied manuscript's
Eq. (12) representation or its omitted full-derivative/diamagnetic contributions.
This is not a complete symmetric conductivity, nonzero linear-q Hall response,
or discovery of an unrestricted feature basis.

**Interpretation:** observed coefficient orders are close to two and the
source-vector FD errors approach second-order refinement. This supports the
finite-difference interpretation for these grids/models. Three resolutions and
Richardson diagnostics do not prove a continuum limit. Transfer cases were
already exposed in T003; these are refinement diagnostics, not untouched tests.

## 3. Evidence tables

Historical N64/N128 coefficients were read from the original T002 freeze, without
refitting. p=log2(abs(beta64-beta128)/abs(beta128-beta256)); it was not set to 2.

{coef_table}
All Richardson denominators were finite and safe under the predeclared relative
threshold 1e-12. beta_inf=beta256+(beta256-beta128)/(2**p-1). FIT_FREEZE_N256.json
and RICHARDSON_FREEZE.json were written before comparison to (1,-1,-1).
Richardson values never enter a prediction. No irregular/undefined order was
encountered; the CSV includes differences, ratios, denominators and status fields.

All five prescribed or QA predictors at N256 (only beta256 FD is primary):

{prediction_table}
All primary calibration and exposed-transfer cases meet R<0.005. The old beta128
on new N256 features is retained as a diagnostic; it is not selected as a new
primary. The source vector is also diagnostic only.

Primary predictions use the original complex Y_K for errors:

{abs_table}
Mean residual equals the signed complex BZ integral under dkx*dky/(2*pi)^2;
integrated comparison is absolute only. These are full-grid pointwise errors,
not per-momentum percentage bounds. evaluations.csv contains the same complete
metrics for all 30 case/predictor combinations, without clipping signs.

Source-vector FD refinement (R values, not percentages):

{convergence_table}
Pairwise error order is log2(Ecoarse/Efine). The additional three-grid difference
order is recorded explicitly in source_fd_convergence.csv; it is distinct from
the pairwise estimate and is not forced to two. All six E256<E128 targets pass.

Separate geometric finite-difference errors:

{geom_table}
No additional per-component geometry threshold was introduced. Absolute errors
and diagnostic means are retained in geometry_errors.csv and metrics.json.

## 4. Independent verification and sufficient statistics

Calibration H/current matrices use the unchanged accepted q1_kernel constructor;
transfer cases use the unchanged accepted q1_transfer_model. Both pass numerical
eigenpairs to the accepted direct matrix derivative. Projector differences use
unchanged q1_geometry; normalized-d diagnostics use the accepted calibration and
transfer diagnostic modules. Analytical geometry never constructs Y_K or the
primary FD features. Source comparisons are deferred until both freezes exist.

{quality_table}
Hermiticity, spectra, projectors, numerical Sx/Sy, complex residuals, and matched
N256[::2,::2] vs historical N128 labels/analytic features passed. FD features are
not required to match across grids. Spectral safety retains the existing >=0.5
gap and mu-distance gates and model-specific analytical bounds. Per-case measured
minima and every normalized denominator are in metrics.json/checks.csv.

Accepted training-only RMS column scaling was reused, without centering, target
scaling, intercept, regularization, feature selection or source constraints.
The fit consumed exactly 196,608 calibration rows via lstsq(rcond=1e-12), followed
by conversion to original units. Raw and scaled ranks are both 3.
Raw singular values: {m['fit']['raw_singular_values']}.
Scaled singular values: {m['fit']['scaled_singular_values']}.
Raw condition number: {m['fit']['raw_condition_number']:.12g}; scaled condition
number: {m['fit']['scaled_condition_number']:.17g}. Stationarity residual is
{m['fit']['stationarity']:.9e}, denominator {m['fit']['stationarity_denominator']:.12g};
the accepted normalized threshold is 1e-10. There was one OLS call and one raw
SVD diagnostic, independently counted by the test harness.

fit_sufficient_stats.json provides global and individual C0/CX/CY row counts,
G=X^T X, v=X^T real(Y_K), t=real(Y_K)^T real(Y_K), column norms, label norms and
complex-label imaginary energy. A reviewer can reconstruct the unique OLS
coefficient from G*beta=v; no normal-equation fit was used locally. The global
complex residual sum of squares is t-2 beta^T v+beta^T G beta+||Im(Y_K)||^2.
The saved-statistics test verified stationarity, summation and this residual
against full-grid evaluation, without a second fit. Near-zero residuals obtained
by subtracting these terms have floating-point cancellation; no clipping is used.

diagnostic_sufficient_stats.json supplies FD and analytical statistics for all
six cases. Tests reconstructed every predictor MSE and signed mean within stated
roundoff tolerances. Full-grid maximum errors are measured scalar records, not
reconstructible from Gram statistics alone. The storage-limited return preserves
four fixed witnesses per case and full-array hashes/shapes/dtypes, rather than
pretending it contains enough pointwise data to independently recover every
discarded intermediate or maximum error. No full N256 array cache is retained.

## 5. Resource accounting

Task numerical/test/control time: {spent:.9f} s of 60 s, including
{float(probe['elapsed_seconds']):.9f} s control and {float(execution['elapsed_seconds']):.9f} s science/tests.
Retained project time: {total:.9f} s of 600 s. One initial batch, zero repairs.
One CPU worker and seven numerical thread caps set to 2 before NumPy imports.
The runner enforces a 30 s science command ceiling, remaining aggregate budgets,
project lock and Windows Job Object descendant containment. The single intentional
control timeout is 1 s; measured startup/termination overhead is charged as well.
All STARTED records have terminal pairs; no interrupted or hidden attempts exist.

Measured peak worker memory is {peak:,} bytes. The 2 GiB target is advisory,
not an enforced memory cap. AI usage/cost is unavailable. These times describe
numerical/control subprocesses, not editing, packaging or AI interaction time.

Baseline retained project: {old['total_bytes']:,} bytes. Full N256 arrays were
kept in RAM and discarded after sufficient statistics/witnesses were produced.
The final ZIP, incremental artifacts and retained project are checked against
4 MiB, 6 MiB and 100 MiB respectively. Exact final sizes and archive SHA are in
the adjacent Q1_2B_T004_return.validation.json sidecar to avoid self-reference.
No prior evidence was deleted and no cap increased.

## 6. Reproduction and changes

Actual completed commands from the project root:

```powershell
{commands[0]}
{commands[1]}
```

Python {m['versions']['python']}, NumPy {m['versions']['numpy']}, {m['versions']['platform']}.
No installation/download was required. Reuse completed evidence: the runner
refuses a duplicate successful batch. New task-specific evaluator/tests reuse
accepted physics, QA helpers and OLS; only runner registration changed among
execution infrastructure. Full executed snapshots, config, input hashes and
changes.diff are included. No Git commit exists; the prior untracked project is
preserved. All {len(unchanged)} immutable prior files were verified unchanged.

## 7. Failure analysis and integrity notes

No implementation failures, repairs, numerical-quality failures or unmet
scientific targets occurred. No old physics/grid computations were repeated.
T003 acceptance was added only after matching its exact return archive hash.
Historical state/ledger and source manifests were verified before authorization.
The original FULL_N128 fit and transfer exposure log remain unchanged.

Plan and code hashes precede all N256 evaluation. Exactly C0,CX,CY entered the
single fit; both coefficient freezes precede source comparison, and all Tmix,
Tani,Tcoupled N256 evaluations follow those freezes. The event log records the
ordering. All transfer cases remain EXPOSED, and N256 outcomes are also exposed
for future development. Hashes/logs support workspace chronology, without a
claim about unrecorded activity outside the supplied project.

## 8. State and proposed next step

State version 19 is READY_FOR_REVIEW. All four result flags are true but do not
constitute online acceptance. Retain the compact statistics, both freezes,
witnesses, metrics, code/plan hashes and old evidence. Remaining task budget is
{60-spent:.9f} s and project budget {600-total:.9f} s; these balances do not
authorize more computation. Before/after state and append-only ledger are included.
Next step: online review of the N256 refinement packet. No N512, new fit,
additional models, neural experiment or later task has been started.
'''
    (OUT/'report.md').write_text(report,encoding='utf-8')
    current=sizes();resource.update(pre_seal_project_bytes=sum(current.values()),pre_seal_incremental_bytes=sum(current.values())-old['total_bytes']);save(OUT/'resource_accounting.json',resource)
    files={p.relative_to(OUT).as_posix():dict(bytes=p.stat().st_size,sha256=sha(p)) for p in sorted(OUT.rglob('*')) if p.is_file()}
    save(OUT/'MANIFEST.json',dict(task_id='Q1_2B_T004',files=files,manifest_excludes_itself=True))
    with zipfile.ZipFile(ARCHIVE,'x',compression=zipfile.ZIP_DEFLATED,compresslevel=6) as z:
        for p in sorted(OUT.rglob('*')):
            if p.is_file():z.write(p,'Q1_2B_T004/'+p.relative_to(OUT).as_posix())
    assert ARCHIVE.stat().st_size<=cfg['limits']['archive_bytes']
    with zipfile.ZipFile(ARCHIVE) as z:
        assert z.testzip() is None
        for rel,meta in files.items():
            data=z.read('Q1_2B_T004/'+rel);assert len(data)==meta['bytes'] and hashlib.sha256(data).hexdigest()==meta['sha256'],rel
        assert z.read('Q1_2B_T004/state_after.json')==(ROOT/'workflow/state.json').read_bytes()
        assert z.read('Q1_2B_T004/budget_ledger_after.csv')==ledger.read_bytes()
    assert not list((ROOT/'workflow/work').rglob('runner.lock'))
    for p in unchanged:assert sha(ROOT/p)==old['files'][p]['sha256'],p
    val=dict(task_id='Q1_2B_T004',status='READY_FOR_REVIEW',archive_sha256=sha(ARCHIVE),archive_bytes=ARCHIVE.stat().st_size,
        manifested_payloads=len(files),all_hashes_and_sizes_valid=True,crc_valid=True,live_state_ledger_match=True,
        prior_ledger_prefix_preserved=True,unchanged_old_files=len(unchanged),runner_lock_absent=True,limits=cfg['limits'],**flags)
    sidecar=ARCHIVE.with_suffix('.validation.json');save(sidecar,val)
    for _ in range(3):
        current=sizes();val.update(final_project_bytes=sum(current.values()),incremental_task_bytes=sum(current.values())-old['total_bytes']);save(sidecar,val)
    assert sum(sizes().values())==val['final_project_bytes']
    assert val['final_project_bytes']<=cfg['limits']['project_bytes'] and val['incremental_task_bytes']<=cfg['limits']['incremental_bytes']
    print(json.dumps(val,indent=2))


if __name__=='__main__':main()
