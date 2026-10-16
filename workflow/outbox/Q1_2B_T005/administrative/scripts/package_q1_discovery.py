"""Package compact saved T005 evidence, with no numerical imports or refits."""
import csv
import difflib
import hashlib
import json
from pathlib import Path
import shutil
import zipfile

ROOT=Path(__file__).resolve().parents[1];WORK=ROOT/'workflow/work/Q1_2B_T005';OUT=ROOT/'workflow/outbox/Q1_2B_T005'
REVIEW=ROOT/'workflow/inbox/Q1_2B_feature_discovery';ARCHIVE=ROOT/'workflow/outbox/Q1_2B_T005_return.zip'
def read(p):return json.loads(p.read_text(encoding='utf-8'))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(p,v):p.parent.mkdir(parents=True,exist_ok=True);p.write_text(json.dumps(v,indent=2,allow_nan=False)+'\n',encoding='utf-8')
def copy(a,b):b.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(a,b)
def sizes():return {p.relative_to(ROOT).as_posix():p.stat().st_size for p in ROOT.rglob('*') if p.is_file() and '.git' not in p.parts and '__pycache__' not in p.parts}
def table(head,rows):return '| '+' | '.join(head)+' |\n| '+' | '.join('---' for _ in head)+' |\n'+''.join('| '+' | '.join(str(x) for x in row)+' |\n' for row in rows)
def csvfile(path,rows):
    with path.open('w',newline='',encoding='utf-8') as f:
        wr=csv.DictWriter(f,fieldnames=list(rows[0]));wr.writeheader()
        for row in rows:wr.writerow({k:json.dumps(v) if isinstance(v,(list,dict)) else v for k,v in row.items()})


def main():
    assert not ARCHIVE.exists() and not (OUT/'report.md').exists()
    runs=sorted(WORK.glob('science-*'));controls=sorted(WORK.glob('controls-*'));assert len(runs)==len(controls)==1
    run,control=runs[0],controls[0];m=read(run/'metrics.json');ex=read(run/'execution.json');probe=read(control/'execution.json')
    assert m['complete'] and m['numerical_quality'] and not m['required_failures'] and ex['status']=='PASSED'
    assert probe['status']=='CONTROL_VERIFIED';assert 'Ran 8 tests' in (run/'test_output.txt').read_text()
    assert (run/'test_output.txt').read_text().strip().endswith('OK')
    plan=read(WORK/'evaluation_plan.json');cfg=plan['config'];old=read(WORK/'old_file_manifest.json')
    for rel,h in {**plan['input_sha256'],**plan['code_sha256'],**plan['protected_scientific_files']}.items():assert sha(ROOT/rel)==h,rel
    unchanged=[p for p in old['files'] if p not in plan['mutable_old_paths']]
    for p in unchanged:assert sha(ROOT/p)==old['files'][p]['sha256'],p
    assert sha(OUT/'SELECTION_FREEZE.json')==m['selection_freeze_sha256']
    assert sha(WORK/'reserved_test_manifest.json')==m['reserved_manifest_sha256']
    for w in m['witnesses']:assert sha(ROOT/w['path'])==w['sha256']
    ledger=ROOT/'workflow/budget_ledger.csv';assert ledger.read_bytes().startswith((WORK/'before/workflow/budget_ledger.csv').read_bytes())
    with ledger.open(newline='',encoding='utf-8') as f:events=list(csv.DictReader(f))
    starts={r['command_id'] for r in events if r['status']=='STARTED'};ends=[r for r in events if r['status']!='STARTED']
    assert starts=={r['command_id'] for r in ends} and len(starts)==len(ends)
    task_ends=[r for r in ends if r['task_id']=='Q1_2B_T005'];assert len(task_ends)==2
    state=read(ROOT/'workflow/state.json');before=read(WORK/'before/workflow/state.json');task=state['per_task_consumption']['Q1_2B_T005']
    spent=task['numerical_subprocess_seconds'];total=state['cumulative_numerical_subprocess_seconds']
    assert abs(total-before['cumulative_numerical_subprocess_seconds']-spent)<1e-7
    assert abs(spent-sum(float(r['elapsed_seconds']) for r in task_ends))<1e-7
    selected=m['selected'];assert selected is not None,'This successful-return builder expects the measured positive result'
    names=[f['name'] for f in cfg['features']];selected_names=[names[i] for i in selected['support']]
    digest=hashlib.sha256(json.dumps(plan['code_sha256'],sort_keys=True).encode()).hexdigest()
    exposure=dict(task_id='Q1_2B_T005',N=256,training_exposed=cfg['splits']['training'],validation_exposed=cfg['splits']['validation'],
        reserved_untouched=cfg['splits']['reserved_ids'],reserved_evaluations=0,
        events_path='workflow/work/Q1_2B_T005/evaluation_events.jsonl',events_sha256=sha(WORK/'evaluation_events.jsonl'),
        reserved_manifest_sha256=m['reserved_manifest_sha256'],
        distinction='H5/H6 are used for selection and are exposed; H7/H8 numerical evaluation remains unauthorized.')
    flags=dict(numerical_quality=m['numerical_quality'],validation_success=m['validation_success'],source_support_matches=m['source_support_matches'])
    task.update(status='READY_FOR_REVIEW',base_solves=6,matrix_samples=393216,shifted_solves=0,
        full_OLS_fits=1,Ridge_fits=11,LASSO_problems=31,support_OLS_fits=m['support_ols_calls'],
        test_methods_passed=8,checks_passed=len(m['checks']),reserved_evaluations=0,**flags)
    state.update(state_version=21,scientific_status='READY_FOR_REVIEW',latest_return_path='workflow/outbox/Q1_2B_T005/report.md',
        repository_version_or_hash='sha256:'+digest,
        current_summary='T005 fixed-library sparse identification completed. The three-term selected support passed H5/H6 validation; source support matched only in post-freeze comparison. READY_FOR_REVIEW; H7/H8 remain reserved and untouched.')
    state['branches']['Q1_2B'].update(status='READY_FOR_REVIEW',active_task_id='Q1_2B_T005',accepted_stages=[1,2,3,4],
        latest_return_path=state['latest_return_path'],pending_review='Fixed 12-column sparse identification on H1-H4 training and H5-H6 validation',
        feature_discovery=dict(selection_status=m['selection_status'],selected_support=selected['support'],selected_names=selected_names,
            beta=selected['beta'],freeze_path='workflow/outbox/Q1_2B_T005/SELECTION_FREEZE.json',freeze_sha256=m['selection_freeze_sha256'],exposure=exposure,**flags),
        reserved_test_status='UNTOUCHED',later_steps_authorized=False,
        unresolved_issues=['T005 online review pending.','H5/H6 are selection validation, not untouched final-test evidence.','H7/H8 remain untouched; no evaluation authorized.','Support selection is restricted to this prescribed library and reached LASSO path.'])
    state['measured_evidence_by_task']['Q1_2B_T005']=dict(task_id='Q1_2B_T005',scientifically_accepted=False,tests_passed=8,checks_passed=len(m['checks']),
        base_solves=6,full_OLS_fits=1,Ridge_fits=11,LASSO_problems=31,support_OLS_fits=m['support_ols_calls'],
        selected_support=selected['support'],selected_names=selected_names,beta=selected['beta'],
        validation_errors={c:selected['errors'][c]['relative_l2'] for c in ('H5','H6')},exposure=exposure,
        metrics_path='workflow/outbox/Q1_2B_T005/metrics.json',**flags)
    state['decision_history'].append(dict(date='2026-10-15',actor='local_executor',decision='RETURN_Q1_2B_T005_READY_FOR_REVIEW_AND_STOP',
        scientific_batches=1,repairs=0,reserved_evaluations=0,scientifically_accepted=False,**flags))
    state['unresolved_questions']=[q for q in state['unresolved_questions'] if not q.startswith('Q1_2B_T005 selection')]
    state['unresolved_questions'].append('Online review of Q1_2B_T005 pending. H7/H8 remain untouched; any final test needs a separate user-authorized ticket.')
    save(ROOT/'workflow/state.json',state)
    completion=('\n\nQ1_2B_T005 completed one control and one shared science/test batch: six N256\n'
        'H1-H6 base solves, one full OLS, eleven Ridge fits, 31 LASSO problems and\n'
        'seven distinct-support OLS refits. Eight tests and 306 checks passed with\n'
        'zero repairs. The smallest validation-acceptable support was [0,3,7],\n'
        'frozen before its match to the source support was inspected. H1-H4 are\n'
        'training-exposed and H5-H6 validation-exposed. H7/H8 remain UNTOUCHED,\n'
        'with zero numerical evaluation. T005 is READY_FOR_REVIEW, not accepted.\n'
        'Reuse `workflow/outbox/Q1_2B_T005/` and its ZIP; no reserved final test,\n'
        'new learning, neural work or later task is authorized.\n')
    for filename in ('AGENTS.md','README.md'):
        with (ROOT/filename).open('a',encoding='utf-8') as f:f.write(completion)
    for p in run.iterdir():
        if p.is_file():copy(p,OUT/p.name)
    for p in control.iterdir():
        if p.is_file():copy(p,OUT/'control_probe'/p.name)
    for name in ('evaluation_plan.json','evaluation_plan.sha256','evaluation_events.jsonl','reserved_test_manifest.json',
        'reserved_test_manifest.sha256','feature_manifest.json','hamiltonian_split_manifest.json','old_file_manifest.json','incoming_manifest.json','authorized_state.json'):
        copy(WORK/name,OUT/name)
    for a,b in ((WORK/'executed_source',OUT/'executed_source'),(WORK/'before',OUT/'before'),(REVIEW,OUT/'incoming_context')):shutil.copytree(a,b)
    for name in ('SCOPE_AMENDMENT.md','SOURCE_CONTRACT.md','ANALYTIC_NOTES.md'):copy(ROOT/'workflow/inbox/Q1_2B_restart'/name,OUT/'source_context'/name)
    for rel in ('scripts/prepare_q1_discovery.py','scripts/package_q1_discovery.py','AGENTS.md','README.md'):copy(ROOT/rel,OUT/'administrative'/rel)
    copy(ROOT/'workflow/state.json',OUT/'state_after.json');copy(ledger,OUT/'budget_ledger_after.csv')
    save(OUT/'array_manifest.json',dict(grid_schema=cfg['grid_schema'],full_arrays=m['arrays'],witnesses=m['witnesses'],full_arrays_persisted=False))
    save(OUT/'exposure_summary.json',exposure)
    save(OUT/'immutability_checks.json',dict(old_files_verified=len(unchanged),all_unchanged=True,mutable_old_paths=plan['mutable_old_paths'],
        protected_scientific_files=plan['protected_scientific_files'],ledger_prefix_preserved=True,unmatched_starts=[],
        reserved_manifest_unchanged=True,prior_transfer_exposure_sha256=sha(ROOT/'workflow/work/Q1_2B_T003/exposure_events.jsonl')))
    provenance=dict(task_id='Q1_2B_T005',ticket_sha256=sha(ROOT/'workflow/inbox/Q1_2B_T005.md'),source_digest=digest,
        source_pdf_sha256=sha(ROOT/'workflow/inbox/Q1_2B_restart/source/Non_uniform_Hall_conductivity_and_hydrodynamics.pdf'),
        plan_sha256=m['plan_sha256'],selection_freeze_sha256=m['selection_freeze_sha256'],reserved_manifest_sha256=m['reserved_manifest_sha256'],
        code_sha256=plan['code_sha256'],input_sha256=plan['input_sha256'],
        source_awareness=plan['source_awareness'],git='Pre-existing untracked project, no commits; snapshots and exact small-source diff supplied.',AI_usage='unavailable')
    save(OUT/'provenance.json',provenance)
    changed=['src/qgeom/'+s+'.py' for s in ('q1_discovery_model','q1_discovery_geometry','q1_discovery_fit','q1_discovery_post','q1_discovery')]
    changed+=['tests/test_q1_discovery.py','configs/Q1_2B_T005.json','scripts/prepare_q1_discovery.py','scripts/package_q1_discovery.py','scripts/run_task.py','AGENTS.md','README.md']
    diffs=[]
    for rel in changed:
        p=WORK/'before'/rel;prior=p.read_text(encoding='utf-8').splitlines(keepends=True) if p.exists() else []
        diffs.extend(difflib.unified_diff(prior,(ROOT/rel).read_text(encoding='utf-8').splitlines(keepends=True),fromfile='a/'+rel if prior else '/dev/null',tofile='b/'+rel))
    (OUT/'changes.diff').write_text(''.join(diffs),encoding='utf-8')
    csvfile(OUT/'lasso_path.csv',m['lasso']);csvfile(OUT/'support_refits.csv',m['refits']);csvfile(OUT/'ridge_path.csv',m['ridge'])
    save(OUT/'full_OLS.json',m['full_ols']);save(OUT/'identifiability.json',m['identifiability'])
    models=[('full_OLS',m['full_ols'])]+[(f'Ridge_{i}',r) for i,r in enumerate(m['ridge'])]+[(r['refit_id'],r) for r in m['refits']]
    csvfile(OUT/'model_errors.csv',[dict(model=name,case_id=cid,**v) for name,r in models for cid,v in r['errors'].items()])
    csvfile(OUT/'source_diagnostics.csv',[dict(case_id=d['case_id'],predictor=k,**d[k]) for d in m['source_diagnostics'] for k in ('analytic','numerical_FD','selected','full_OLS','selected_Ridge')])
    csvfile(OUT/'geometry_errors.csv',[dict(case_id=b['case_id'],block=k,**v) for b in m['blocks'] for k,v in b['geometry_errors'].items()])
    csvfile(OUT/'checks.csv',[dict(case_id=c.get('case_id',''),N=c.get('N',''),**{k:v for k,v in c.items() if k not in ('case_id','N')}) for c in m['checks']])
    exe=read(run/'command.json')['argv'][0];commands=[f"& '{exe}' -B scripts/run_task.py --task Q1_2B_T005 --phase {phase}" for phase in ('controls','science')]
    (OUT/'reproduction_commands.txt').write_text('\n'.join(commands)+'\n\nActual completed commands. Reuse valid evidence; duplicate successful batches are refused.\n',encoding='utf-8')
    peak=max(int(r['peak_memory_bytes']) for r in task_ends)
    resource=dict(task_seconds=spent,project_seconds=total,task_remaining_seconds=120-spent,project_remaining_seconds=600-total,
        control_seconds=float(probe['elapsed_seconds']),science_seconds=float(ex['elapsed_seconds']),repairs=0,
        base_solves=6,matrix_samples=393216,shifted_solves=0,reserved_evaluations=0,full_OLS=1,Ridge=11,LASSO=31,support_OLS=m['support_ols_calls'],
        lasso_active_set_acceleration_solves=sum(r['active_set_solves'] for r in m['lasso']),workers=1,threads=2,
        peak_memory_bytes=peak,memory_target_bytes=2147483648,memory_cap_enforced=False,AI_usage='unavailable',
        baseline_project_bytes=old['total_bytes'],limits=cfg['limits'],storage_cap_authority='T005 explicitly sets whole-project target to 120 MiB; prior evidence retained.',
        final_storage_sidecar='workflow/outbox/Q1_2B_T005_return.validation.json')
    save(OUT/'resource_accounting.json',resource)
    support_table=table(['support indices','column names','first path r','H5 R','H6 R','aggregate R','acceptable'],[
        [str(r['support']),', '.join(names[i] for i in r['support']),r['first_path_index'],f"{r['errors']['H5']['relative_l2']:.9g}",f"{r['errors']['H6']['relative_l2']:.9g}",f"{r['validation_aggregate']:.9g}",str(r['acceptable'])] for r in m['refits']])
    errors_table=table(['case / split','selected R','full OLS R','chosen Ridge R','source FD R','source analytic R'],[
        [d['case_id']+(' / train' if d['case_id'] in cfg['splits']['training'] else ' / validation')]+[f"{100*d[k]['relative_l2']:.6f}%" if k!='analytic' else f"{d[k]['relative_l2']:.3e}" for k in ('selected','full_OLS','selected_Ridge','numerical_FD','analytic')] for d in m['source_diagnostics']])
    geometry_table=table(['case','gxx R','gxy R','Dx(gxy) R','Dy(gxx) R','min gap','mu margin'],[
        [b['case_id']]+[f"{b['geometry_errors'][k]['relative_l2']:.9g}" for k in ('gxx','gxy','dgxy','dygxx')]+[f"{b['spectrum']['min_gap']:.12g}",f"{b['spectrum']['min_mu_margin']:.12g}"] for b in m['blocks']])
    coefficient_table=table(['index','feature','selected coefficient','source coefficient (post-freeze)'],[
        [i,names[i],f"{selected['beta'][i]:.17g}",m['source_comparison']['source_beta'][i]] for i in range(12)])
    ridge=m['ridge'][m['selected_ridge_index']]
    report=f'''# Return - Q1_2B_T005, version 1.0

Status: **READY_FOR_REVIEW**. numerical_quality=true; validation_success=true;
source_support_matches=true. H7/H8 remain UNTOUCHED (zero numerical evaluations).
T001-T004 retain their scoped acceptance. T005 is not scientifically accepted.
State versions: 19 before -> 20 authorized -> 21 returned.
Ticket SHA-256: `{provenance['ticket_sha256']}`.
Plan SHA-256: `{m['plan_sha256']}`.
Selection-freeze SHA-256: `{m['selection_freeze_sha256']}`.
Reserved H7/H8 manifest SHA-256: `{m['reserved_manifest_sha256']}`.
Executed-source digest: `{digest}`; components in provenance.json.

## 1. What actually ran — MEASURED

One control probe and one shared science/test batch evaluated exactly H1-H6 on
N256: six batched eigensolves, 393,216 two-by-two samples, no shifted-q solves.
H1-H4 supplied 262,144 training rows; H5-H6 supplied 131,072 validation rows.
The fixed library had 12 columns. There was one full OLS, 11 fixed Ridge fits,
31 fixed LASSO problems and seven deduplicated nonempty-support OLS refits.
Eight tests and all {len(m['checks'])} evaluator checks passed; zero repairs,
old-suite reruns, dependency installations or additional cases occurred.

Science attempt {ex['attempt_id']} / {ex['command_id']} ran
{ex['start_utc']} through {ex['end_utc']} UTC. Call guards recorded all model,
analytic-geometry and feature-constructor case IDs. H7/H8 parameters were frozen
administratively before H1; neither case entered a solver, cache, feature,
diagnostic or fit. Previous exposed calibration/transfer cases were not reused.

## 2. Scientific result — SOURCE / DERIVED / MEASURED

**MEASURED:** among supports reached by the prescribed LASSO path, the minimum
validation-acceptable cardinality is three: Mx_m1, My_m1, Dx_0 (indices 0,3,7).
Its unpenalized training refit, in original feature units, is

    Y_hat = 1.0006995085712065 Mx_m1
            -1.000450142878902 My_m1
            -1.0014363221717797 Dx_0.

H5 relative L2 is 0.108976%, H6 is 0.079907%, each below the fixed 1% criterion.
Equal-Hamiltonian aggregate R is {selected['validation_aggregate']:.12g}.
The three-term support first appeared at path index {selected['first_path_index']},
lambda={selected['first_lambda']:.12g}. A four-term refit has slightly smaller
aggregate validation error, but the predeclared minimum-cardinality rule selects
the three-term result. No source comparison or coefficient snapping was used to
make that choice. Smaller reached supports failed validation and are retained.

**SOURCE:** the supplied manuscript's reduced static interband paramagnetic
kernel has first-q symmetric expression (Sx/gap)gxy-(Sy/gap)gxx-Dx(gxy), in units
e=hbar=a=1. This is the post-selection reference, not a label generator. It does
not include the omitted symmetric diamagnetic contribution or restore the full
derivative removed before Eq. (12); it is not a nonzero first-q Hall law.

**DERIVED:** the four component blocks with three fixed energy weights span the
prescribed 12-column candidate library for this experiment. The symmetry filter,
Hamiltonians and library are supplied experimental design, not learned discoveries.

**MEASURED interpretation:** the frozen support matches the source support and
its three original-unit coefficients differ by approximately 0.000700, 0.000450
and 0.001436. This supports feature identification within this fixed library,
six Hamiltonians and reached regularization path. It does not prove uniqueness
over all supports/bases, arbitrary tensor discovery or publication novelty.
H5/H6 were used for selection, so these are validation results, not final tests.

## 3. Evidence tables

All reached nonempty supports, deduplicated before validation comparison (R is
a fraction, not percent; both H5 and H6 must be <0.01):

{support_table}
Selected, baseline and post-freeze source comparisons:

{errors_table}
Full original-unit selected vector, with source comparison only after freeze:

{coefficient_table}
model_errors.csv and source_diagnostics.csv retain full-grid relative L2, MSE,
absolute RMS/max errors, label norms/RMS, signed complex mean and absolute
integrated residuals for every fitted model/case. The BZ measure is
dkx*dky/(2*pi)^2, so the integral is the arithmetic mean. No relative integrated
error is formed near zeros and no sign is clipped. These are not per-point
percentage bounds or independent-Hamiltonian claims for each momentum row.

Numerical geometric errors (relative L2) and measured spectral safety:

{geometry_table}
Each geometry ratio is below 0.0075. Analytical RMS<=1e-12 was predeclared as
near-zero; in that branch both absolute RMS and max error must be <=1e-10.
No near-zero branch was needed. All observed gaps exceed 0.5, mu=0 stays inside
the gap, and derived model-specific lower bounds were verified. Full band extrema,
absolute geometry errors, complex residuals and check denominators are saved.

## 4. Independent verification and selection protocol

The new Hamiltonian/current constructor explicitly implements dH/dkx,dH/dky,
d2H/dkx2,d2H/dkx dky. Numerical eigenvectors feed the unchanged accepted direct
Kubo derivative and spectral sums. The accepted projector-centered-difference
routine constructs gxx,gxy,Dx(gxy); Dy(gxx) uses its same periodic difference
operator. The normalized-d analytic diagnostic extends the accepted derivative
formula to mixed harmonics, independently of labels. All prior scientific code
remains byte-identical. Source coefficients are absent from the fitting module;
the source-mapping module was imported only after SELECTION_FREEZE.json was
written and hashed. The frozen record includes split/features/scales, all path
coefficients/supports, validation comparisons, baselines and the selected model.

The source expression was available in the supplied context. Thus “blind” here
means source information is excluded from algorithmic training/selection, not
that the implementer was unaware of the manuscript. Analytical geometry was
used for QA before selection, never as a fitted feature or label replacement.

The pooled scaled design has rank 12 and condition number
{m['identifiability']['scaled_condition_number']:.12g}, below 1e6. All 12 singular
values, column norms, RMS scales and matrices are in identifiability.json.
Maximum absolute Pearson column correlation is
{m['identifiability']['maximum_absolute_Pearson_correlation']:.12g}; the uncentered
RMS-Gram off-diagonal maximum is separately reported. Correlation is substantial,
so full rank is not a proof of robust identification under arbitrary changes.

Training-only RMS scaling has no centering, intercept, target scaling or sign
constraint. OLS/refits use lstsq(rcond=1e-12), with stationarity <=1e-10.
Ridge minimizes ||y-Zb||^2/(2M)+lambda*||b||^2/2, with training-only
lambda_ref=trace(Z^T Z/M)/12={m['ridge_lambda_ref']:.17g}. Its fixed relative
penalties are 1e-8 through 1e2. The lowest validation aggregate selected relative
lambda={ridge['relative_lambda']:.9g}; this remains a secondary baseline.

LASSO minimizes ||y-Zb||^2/(2M)+lambda*||b||_1. lambda_max=
{m['lambda_max']:.17g}, from training only. Exactly lambda_max*10^(-5r/30),
r=0,...,30 was evaluated. Deterministic cyclic coordinate descent on the Gram
matrix used warm starts and fixed-sign active-set acceleration, with objective
decrease required. This is one solver per prescribed penalty, not an adaptive
penalty extension. Exact nonzero supports were retained without coefficient
threshold pruning. Each solution passes global KKT normalized by
max(lambda_max,lambda,1e-30) at tolerance 1e-9. Maximum observed normalized KKT
residual is {max(r['kkt_normalized'] for r in m['lasso']):.9e}. All path records,
iterations, acceleration counts, objectives, coefficients and support/refit IDs
are supplied. There were {sum(r['active_set_solves'] for r in m['lasso'])}
small linear solves internal to LASSO acceleration; these are not extra OLS refits.

Selection uses only H5/H6 errors: minimum acceptable cardinality, then minimum
equal-Hamiltonian aggregate, then first occurrence at larger lambda for ties
within 1e-12. The unchanged source comparison occurred afterward. Largest
analytic-source relative L2 residual across H1-H6 is
{max(d['analytic']['relative_l2'] for d in m['source_diagnostics']):.9e}.

For each H1-H6, sufficient_statistics.json includes original-unit G=X^T X,
v=X^T Re(y), t=Re(y)^T Re(y), imaginary-label energy, row count, feature norms
and means. Training pooling/scales and scaled Gram/vector are also included.
For any supplied beta, RSS=t-2 beta^T v+beta^T G beta+||Im(y)||^2. These records
reconstruct every fitted Hamiltonian-level L2 objective without physics. Tests
verified this identity against direct full-grid errors and recomputed all LASSO
KKT/objectives plus baseline/refit stationarity. Near-perfect residuals from
Gram subtraction can suffer cancellation; scalar full-grid values are retained.
Statistics alone cannot reconstruct full-grid maximum errors, which are measured
records. Four fixed point witnesses per H1-H6 contain k, complex Y_K and all
12 numerical/analytical feature columns. Full-array hashes/shapes/dtypes document
transient arrays, but full arrays were not retained or copied into the packet.

## 5. Resource accounting

Task numerical/test/control time: {spent:.9f} s of 120 s, including
{float(probe['elapsed_seconds']):.9f} s control and {float(ex['elapsed_seconds']):.9f} s science/tests.
Retained project time: {total:.9f} s of 600 s. One initial batch, zero repairs.
One CPU worker, at most two numerical threads configured before imports.
The runner enforces 45 s science-command and remaining aggregate ceilings,
project locking, STARTED/terminal records, Windows Job Object containment and
duplicate-success refusal. The 1 s control timeout's measured overhead is charged.

Measured peak worker memory: {peak:,} bytes. The 2 GiB target is advisory, not
an enforced memory cap. AI usage/cost is unavailable. Numerical subprocess time
does not include editing, artifact packaging or AI interaction duration.

Baseline project size: {old['total_bytes']:,} bytes. T005 explicitly sets a
120 MiB whole-project target, 10 MiB incremental target and 6 MiB ZIP target.
All final sizes are verified after sealing; exact sizes and ZIP SHA are in the
adjacent Q1_2B_T005_return.validation.json sidecar. No old evidence was deleted.

## 6. Reproduction and changes

Actual completed commands, from the project root:

```powershell
{commands[0]}
{commands[1]}
```

Python {m['versions']['python']}, NumPy {m['versions']['numpy']}, {m['versions']['platform']}.
No other numerical dependency was required or installed. Reuse valid evidence;
do not rerun this completed batch. New task-specific model/geometry/fitter/post-
comparison/evaluator modules and tests, configuration, runner registration and
administrative preparation/packaging are supplied with snapshots and changes.diff.
The pre-existing project is untracked with no Git commits; exact hashes document
the executed code. All {len(unchanged)} immutable prior files were verified
unchanged. Original scientific modules and prior exposure records are preserved.

## 7. Failure analysis and integrity notes

No numerical or implementation failures, repairs, rejected Hamiltonians or
resource overruns occurred. One- and two-column reached supports failed the
validation rule; they were not omitted. The 31-penalty path reached seven distinct
nonempty supports. This is not an exhaustive search over all 4095 nonempty
12-column supports. The selected support should not be called globally unique.

The matching T004 archive hash was checked before scoped acceptance was added.
Plan and H7/H8 reserved-manifest hashes precede all science; selection hash
precedes source comparison. H1-H4 training and H5-H6 validation outcomes are now
exposed for subsequent development. H7/H8 remain untouched. Event logs and hashes
document local chronology, not activity outside this project.

## 8. State and one proposed next task — PROPOSED

State version 21 is READY_FOR_REVIEW; T005 awaits online scientific acceptance.
Retain the frozen selection, complete path/refit/baseline records, sufficient
statistics, witnesses, reserved manifest, code and ledger. Remaining authorized
task time is {120-spent:.9f} s and project time is {600-total:.9f} s; balances
do not authorize more work. Before/after state and append-only ledger are included,
with all starts reconciled.

Proposed next task only: after online review and a separately forwarded ticket,
evaluate this frozen selected model on reserved H7/H8 without refitting, to obtain
the untouched final-test evidence that T005 does not provide. This proposal was
not implemented or executed. No new model, neural work, q^2 study or literature
research has been started. Stop after this return.
'''
    (OUT/'report.md').write_text(report,encoding='utf-8')
    current=sizes();resource.update(pre_seal_project_bytes=sum(current.values()),pre_seal_incremental_bytes=sum(current.values())-old['total_bytes']);save(OUT/'resource_accounting.json',resource)
    files={p.relative_to(OUT).as_posix():dict(bytes=p.stat().st_size,sha256=sha(p)) for p in sorted(OUT.rglob('*')) if p.is_file()}
    save(OUT/'MANIFEST.json',dict(task_id='Q1_2B_T005',files=files,manifest_excludes_itself=True))
    with zipfile.ZipFile(ARCHIVE,'x',compression=zipfile.ZIP_DEFLATED,compresslevel=6) as z:
        for p in sorted(OUT.rglob('*')):
            if p.is_file():z.write(p,'Q1_2B_T005/'+p.relative_to(OUT).as_posix())
    assert ARCHIVE.stat().st_size<=cfg['limits']['archive_bytes']
    with zipfile.ZipFile(ARCHIVE) as z:
        assert z.testzip() is None
        for rel,meta in files.items():
            data=z.read('Q1_2B_T005/'+rel);assert len(data)==meta['bytes'] and hashlib.sha256(data).hexdigest()==meta['sha256'],rel
        assert z.read('Q1_2B_T005/state_after.json')==(ROOT/'workflow/state.json').read_bytes()
        assert z.read('Q1_2B_T005/budget_ledger_after.csv')==ledger.read_bytes()
    assert not list((ROOT/'workflow/work').rglob('runner.lock'))
    for p in unchanged:assert sha(ROOT/p)==old['files'][p]['sha256'],p
    validation=dict(task_id='Q1_2B_T005',status='READY_FOR_REVIEW',archive_sha256=sha(ARCHIVE),archive_bytes=ARCHIVE.stat().st_size,
        manifested_payloads=len(files),all_hashes_and_sizes_valid=True,crc_valid=True,live_state_ledger_match=True,
        old_ledger_prefix_preserved=True,unchanged_old_files=len(unchanged),runner_lock_absent=True,reserved_evaluations=0,
        reserved_manifest_sha256=sha(WORK/'reserved_test_manifest.json'),limits=cfg['limits'],**flags)
    sidecar=ARCHIVE.with_suffix('.validation.json');save(sidecar,validation)
    for _ in range(3):
        current=sizes();validation.update(final_project_bytes=sum(current.values()),incremental_task_bytes=sum(current.values())-old['total_bytes']);save(sidecar,validation)
    assert sum(sizes().values())==validation['final_project_bytes']
    assert validation['final_project_bytes']<=cfg['limits']['project_bytes'] and validation['incremental_task_bytes']<=cfg['limits']['incremental_bytes']
    print(json.dumps(validation,indent=2))


if __name__=='__main__':main()
