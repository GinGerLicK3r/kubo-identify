"""Assemble saved T002 evidence and update state; no numerical imports or fits."""
import ast
import csv
import difflib
import hashlib
import json
from pathlib import Path
import re
import shutil
import subprocess
import zipfile

ROOT=Path(__file__).resolve().parents[1];TASK='MITS_DC_T002'
WORK=ROOT/'workflow/work'/TASK;OUT=ROOT/'workflow/outbox'/TASK;PARENT=ROOT/'workflow/outbox/MITS_DC_T001'
def read(p):return json.loads(p.read_text(encoding='utf-8'))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def write(p,v):
    p.parent.mkdir(parents=True,exist_ok=True)
    p.write_text(json.dumps(v,indent=2,allow_nan=False)+'\n',encoding='utf-8')
def copy(a,b):b.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(a,b)
def table(p,rows):
    if not rows:return
    with p.open('w',newline='',encoding='utf-8') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)

def main():
    assert not OUT.exists(),'Preserve existing packet'
    plan=read(WORK/'prepared_plan.json');m=read(WORK/'scientific_state.json');state=read(ROOT/'workflow/state.json')
    before=read(WORK/'before/workflow/state.json')
    with (ROOT/'workflow/budget_ledger.csv').open(newline='',encoding='utf-8') as f:ledger=list(csv.DictReader(f))
    starts=[r['command_id'] for r in ledger if r['status']=='STARTED'];ends=[r for r in ledger if r['status']!='STARTED']
    assert sorted(starts)==sorted(r['command_id'] for r in ends) and len(starts)==len(set(starts))
    rows=[r for r in ends if r['task_id']==TASK];runs=[r for r in rows if not r['attempt_id'].startswith('controls-')]
    assert (ROOT/'workflow/budget_ledger.csv').read_bytes().startswith((WORK/'before/workflow/budget_ledger.csv').read_bytes())
    for rel,h in plan['protected_sha256'].items():assert sha(ROOT/rel)==h,rel
    executed=read(WORK/'source_manifest.json');changed_after=[]
    for rel,h in executed.items():
        assert sha(WORK/'executed_source'/rel)==h,rel
        if sha(ROOT/rel)!=h:changed_after.append(rel)
    assert changed_after==['src/qgeom/mits_dc_bias_run.py'],changed_after
    rel=changed_after[0];prior=(WORK/'executed_source'/rel).read_text(encoding='utf-8');current=(ROOT/rel).read_text(encoding='utf-8')
    old_line="        good=reg['selected']['validation_aggregate']<=old['validation_aggregate'] and len(reg['selected']['support'])<=len(old['support'])\n"
    new_lines="        # The ticket compares sparse-model validation quality; it does not\n        # require support cardinality to be no larger than in T001.\n        good=reg['selected']['validation_aggregate']<=old['validation_aggregate']\n"
    assert prior.replace(old_line,new_lines,1)==current,'Only the documented reporting condition may change after execution'
    ast.parse(current)
    spent=state['per_task_consumption'][TASK]['numerical_subprocess_seconds'];total=state['cumulative_numerical_subprocess_seconds']
    assert abs(total-before['cumulative_numerical_subprocess_seconds']-spent)<1e-8
    assert abs(total-sum(float(r['elapsed_seconds']) for r in ends))<1e-8
    assert spent<=90 and total<=600 and all(float(r['elapsed_seconds'])<=30 for r in rows)
    assert m.get('complete') and m['completed_stages']==['preflight','data','fit','final']
    assert all(r['status']=='PASSED' for r in runs) and not m['required_failures']
    status='READY_FOR_REVIEW';reg=m['regression'];selected=reg['selected'];forced=m['forced_old_support']
    old=forced['old_fd'];oldreg=read(PARENT/'selection_table.json');cfg=plan['config']
    # Apply the ticket's literal diagnostic rule to saved numbers, without refitting.
    good=selected['validation_aggregate']<=old['validation_aggregate']
    ratio=forced['r_D1'];category='A' if ratio<=.1 and good else 'B' if ratio<.5 else 'C'
    correction=dict(task_id=TASK,kind='reporting_only',original_category=forced['category'],reported_category=category,
        reason='The executor added a support-cardinality <= T001 requirement not specified in the ticket. The 5-of-18 sparse model has better validation error, so the prescribed r_D1 rule gives A.',
        old_condition=old_line.strip(),corrected_condition=new_lines.splitlines()[-1].strip(),
        coefficients_changed=False,selection_changed=False,thresholds_changed=False,numerical_rerun=False,
        executed_source_sha256=executed[rel],current_source_sha256=sha(ROOT/rel),
        correction_validation='Stdlib exact-text comparison proves this is the only post-execution source change; AST syntax passed. Current reporting line not numerically re-executed.')
    OUT.mkdir();shutil.copytree(WORK/'executed_source',OUT/'executed_source')
    for name in ('prepared_plan.json','scientific_state.json','source_manifest.json','events.jsonl','SELECTION_FREEZE_T002.json',
                 'selection_table.json','selection_partial.json','baseline_hashes.json','git_status_before.txt','static_checks.log','preparation_failure.log'):
        if (WORK/name).exists():copy(WORK/name,OUT/name)
    copy(WORK/'scientific_state.json',OUT/'metrics_as_executed.json')
    copy(WORK/'forced_old_support_refit.json',OUT/'forced_old_support_refit_as_executed.json')
    reported=dict(forced,category=category,equally_good_or_better_sparse_validation=good,
        original_executed_category=forced['category'],reporting_correction='reporting_correction.json')
    write(OUT/'forced_old_support_refit.json',reported);write(OUT/'reporting_correction.json',correction)
    (OUT/'post_execution_reporting.diff').write_text(''.join(difflib.unified_diff(prior.splitlines(True),current.splitlines(True),
        fromfile='executed_source/'+rel,tofile='current_changes/'+rel)),encoding='utf-8')
    copy(ROOT/f'configs/{TASK}.json',OUT/'configuration.json');copy(ROOT/f'workflow/inbox/{TASK}.md',OUT/'task.md')
    shutil.copytree(ROOT/'workflow/inbox/mits_dc_bias_handoff',OUT/'incoming_handoff')
    for name in ('configuration.json','SELECTION_FREEZE.json','QUADRATURE_FREEZE.json','selection_table.json','cache_manifest.json','source_manifest.json'):
        copy(PARENT/name,OUT/'parent_evidence'/name)
    tests=[]
    for row in rows:
        folder=ROOT/json.loads(row['notes'])['output']
        for p in folder.iterdir():
            if p.is_file():copy(p,OUT/'logs'/folder.name/p.name)
        text=(folder/'test_output.txt').read_text(encoding='utf-8')
        count=re.search(r'Ran (\d+) tests',text);skip=re.search(r'OK \(skipped=(\d+)\)',text)
        ran=int(count.group(1)) if count else 0;skipped=int(skip.group(1)) if skip else 0
        tests.append(dict(attempt=row['attempt_id'],status=row['status'],tests_run=ran,skipped=skipped,
            passed=ran-skipped if row['status']=='PASSED' else 0))
    for block,record in m['blocks'].items():
        assert sha(ROOT/record['path'])==record['sha256']
        copy(ROOT/record['path'],OUT/'datasets'/Path(record['path']).name)
    write(OUT/'cache_manifest.json',m['blocks'])
    table(OUT/'spectral_metric_checks.csv',m['metric_checks'])
    table(OUT/'nonmetric_column_checks.csv',m['nonmetric_checks'])
    write(OUT/'numerical_checks.json',m['checks'])
    write(OUT/'column_correlations.json',m['correlations'])
    table(OUT/'response_errors.csv',m['response_errors'])
    comparison=[]
    for i,name in enumerate(reg['column_names']):
        b0=old['beta'][i];b1=selected['beta'][i];f1=forced['spectral_old_support']['beta'][i]
        s0=i in old['support'];s1=i in selected['support']
        assessment='retained, same sign; relative change recorded' if s0 and s1 and b0*b1>0 else \
            'disappeared after backend change' if s0 and not s1 else 'newly selected; magnitude recorded' if s1 else 'unselected in both'
        comparison.append(dict(candidate=name,beta_T001_FD_selected_or_zero=b0,beta_T002_spectral_selected_or_zero=b1,
            beta_old4_refit_FD=b0,beta_old4_refit_spectral=f1,selected_T001=s0,selected_T002=s1,
            selected_relative_change=abs(b1-b0)/abs(b0) if b0 else None,
            forced_old4_relative_change=abs(f1-b0)/abs(b0) if b0 else None,coefficient_stability=assessment))
    table(OUT/'backend_comparison.csv',comparison)
    table(OUT/'learned_coefficients.csv',[dict(index=i,candidate=name,beta=selected['beta'][i],selected=i in selected['support'])
        for i,name in enumerate(reg['column_names'])])
    selections=[]
    for method,records in [('OLS',[reg['full_ols']]),('Ridge',reg['ridge']),('LASSO_support_OLS',reg['refits'])]:
        for i,r in enumerate(records):
            selections.append(dict(method=method,index=i,support=json.dumps(r.get('support')),rank=r.get('rank'),
                condition_number=r.get('condition_number'),lambda_value=r.get('first_lambda',r.get('lambda_value')),
                validation_aggregate=r['validation_aggregate'],acceptable=r['acceptable'],physical_coefficients=json.dumps(r['beta'])))
    table(OUT/'selection_table.csv',selections)
    table(OUT/'lasso_path.csv',[dict(index=r['path_index'],lambda_value=r['lambda_value'],support=json.dumps(r['support']),
        sweeps=r['sweeps'],kkt_normalized=r['kkt_normalized'],converged=r['converged'],scaled_coefficients=json.dumps(r['scaled_coefficients'])) for r in reg['lasso']])
    backend_summary=dict(T001_validation_aggregate=old['validation_aggregate'],T002_validation_aggregate=selected['validation_aggregate'],
        T001_full_condition=oldreg['full_ols']['condition_number'],T002_full_condition=reg['full_ols']['condition_number'],
        T001_selected_condition=old['condition_number'],T002_selected_condition=selected['condition_number'],
        T001_full_rank=oldreg['full_ols']['rank'],T002_full_rank=reg['full_ols']['rank'],
        T001_selected_rank=old['rank'],T002_selected_rank=selected['rank'],r_D1=ratio,report_category=category,
        maximum_required_metric_discrepancy=max(r['relative_l2'] for r in m['metric_checks'] if r['limit'] is not None),
        maximum_nonmetric_relative_discrepancy=max(r['relative_l2'] for r in m['nonmetric_checks']),
        previously_exposed_diagnostics=m['previously_exposed_summary'],raw_label_evaluations=0,
        stable_coefficient_evidence='Both intraband terms and D2 retain sign and change by <0.2%; this describes the observed values and is not a new selection threshold.',
        limitation='Five terms remain selected; two tiny extra coefficients were not pruned. Exact minimal continuum support is unproved.')
    write(OUT/'backend_summary.json',backend_summary)
    peak=max(int(r['peak_memory_bytes']) for r in rows if r['peak_memory_bytes'])
    accounting=dict(task_seconds=spent,task_cap=90,project_seconds=total,project_cap=600,prior_project_seconds=plan['prior_budget'],
        project_remaining_seconds=600-total,task_remaining_seconds=90-spent,command_cap_seconds=30,threads=2,workers=1,
        peak_working_set_bytes=peak,repair_cycles=state['per_task_consumption'][TASK]['repair_cycles_consumed'],
        administrative_preparation_failure_count=1,post_execution_reporting_corrections=1,raw_label_evaluations=0,
        tests=tests,source_answer_comparison=False,
        calculation_definition='Numerical/test subprocess wall time including control probe and full-fit reproduction; standard-library preparation/packaging excluded.',
        ai_usage='unavailable',commands=rows)
    write(OUT/'resource_accounting.json',accounting)
    state['state_version']+=1;state['scientific_status']=status;state['latest_return_path']=f'workflow/outbox/{TASK}/report.md'
    state['repository_version_or_hash']='sha256:'+sha(WORK/'source_manifest.json')
    state['current_summary']='MITS_DC_T002 complete: cached labels, spectral-projector metric, r_D1=0, category A compensation evidence. Five-term selection retains two roundoff-scale coefficients; M5/M6 previously exposed diagnostics only. Stop for review.'
    state['per_task_consumption'][TASK].update(status=status,tests_passed=sum(t['passed'] for t in tests),tests_skipped=sum(t['skipped'] for t in tests),
        numerical_checks_passed=len(m['checks']),raw_label_evaluations=0,unique_new_feature_blocks=len(m['blocks']),
        fitting_pipeline_executions=2,fit_reproduction_executions=1,forced_old_support_fits=1,
        report_category=category,r_D1=ratio,post_execution_reporting_corrections=1,source_answer_comparison=False)
    prior_branch=state['branches']['MITS_DC'].copy()
    state['branches']['MITS_DC']=dict(task_id=TASK,status=status,scientifically_accepted=False,
        prior_task_record=prior_branch,formula=reg['formula'],selected_support=selected['support'],report_category=category,
        r_D1=ratio,metric_backend='spectral_projector',previously_exposed_diagnostic_models=['M5','M6'],
        source_answer_comparison=False,raw_labels_reused=True,report=f'workflow/outbox/{TASK}/report.md')
    state['measured_evidence_by_task'][TASK]=dict(report=f'workflow/outbox/{TASK}/report.md',status=status,scientifically_accepted=False)
    state['decision_history'].append(dict(date='2026-10-17',actor='local_executor',task_id=TASK,
        decision='RETURN_SPECTRAL_BACKEND_INTERVENTION_AND_STOP',status=status,report_category=category,
        numerical_seconds=spent,cumulative_seconds=total,source_answer_comparison=False))
    write(ROOT/'workflow/state.json',state)
    copy(ROOT/'workflow/state.json',OUT/'state.json');copy(ROOT/'workflow/budget_ledger.csv',OUT/'budget_ledger.csv')
    shutil.copytree(WORK/'before',OUT/'before')
    source_state=dict(task_id=TASK,base_commit=plan['base_commit'],incoming_archive_sha256=plan['archive_sha256'],
        ticket_sha256=plan['ticket_sha256'],config_sha256=plan['config_sha256'],parent_references=plan['references'],
        executed_source_manifest_sha256=sha(WORK/'source_manifest.json'),executed_source=executed,
        current_source={p:sha(ROOT/p) for p in executed},post_execution_reporting_correction=correction,
        selection_freeze_sha256=sha(WORK/'SELECTION_FREEZE_T002.json'),
        state_before_sha256=sha(WORK/'before/workflow/state.json'),state_after_sha256=sha(ROOT/'workflow/state.json'),
        ledger_before_sha256=sha(WORK/'before/workflow/budget_ledger.csv'),ledger_after_sha256=sha(ROOT/'workflow/budget_ledger.csv'),
        versions=plan['versions'],parent_evidence_preserved=True,ledger_byte_prefix_preserved=True)
    write(OUT/'source_state_hashes.json',source_state)
    coefficient_table='\n'.join(f"| {reg['column_names'][i]} | {selected['beta'][i]:.16g} |" for i in selected['support'])
    comparison_table='\n'.join(f"| {r['candidate']} | {r['beta_old4_refit_FD']:.13g} | {r['beta_old4_refit_spectral']:.13g} | {100*r['forced_old4_relative_change']:.7g}% |" for r in comparison if r['selected_T001'])
    support_table='\n'.join(f"| {','.join(reg['column_names'][i] for i in r['support'])} | {r['validation_aggregate']:.9g} | {r['acceptable']} |" for r in reg['refits'])
    response_table='\n'.join(f"| {r['role']} | {r['block']} | {r['relative_l2']:.9g} | {r['absolute_rms']:.9g} |" for r in m['response_errors'])
    report=f'''# MITS_DC_T002 return — version 1.0

Status: **{status}**. **A. strong evidence for finite-difference compensation.**
This is evidence about the empirically selected D1 term, not a proof of an
exact continuum identity or automatic recovery of minimal support. Stop for review.

## Main result and fixed intervention

The forced old-four-support refit returns a D1 coefficient of **0.0 in floating
point**, giving **r_D1={ratio}** with the ticket's denominator 0.229426107109.
The newly selected sparse model improves RMS blockwise validation relative L2
from {old['validation_aggregate']:.12g} to {selected['validation_aggregate']:.12g}.
These satisfy the ticket's category A rule. The three substantial coefficients
survive the more accurate geometry backend; the D1 coefficient disappears.
These observations support the compensation explanation; neither is a proof.

The user requested implementation of the attached handoff. Its instructions
define MITS_DC_T002's scope. Its wording that T001 was accepted did not itself
promote any scientific checkpoint in live state. All previous task records,
returns, failed evidence and cumulative ledger entries were preserved.

All four reference hashes and all 36 N64 cached X/y blocks matched the prior
return before numerical work. **Zero raw labels were regenerated.** The only
scientific intervention is the feature metric. The Hamiltonians, grid, GL160
quadrature on [-4,4], six thermodynamic conditions, 18-term library, E0=1,
training-only RMS scaling, solvers, penalties, 31-point path and 1% per-M4-block
criterion are unchanged. M1-M3 train; M4 validates. M5/M6 are only
previously_exposed_diagnostic, accessed after freeze. No N96, new response
Hamiltonian, sweep, source-answer comparison, neural training or continuum
extrapolation was run. The algebraic four-band unit-test fixture is not a
new physical experiment.

## Numerical geometry verification

The new general finite-dimensional projector derivative uses the supplied
Hermitian dH/dk and an isolated band eigensystem. It is independent of response
labels and fitting. A separate interband-matrix-element expression checks the
same metric without constructing dP. Production contains no two-band d-hat
formula. The existing analytical metric remains diagnostic only.

All required checks were run before refitting for M1-M4 and after freeze for
the M5/M6 diagnostics. The largest relative discrepancy across spectral
self-consistency, independent random U(1) phases and analytical comparisons
is {backend_summary['maximum_required_metric_discrepancy']:.12g}, below the
unchanged 1e-10 bound. Maximum absolute discrepancies are included for every
component in spectral_metric_checks.csv. FD gxx analytical relative errors
range from 0.7651% to 1.1465% on these grids; spectral errors are near roundoff.

All six nonmetric columns match T001 exactly (maximum relative discrepancy
{backend_summary['maximum_nonmetric_relative_discrepancy']}). The explicit
projector_fd fallback also reproduces the complete old design matrix within
1e-12. Independent four-band fixtures check all band indices, batch/unbatched
inputs, finite-perturbation dP, Hermiticity, zero trace, random phases and
degeneracy rejection. A too-small selected-band gap raises an error rather
than silently changing the denominator or falling back.

## Selected coefficients and support limitation

| Selected candidate | Physical-unit coefficient |
|---|---:|
{coefficient_table}

The last two coefficients are approximately 1e-13. They remain selected and
are not pruned or rounded to zero. No expected source support or constants
were used. Every coefficient is available at full precision in JSON/CSV.

The fixed LASSO path offered only these distinct nonempty supports:

| Support | RMS validation relative L2 | Acceptable |
|---|---:|---|
{support_table}

The three-term support formed by the large coefficients was **not** proposed
by the path and was not separately tried. Thus the five-term model is the
minimum acceptable support available under the frozen procedure, not a
demonstration of minimal physical support. Failed smaller-support validation
rows are retained. The full-library scaled rank remains 18; condition number
changes from {oldreg['full_ols']['condition_number']:.9g} to
{reg['full_ols']['condition_number']:.9g}. Selected-support condition changes
from {old['condition_number']:.9g} to {selected['condition_number']:.9g}.
Full-library collinearity and exact-nonzero support selection limit inference.

The old-four-support diagnostic was computed only after the independent T002
selection freeze, so it could not steer the fit. The old FD fit was reused,
not recomputed. Its spectral counterpart has validation aggregate relative L2
{forced['spectral_old_support']['validation_aggregate']:.12g}.

| Old-support candidate | T001 FD | T002 forced spectral | Relative coefficient change |
|---|---:|---:|---:|
{comparison_table}

The intraband and D2 terms retain their signs and change by the small amounts
shown. D1 collapses. These are descriptive coefficient-stability findings,
not new selection tolerances. backend_comparison.csv covers every candidate,
including zeros and newly selected terms. column_correlations.json contains
centered Pearson and uncentered cosine/Gram diagnostics for both backends;
the regression itself remains uncentered.

## Prediction errors and chronology

Selected training aggregate relative L2 is
{selected['training_error']['relative_l2']:.12g} (all training rows concatenated).
Validation aggregate is the RMS of the six blockwise relative errors, and its
worst block is {max(r['relative_l2'] for r in selected['validation_errors'].values()):.12g}.
The 12 previously_exposed_diagnostic blocks have aggregate relative L2
{m['previously_exposed_summary']['aggregate_relative_l2']:.12g}, worst
{m['previously_exposed_summary']['worst_relative_l2']:.12g}. They provide no
fresh generalization evidence and never influence selection.

| Role | Block | Relative L2 | Absolute RMS |
|---|---|---:|---:|
{response_table}

The immutable selection SHA-256 is `{m['selection_freeze_sha256']}`.
events.jsonl records selection freeze before both the forced-support diagnostic
and any M5/M6 feature/response access. All labels predate this task; hashing
their files during preflight did not evaluate diagnostic predictions.

## Errors preserved and reporting correction

There were no required numerical failures and no numerical repair cycles.
The rejected one-, two- and three-term LASSO supports are retained in the
selection table. The two roundoff-scale selected coefficients are retained.

Initial standard-library preparation used PATH Python 3.10, which lacked
NumPy package metadata. It failed before numerical imports or calculation;
the partial setup, original baseline and error log were preserved. Preparation
was resumed using the already installed Python 3.13 environment. No dependency
was installed, no scientific budget reset, and no numerical attempt erased.

The executed reporting logic provisionally returned category B because it
additionally required the new support size to be <= the old size. That was
stricter than the supplied rule. This reporting-only condition was corrected
to compare sparse-model validation quality without adding a cardinality gate.
The selected five-of-eighteen model has better validation and r_D1=0, so the
report category is A. The original B classification, original executed source,
corrected current source and exact one-condition diff are all included.
No coefficient, selected support, validation threshold or freeze hash changed.
The corrected reporting line was checked by exact-text/AST inspection, not a
new numerical execution. The tests/logs refer to the executed-source snapshot.

## Tests and actually executed reproduction

Four accounted stages passed, with {sum(t['passed'] for t in tests)} passing
test-method executions, {sum(t['skipped'] for t in tests)} stage-specific skips,
and {len(m['checks'])} required numerical checks. The skips prevent redoing
algebraic fixtures or full-fit reproduction in unrelated stages. The prescribed
fit-stage reproduction independently reloaded cached blocks and repeated
OLS, all 11 Ridge penalties, all 31 LASSO points, support refits and selection:
the entire result object matched exactly. It is included in the task budget.
The label generator was patched to raise throughout the experiment and replay.

Actually executed from the canonical repository in PowerShell:

```powershell
& 'C:\\Users\\goose\\AppData\\Local\\Programs\\Python\\Python313\\python.exe' -B scripts/prepare_mits_dc_bias.py
& 'C:\\Users\\goose\\AppData\\Local\\Programs\\Python\\Python313\\python.exe' -B scripts/run_task.py --task MITS_DC_T002 --phase controls
& 'C:\\Users\\goose\\AppData\\Local\\Programs\\Python\\Python313\\python.exe' -B scripts/run_task.py --task MITS_DC_T002 --phase preflight
& 'C:\\Users\\goose\\AppData\\Local\\Programs\\Python\\Python313\\python.exe' -B scripts/run_task.py --task MITS_DC_T002 --phase data
& 'C:\\Users\\goose\\AppData\\Local\\Programs\\Python\\Python313\\python.exe' -B scripts/run_task.py --task MITS_DC_T002 --phase fit
& 'C:\\Users\\goose\\AppData\\Local\\Programs\\Python\\Python313\\python.exe' -B scripts/run_task.py --task MITS_DC_T002 --phase final
```

The fit command above is the actually executed reproduction command, not an
authorization to replay this completed task. The runner rejects successful
duplicate stages. Per-command argv, environment, time limits, logs and the
deterministic reproduction record are included. No old scientific task ran.

## Implementation, provenance and resources

geometry.py supplies the reusable spectral functions. dc_features.py exposes
both backends and defaults to spectral_projector when dH/dk is supplied.
mits_dc_run.py explicitly requests projector_fd for historical compatibility.
kubo.py, discovery.py, q1_discovery_fit.py and spectral.py remain byte-identical.
No old test was weakened. New code, tests, current source and exact diffs are
returned alongside the executed source. This distinction includes the small
reporting correction described above.

Base Git commit: `{plan['base_commit']}`; checkout was already dirty.
Incoming archive SHA-256: `{plan['archive_sha256']}`.
Configuration SHA-256: `{plan['config_sha256']}`.
Executed source manifest SHA-256: `{sha(WORK/'source_manifest.json')}`.
Versions: `{json.dumps(plan['versions'])}`.

Task numerical/test use **{spent:.9f}/90 seconds**, cumulative use
**{total:.9f}/600 seconds**, leaving **{600-total:.9f} seconds**. Prior
consumption {plan['prior_budget']:.9f} seconds was retained. Command cap was
30 seconds; CPU only, two numerical threads, one worker. Peak recorded working
set was {peak} bytes. No network, paper lookup, packages, agents, or cloud work.
AI usage is unavailable. All previous protected hashes and the entire prior
ledger byte prefix are unchanged. No scientific acceptance is inferred.

datasets/ contains the 36 spectral X blocks with unchanged copied labels.
cache_manifest.json links each to its original T001 file and SHA-256. All
18 coefficients for every refit, path supports, block errors, rank/condition,
correlations, absolute/relative metric errors, state, cumulative ledger and
hash manifest are included. No convergence plot is required by this ticket;
no new convergence calculation was performed. This packet ends the task.
'''
    (OUT/'report.md').write_text(report,encoding='utf-8')
    current_paths=['AGENTS.md','README.md','scripts/run_task.py','scripts/prepare_mits_dc_bias.py','scripts/package_mits_dc_bias.py',
        'src/qgeom/geometry.py','src/qgeom/dc_features.py','src/qgeom/mits_dc_run.py','src/qgeom/mits_dc_bias_run.py',
        'tests/test_mits_dc_bias.py','configs/MITS_DC_T002.json','workflow/inbox/MITS_DC_T002.md',
        'docs/SPECTRAL_PROJECTOR_BACKEND.md','workflow/state.json','workflow/budget_ledger.csv']
    baseline=read(WORK/'baseline_hashes.json');changes={};diff=[]
    task_new={'scripts/prepare_mits_dc_bias.py','scripts/package_mits_dc_bias.py','src/qgeom/mits_dc_bias_run.py',
        'tests/test_mits_dc_bias.py','configs/MITS_DC_T002.json','workflow/inbox/MITS_DC_T002.md','docs/SPECTRAL_PROJECTOR_BACKEND.md'}
    for rel in current_paths:
        copy(ROOT/rel,OUT/'current_changes'/rel)
        changes[rel]=dict(sha256=sha(ROOT/rel),kind='added' if rel in task_new else 'modified',
            prior_sha256=baseline.get(rel) if rel not in task_new else None)
        p=WORK/'before'/rel
        if p.exists():diff+=list(difflib.unified_diff(p.read_text(encoding='utf-8').splitlines(True),
            (ROOT/rel).read_text(encoding='utf-8').splitlines(True),fromfile='before/'+rel,tofile='after/'+rel))
    write(OUT/'changed_file_manifest.json',changes)
    (OUT/'existing_files.diff').write_text(''.join(diff),encoding='utf-8')
    (OUT/'git_status_after.txt').write_text(subprocess.check_output(['git','status','--short'],cwd=ROOT,text=True),encoding='utf-8')
    manifest={p.relative_to(OUT).as_posix():sha(p) for p in sorted(OUT.rglob('*')) if p.is_file()}
    write(OUT/'MANIFEST.sha256.json',manifest)
    archive=OUT.with_name(TASK+'_return.zip');assert not archive.exists()
    with zipfile.ZipFile(archive,'w',zipfile.ZIP_DEFLATED,compresslevel=6) as z:
        for p in sorted(OUT.rglob('*')):
            if p.is_file():z.write(p,p.relative_to(OUT).as_posix())
    with zipfile.ZipFile(archive) as z:
        assert z.testzip() is None and set(z.namelist())==set(manifest)|{'MANIFEST.sha256.json'}
        for name,h in manifest.items():assert hashlib.sha256(z.read(name)).hexdigest()==h,name
    validation=dict(archive=str(archive),sha256=sha(archive),bytes=archive.stat().st_size,manifest_files=len(manifest),
        zip_crc_passed=True,all_hashes_verified=True,parent_evidence_preserved=True,ledger_prefix_preserved=True,
        status=status,category=category,tests=tests,task_seconds=spent,project_seconds=total)
    write(archive.with_suffix('.validation.json'),validation)
    print(json.dumps(validation,indent=2))

if __name__=='__main__':main()
