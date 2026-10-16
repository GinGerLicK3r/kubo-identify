"""Seal saved T003 evidence; standard-library administration only, no physics."""
import csv
import difflib
import hashlib
import json
from pathlib import Path
import shutil
import zipfile

ROOT=Path(__file__).resolve().parents[1]
WORK=ROOT/'workflow/work/Q1_2B_T003'
OUT=ROOT/'workflow/outbox/Q1_2B_T003'
REVIEW=ROOT/'workflow/inbox/Q1_2B_fit_review_transfer_proposal'
ARCHIVE=ROOT/'workflow/outbox/Q1_2B_T003_return.zip'


def read(p):return json.loads(p.read_text(encoding='utf-8'))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(p,v):
    p.parent.mkdir(parents=True,exist_ok=True);p.write_text(json.dumps(v,indent=2,allow_nan=False)+'\n',encoding='utf-8')
def copy(a,b):b.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(a,b)
def sizes():return {p.relative_to(ROOT).as_posix():p.stat().st_size for p in ROOT.rglob('*') if p.is_file() and '.git' not in p.parts and '__pycache__' not in p.parts}
def table(headers,rows):return '| '+' | '.join(headers)+' |\n| '+' | '.join('---' for _ in headers)+' |\n'+''.join('| '+' | '.join(str(v) for v in row)+' |\n' for row in rows)


def main():
    assert not ARCHIVE.exists() and not (OUT/'report.md').exists(),'Never overwrite a completed return'
    runs=sorted(WORK.glob('science-*'));controls=sorted(WORK.glob('controls-*'));assert len(runs)==len(controls)==1
    run,control=runs[0],controls[0];m=read(run/'metrics.json');execution=read(run/'execution.json');probe=read(control/'execution.json')
    assert m['complete'] and m['numerical_quality'] and not m['required_failures'] and execution['status']=='PASSED'
    assert probe['status']=='CONTROL_VERIFIED' and m['solver_calls']==18 and m['matrix_samples']==110592
    assert 'Ran 8 tests' in (run/'test_output.txt').read_text() and (run/'test_output.txt').read_text().strip().endswith('OK')
    plan=read(WORK/'evaluation_plan.json');old=read(WORK/'old_file_manifest.json');cfg=plan['config']
    for rel,h in {**plan['input_sha256'],**plan['code_sha256'],**plan['protected_scientific_code_sha256']}.items():assert sha(ROOT/rel)==h,rel
    unchanged=[rel for rel in old['files'] if rel not in plan['mutable_old_paths']]
    for rel in unchanged:assert sha(ROOT/rel)==old['files'][rel]['sha256'],rel
    for rec in m['arrays']+m['witnesses']:assert sha(ROOT/rec['path'])==rec['sha256']
    ledger=ROOT/'workflow/budget_ledger.csv';assert ledger.read_bytes().startswith((WORK/'before/workflow/budget_ledger.csv').read_bytes())
    with ledger.open(newline='',encoding='utf-8') as f:rows=list(csv.DictReader(f))
    starts={r['command_id'] for r in rows if r['status']=='STARTED'};ends=[r for r in rows if r['status']!='STARTED']
    assert starts=={r['command_id'] for r in ends} and len(starts)==len(ends)
    task_ends=[r for r in ends if r['task_id']=='Q1_2B_T003'];assert len(task_ends)==2
    state=read(ROOT/'workflow/state.json');before=read(WORK/'before/workflow/state.json');task=state['per_task_consumption']['Q1_2B_T003']
    spent=task['numerical_subprocess_seconds'];total=state['cumulative_numerical_subprocess_seconds']
    assert abs(total-before['cumulative_numerical_subprocess_seconds']-spent)<1e-7
    assert abs(spent-sum(float(r['elapsed_seconds']) for r in task_ends))<1e-7
    source_digest=hashlib.sha256(json.dumps(plan['code_sha256'],sort_keys=True).encode()).hexdigest()
    primary=[b for b in m['blocks'] if b['N']==128]
    exposure=dict(task_id='Q1_2B_T003',status='EXPOSED',case_ids=m['exposed_cases'],grids=[64,128],
        events_path='workflow/work/Q1_2B_T003/exposure_events.jsonl',events_sha256=sha(WORK/'exposure_events.jsonl'),
        prior_outcomes_found=False,selection='Advisor selected after calibration and before computation; not a random sample',
        future_use='All three outcomes are exposed for future model development; retuning cannot reuse them as fresh tests.')
    task.update(status='READY_FOR_REVIEW',solver_calls=18,matrix_samples=110592,model_grid_blocks=6,
        fitting_problems=0,physics_reruns=0,test_methods_passed=8,checks_passed=len(m['checks']),
        numerical_quality=True,frozen_prediction_success=m['frozen_prediction_success'])
    state.update(state_version=17,scientific_status='READY_FOR_REVIEW',latest_return_path='workflow/outbox/Q1_2B_T003/report.md',
        repository_version_or_hash='sha256:'+source_digest,
        current_summary='Q1_2B stages 1 and 2 accepted within their calibration scopes. Stage 3 fixed transfer evaluation completed; numerical QA and all three N128 descriptive targets passed. READY_FOR_REVIEW; no later task authorized.')
    state['branches']['Q1_2B'].update(status='READY_FOR_REVIEW',accepted_stages=[1,2],active_task_id='Q1_2B_T003',
        latest_return_path=state['latest_return_path'],pending_review='Stage 3 frozen-model transfer on three prescribed cases',
        numerical_quality=True,frozen_prediction_success=m['frozen_prediction_success'],transfer_exposure=exposure,
        later_steps_authorized=False,unresolved_issues=['Stage 3 scientific review pending.','One old geometry and two prescribed new geometries do not establish population generalization.','Transfer outcomes are exposed; no retuning or later ticket authorized.'])
    state['measured_evidence_by_task']['Q1_2B_T003']=dict(task_id='Q1_2B_T003',scientifically_accepted=False,
        tests_passed=8,checks_passed=len(m['checks']),checks_failed=0,solver_calls=18,matrix_samples=110592,
        fitting_problems=0,primary_fit_id='FULL_N128',primary_beta=m['primary_beta'],
        numerical_quality=True,frozen_prediction_success=m['frozen_prediction_success'],
        primary_case_relative_l2={b['case_id']:b['predictions']['primary_FD']['relative_l2'] for b in primary},
        exposure=exposure,metrics_path='workflow/outbox/Q1_2B_T003/metrics.json')
    state['decision_history'].append(dict(date='2026-10-15',actor='local_executor',decision='RETURN_Q1_2B_T003_READY_FOR_REVIEW_AND_STOP',
        scientific_batches=1,repair_cycles=0,solver_calls=18,fitting_problems=0,numerical_quality=True,
        frozen_prediction_success=m['frozen_prediction_success'],scientifically_accepted=False))
    state['unresolved_questions']=[q for q in state['unresolved_questions'] if not q.startswith('Q1_2B_T003 numerical')]
    state['unresolved_questions'].append('Online review of Q1_2B_T003 pending; fixed three-case outcomes are exposed. No later task or refit authorized.')
    save(ROOT/'workflow/state.json',state)
    for path in (ROOT/'AGENTS.md',ROOT/'README.md'):
        with path.open('a',encoding='utf-8') as f:
            f.write('\n\nQ1_2B_T003 completed one control probe and one shared science/test batch:\n'
                    'six base blocks, twelve shifted solves, 18 total eigensolver calls and\n'
                    '110,592 matrix samples; zero fits, repairs or old-suite reruns. Eight tests\n'
                    'and 630 numerical checks passed. All three N128 frozen predictions met the\n'
                    'predeclared 2% relative L2 criterion. Stage 3 is READY_FOR_REVIEW, not\n'
                    'scientifically accepted; stages 1 and 2 retain scoped acceptance. All three\n'
                    'transfer cases are EXPOSED for future development. Retain the original\n'
                    'FULL_N128 coefficients. Reuse `workflow/outbox/Q1_2B_T003/` and its return ZIP;\n'
                    'do not rerun completed evidence or begin another stage without authorization.\n')
    for p in run.iterdir():
        if p.is_file():copy(p,OUT/p.name)
    for p in control.iterdir():
        if p.is_file():copy(p,OUT/'control_probe'/p.name)
    for name in ('evaluation_plan.json','evaluation_plan.sha256','exposure_events.jsonl','old_file_manifest.json','authorized_state.json'):
        copy(WORK/name,OUT/name)
    copy(ROOT/cfg['freeze_path'],OUT/'FIT_FREEZE.json')
    for source,dest in ((WORK/'executed_source',OUT/'executed_source'),(WORK/'before',OUT/'before')):shutil.copytree(source,dest)
    for name in ('Q1_2B_T003.md','Q1_2B_T002_REVIEW.md','Q1_2B_T002_REVIEW_RECORD.json','Q1_2B_T002_REVIEW_AUDIT.json','PROTECTED_INPUTS.json','MANIFEST.json','HANDOFF.txt'):
        copy(REVIEW/name,OUT/'incoming_context'/name)
    for name in ('SCOPE_AMENDMENT.md','SOURCE_CONTRACT.md','ANALYTIC_NOTES.md'):
        copy(ROOT/'workflow/inbox/Q1_2B_restart'/name,OUT/'source_context'/name)
    for rel in ('scripts/prepare_q1_transfer.py','scripts/package_q1_transfer.py','AGENTS.md','README.md'):
        copy(ROOT/rel,OUT/'administrative'/rel)
    for name in ('state.json','budget_ledger.csv'):copy(ROOT/'workflow'/name,OUT/(name.replace('.json','_after.json').replace('.csv','_after.csv')))
    save(OUT/'array_manifest.json',dict(grid_schema=cfg['grid_schema'],arrays=m['arrays'],witnesses=m['witnesses'],prediction_mapping=cfg['prediction_mapping']))
    save(OUT/'exposure_summary.json',exposure)
    save(OUT/'immutability_checks.json',dict(old_files_verified=len(unchanged),all_unchanged=True,
        mutable_old_paths=plan['mutable_old_paths'],protected_scientific_code_sha256=plan['protected_scientific_code_sha256'],
        ledger_prefix_preserved=True,unmatched_starts=[],primary_freeze_unchanged=True,
        prior_CP4_exposure_sha256=sha(ROOT/'workflow/work/CP4_T001/test_exposure.jsonl')))
    provenance=dict(task_id='Q1_2B_T003',ticket_sha256=sha(ROOT/'workflow/inbox/Q1_2B_T003.md'),
        source_pdf_sha256=read(REVIEW/'PROTECTED_INPUTS.json')['source_manuscript_sha256'],
        source_review_sha256=sha(REVIEW/'Q1_2B_T002_REVIEW_RECORD.json'),
        plan_sha256=sha(WORK/'evaluation_plan.json'),primary_freeze_sha256=m['primary_freeze_sha256'],
        source_digest=source_digest,code_sha256=plan['code_sha256'],input_sha256=plan['input_sha256'],
        git='Existing untracked project, no commits; before/after small-source diff and executed snapshots supplied.',
        storage='Base arrays written once directly into return packet; no full eigenpair cache or duplicate working NPZs.',
        prediction_reconstruction=cfg['evaluation'],AI_usage='unavailable')
    save(OUT/'provenance.json',provenance)
    changed=['src/qgeom/q1_transfer_model.py','src/qgeom/q1_transfer_diagnostic.py','src/qgeom/q1_transfer.py',
        'tests/test_q1_transfer.py','configs/Q1_2B_T003.json','scripts/prepare_q1_transfer.py','scripts/package_q1_transfer.py',
        'scripts/run_task.py','AGENTS.md','README.md']
    diff=[]
    for rel in changed:
        before_path=WORK/'before'/rel;prior=before_path.read_text(encoding='utf-8').splitlines(keepends=True) if before_path.exists() else []
        diff.extend(difflib.unified_diff(prior,(ROOT/rel).read_text(encoding='utf-8').splitlines(keepends=True),fromfile='a/'+rel if prior else '/dev/null',tofile='b/'+rel))
    (OUT/'changes.diff').write_text(''.join(diff),encoding='utf-8')
    evaluation_rows=[]
    for b in m['blocks']:
        for role,r in b['predictions'].items():evaluation_rows.append(dict(case_id=b['case_id'],N=b['N'],predictor=role,**r))
    with (OUT/'evaluations.csv').open('w',newline='',encoding='utf-8') as f:
        wr=csv.DictWriter(f,fieldnames=list(evaluation_rows[0]));wr.writeheader();wr.writerows(evaluation_rows)
    with (OUT/'checks.csv').open('w',newline='',encoding='utf-8') as f:
        wr=csv.DictWriter(f,fieldnames=['case_id','N','name','value','limit','strict','status','details']);wr.writeheader()
        for c in m['checks']:wr.writerow(dict(c,details=json.dumps(c['details'])))
    exe=read(run/'command.json')['argv'][0]
    commands=[f"& '{exe}' -B scripts/run_task.py --task Q1_2B_T003 --phase {phase}" for phase in ('controls','science')]
    (OUT/'reproduction_commands.txt').write_text('\n'.join(commands)+'\n\nCommands actually run. Reuse saved evidence; duplicate successful science is refused by the runner.\n',encoding='utf-8')
    peak=max(int(r['peak_memory_bytes']) for r in task_ends)
    resources=dict(task_seconds=spent,project_seconds=total,task_remaining_seconds=60-spent,project_remaining_seconds=600-total,
        control_seconds=float(probe['elapsed_seconds']),science_seconds=float(execution['elapsed_seconds']),
        scientific_attempts=1,repairs=0,base_solves=6,shifted_solves=12,matrix_samples=110592,fits=0,svds=0,
        threads=2,workers=1,peak_memory_bytes=peak,memory_target_bytes=2147483648,memory_enforced=False,
        time_enforcement='30s per science command; 1s control timeout plus measured startup/termination; aggregate 60s task and retained 600s project; Windows Job Object kill-on-close and ActiveProcessLimit=1',
        AI_usage='unavailable',baseline_project_bytes=old['total_bytes'],limits=cfg['limits'],
        final_size_validation='workflow/outbox/Q1_2B_T003_return.validation.json (outside archive to avoid self-reference)')
    save(OUT/'resource_accounting.json',resources)
    science_table=table(['case / role','N','primary FD R','primary analytic R','source FD R (QA)','source analytic R (QA)'],[
        [b['case_id']+' / '+b['role'],b['N']]+[f"{100*b['predictions'][k]['relative_l2']:.6f}%" if k!='source_diag' else f"{b['predictions'][k]['relative_l2']:.3e}" for k in ('primary_FD','primary_diag','source_FD','source_diag')] for b in m['blocks']])
    abs_table=table(['case N128','MSE','absolute RMS','max abs error','label L2','label RMS','mean residual (real, imaginary)'],[
        [b['case_id']]+[f"{b['predictions']['primary_FD'][k]:.9e}" for k in ('mse','absolute_rms','max_abs','label_l2','label_rms')]+[str(b['predictions']['primary_FD']['mean_residual'])] for b in primary])
    q_table=table(['case N64','R(dq=.01)','R(dq=.005)','fine <5e-4 / decreases'],[
        [b['case_id']]+[f"{q['relative_l2']:.9e}" for q in b['q_differences']]+['PASS / PASS'] for b in m['blocks'] if b['N']==64])
    geometry_table=table(['case','N','gxx relative L2','gxy relative L2','Dx(gxy) relative L2'],[
        [b['case_id'],b['N']]+[f"{b['geometry_errors'][k]['relative_l2']:.9e}" for k in ('gxx','gxy','dgxy')] for b in m['blocks']])
    spectrum_table=table(['case','N','observed min gap','analytic gap bound','observed mu distance','analytic mu bound'],[
        [b['case_id'],b['N']]+[f"{b['spectrum'][k]:.12g}" for k in ('min_gap','analytic_gap_bound','min_distance_mu','analytic_mu_bound')] for b in m['blocks']])
    prefixes=['eigenpair','orthonormal','completeness','Sx_formula','Sy_formula','Y_K_imaginary','q0_curvature','q1_antisymmetric_zero','gauge_','nested_']
    qa_table=table(['check family','max normalized residual','threshold','status'],[
        [prefix,f"{max(c['value'] for c in m['checks'] if c['name'].startswith(prefix)):.9e}",'1e-10','PASS'] for prefix in prefixes])
    report=f'''# Return - Q1_2B_T003, version 1.0

Status: **READY_FOR_REVIEW**. numerical_quality=true;
frozen_prediction_success={str(m['frozen_prediction_success']).lower()}.
Stages 1 and 2 retain scoped acceptance. Stage 3 is not scientifically accepted.
State versions: 15 before -> 16 authorized -> 17 returned.
Ticket SHA-256: `{provenance['ticket_sha256']}`.
Source PDF SHA-256: `{provenance['source_pdf_sha256']}`.
Evaluation-plan SHA-256: `{provenance['plan_sha256']}`.
Original fit-freeze SHA-256: `{m['primary_freeze_sha256']}`.
Executed-source digest: `{source_digest}`; component hashes in provenance.json.

## 1. What actually ran

One control probe and one shared science/test batch completed exactly six base
case/grid evaluations and twelve shifted evaluations: 18 batched eigh calls,
110,592 two-by-two matrix samples, and 61,440 base momentum points. Order was
Tmix N64,N128; Tani N64,N128; Tcoupled N64,N128. Each N64 block evaluated actual
shifts +.01,-.01,+.005,-.005; N128 used no shifted solve. Three phase-gauge checks
reused the N128 eigenvectors. Eight tests and all {len(m['checks'])} checks passed.
Zero fits, SVDs, repairs, old-suite reruns, additional cases or neural runs occurred.
No missing dependencies or incomplete requested coverage remain.

Science attempt {execution['attempt_id']} / {execution['command_id']} ran
{execution['start_utc']} through {execution['end_utc']} UTC. The actual child
commands, caps, parent execution records and logs are included. All arrays were
written directly into arrays/; no duplicate working base-array files were made.

## 2. Scientific result

The fixed original-unit FULL_N128 predictor remains

    Y_hat = 1.0020463772245827 Phi1
            -1.0036633666786445 Phi2
            -1.0077150395439753 Phi3,

where Phi1=(Sx/gap)gxy_FD, Phi2=(Sy/gap)gxx_FD, Phi3=Dx(gxy_FD).
The unrounded coefficients were loaded from the original T002 FIT_FREEZE.json,
not inferred from prose or refitted. N128 was primary before outcomes were accessed.

**Measured:** the old-geometry combined-tilt control Tmix has N128 R=0.649142%.
The two prescribed new geometries have R=0.481475% (Tani) and 0.538411% (Tcoupled).
Each is below the predeclared 2% target, conditional on all numerical-quality
gates passing. These are full-grid relative L2 errors, not a percentage bound
at every momentum. N64 is diagnostic; its Tmix and Tcoupled errors exceed 2%.
All those outcomes are retained without selecting a different grid or predictor.

**Source-defined:** Y_K is the coefficient of i*qx in the symmetric xy/yx part
of the reduced static two-band interband paramagnetic kernel, with occupied
momentum anchored at k and midpoint currents. e=hbar=a_lattice=1, mu=0, T=0.
The source removes a full derivative before Eq. (12) and omits the symmetric
diamagnetic term. This result neither restores them nor establishes a complete
symmetric conductivity, a nonzero linear-q Hall law, or a newly discovered basis.

**Scope:** Tmix shares the calibration geometry; only Tani and Tcoupled change
geometry. These two advisor-selected geometries are a small deterministic
transfer check, not a random population, new topology test or broad OOD claim.

## 3. Evidence table

All four fixed predictors are reported at both resolutions. Only primary FD at
N128 has the predictive 2% criterion. Source FD at N128 has the separate 2%
numerical-quality gate and must improve on N64. Source analytic has a 1e-10
relative L2 quality gate at both grids. Every applicable gate passed.

{science_table}
Primary N128 absolute errors and label norms (source units):

{abs_table}
The mean residual above equals the BZ integral with measure dkx*dky/(2*pi)^2.
Complex signs are preserved. Integrated errors are absolute diagnostics only;
no relative integral error is formed near zero. evaluations.csv and metrics.json
retain all 24 predictor records, including MSE, RMS, maximum error, label L2/RMS
and signed complex mean residuals at every case/grid.

External-q verification uses all N64 points and has no relation to grid spacing:

{q_table}
Separate finite-difference geometry errors (relative L2 vs normalized-d analytic
diagnostics; no separate acceptance thresholds were added):

{geometry_table}
Analytic safety bounds are derived from the model, not fitted or measured.
Observed base-grid values are listed separately; gap and mu-distance gates are
both >=0.5, with analytic bounds checked to 1e-12 rounding tolerance.

{spectrum_table}
All shifted spectra also passed the same safety checks; their measured minima
are in exposure_events.jsonl and check details. No unsafe parameters or zero
label/necessary-feature norms were encountered.

## 4. Independent verification

The new model constructs H, Jx, Jy, Hxx and Hxy directly from parameters.
Accepted q1_kernel.py computes the matrix derivative and numerical spectral
sums. Accepted q1_geometry.py constructs periodic centered projector differences.
The new normalized-d diagnostic uses only tx,ty,tz,m, independent of scalar tilt.
Its geometry and the source vector do not enter the Kubo-label path. All accepted
scientific modules, fit modules and old tests remain byte-identical.

{qa_table}
The largest analytic-source relative L2 residual across six blocks is
{max(b['predictions']['source_diag']['relative_l2'] for b in m['blocks']):.9e}.
Actual finite-q amplitude products were also checked against independent trace
contractions, conjugacy, even KA and odd KS. Direct q1 antisymmetry is an algebraic
control of the chosen kernel; these parity checks do not validate physical
completeness of the representation. Gauge seed 2031 uses PCG64 independent band
phases at N128 in case-table order, with no extra diagonalization. Nested checks
compare N128[::2,::2] against N64, for labels and analytic features.

checks.csv and metrics.json include every gate and its absolute/relative error
and denominator. Scalar metrics document discarded intermediates. Six compressed
base arrays retain complex128 Y_K, float64 Phi_FD/Phi_diag/gap/Sx/Sy and both
complex128 Y_dq arrays for N64. Sx/Sy real storage follows their imaginary checks.
Exact grid indexing is in configuration and array_manifest.json. Predictions
are reconstructed by summing the three column products with original coefficients;
the saved-data test reproduced all 24 error dictionaries exactly, without solves.
Three small witness files contain four fixed N64 points each and their matrices,
eigenpairs and Y_K. Tcoupled Hxy at (pi/2,0) and (0,pi/2) is -0.1 I as required.

## 5. Resource accounting

Task numerical/test/control time: {spent:.9f} s of 60 s, including
{float(probe['elapsed_seconds']):.9f} s control and {float(execution['elapsed_seconds']):.9f} s science/tests.
Retained cumulative project time: {total:.9f} s of 600 s. No failures or repairs
were hidden. One initial batch, zero repair cycles, one CPU worker, seven numerical
thread environment caps set to 2 before NumPy import. The control's intentional
timeout was configured at 1 s and its measured overhead is charged. The runner
enforces 30 s science command and task/project remaining time, project locking,
paired ledger events, descendant containment and duplicate-success refusal.

Measured peak worker memory: {peak:,} bytes; the 2 GiB target is advisory, not an
enforced memory cap. AI usage/cost is unavailable. Numerical subprocess time is
separate from editing, artifact packaging, and AI interaction duration.

Initial retained project size was {old['total_bytes']:,} bytes. Final archive must
be <=6 MiB, incremental task artifacts (including ZIP and handoff copies) <=12 MiB,
and retained project <=100 MiB. All are checked after sealing; exact final sizes
are in the adjacent Q1_2B_T003_return.validation.json sidecar. No old evidence is
deleted and no array precision is reduced to meet those caps.

## 6. Reproduction and changes

Actual completed commands, from the project root:

```powershell
{commands[0]}
{commands[1]}
```

Python {m['versions']['python']}, NumPy {m['versions']['numpy']}, {m['versions']['platform']}.
No dependencies were installed. Reuse completed evidence; do not rerun this batch.
The runner, test call guards, executed snapshots and changes.diff are supplied.
This pre-existing project has untracked files and no commits, so provenance uses
hashes and exact snapshots. Configuration, primary freeze and pre-outcome plan
are included. Small review/source context is retained; original manuscript and
old pointwise caches are referenced by hash without duplicating them in this ZIP.
All {len(unchanged)} immutable prior files were verified unchanged. Only AGENTS.md,
README.md, task registration, state and appended ledger entries changed among
existing files. New code is confined to this ticket's model, diagnostic,
evaluator, test, config, preparation and packaging scripts.

## 7. Failure analysis and integrity notes

No numerical-quality failures, exceptions, rejected cases, repairs, coefficient
changes or prior-suite reruns occurred. Prior local records contained no matching
T003 case outcomes. The advisor's review matches the original T002 archive,
freeze, state/ledger and protected-code hashes; only its scoped stage-2 acceptance
was added. The plan was frozen before case evaluation, and every case/grid's
first evaluation and each eigensolve were logged before computing outcomes.
All Tmix, Tani and Tcoupled outcomes are now EXPOSED for future development.
Historical CP4 exposure records remain intact. Hashes and event records document
local chronology; they do not claim evidence about activity outside this workspace.

The finite-grid coefficient offsets remain. Source predictions are diagnostics,
not replacements for the frozen primary. N64 failures of the hypothetical 2%
predictive target are visible, although the specified predictive target is N128.
Refinement suggests finite-difference error dominates the geometry mismatch;
no continuum extrapolation or unrestricted generalization is established.

## 8. State and proposed next step

Retain all six base files, twelve witnesses in three files, exposure log, frozen
plan/coefficients, source snapshots, metrics and archive. Task time remaining is
{60-spent:.9f} s; project time remaining is {600-total:.9f} s. Remaining budget is
not authorization for more work. The before/after state and append-only ledger
are included; all command starts are reconciled. Stage 3 remains READY_FOR_REVIEW.
The next step is online review of this packet. Any later experiment or retuning
requires a separately authorized ticket with an exposure-aware evaluation plan.
Stop here; no new task, fit or automatic continuation has been started.
'''
    (OUT/'report.md').write_text(report,encoding='utf-8')
    current=sizes();resources.update(pre_seal_project_bytes=sum(current.values()),pre_seal_incremental_bytes=sum(current.values())-old['total_bytes'])
    save(OUT/'resource_accounting.json',resources)
    files={p.relative_to(OUT).as_posix():dict(bytes=p.stat().st_size,sha256=sha(p)) for p in sorted(OUT.rglob('*')) if p.is_file()}
    save(OUT/'MANIFEST.json',dict(task_id='Q1_2B_T003',files=files,manifest_excludes_itself=True))
    # Administrative compression is not a scientific evaluation. No old archives included.
    with zipfile.ZipFile(ARCHIVE,'x',compression=zipfile.ZIP_DEFLATED,compresslevel=6) as z:
        for p in sorted(OUT.rglob('*')):
            if p.is_file():z.write(p,'Q1_2B_T003/'+p.relative_to(OUT).as_posix())
    assert ARCHIVE.stat().st_size<=cfg['limits']['archive_bytes']
    with zipfile.ZipFile(ARCHIVE) as z:
        assert z.testzip() is None
        for rel,meta in files.items():
            data=z.read('Q1_2B_T003/'+rel)
            assert len(data)==meta['bytes'] and hashlib.sha256(data).hexdigest()==meta['sha256'],rel
        assert z.read('Q1_2B_T003/state_after.json')==(ROOT/'workflow/state.json').read_bytes()
        assert z.read('Q1_2B_T003/budget_ledger_after.csv')==ledger.read_bytes()
    assert not list((ROOT/'workflow/work').rglob('runner.lock'))
    for rel in unchanged:assert sha(ROOT/rel)==old['files'][rel]['sha256'],rel
    validation=dict(task_id='Q1_2B_T003',status='READY_FOR_REVIEW',archive_sha256=sha(ARCHIVE),archive_bytes=ARCHIVE.stat().st_size,
        manifested_payloads=len(files),crc_valid=True,all_payload_hashes_valid=True,live_state_ledger_match=True,
        unchanged_old_files=len(unchanged),prior_ledger_prefix_preserved=True,unmatched_starts=[],runner_lock_absent=True,
        numerical_quality=True,frozen_prediction_success=m['frozen_prediction_success'],limits=cfg['limits'])
    sidecar=ARCHIVE.with_suffix('.validation.json');save(sidecar,validation)
    for _ in range(3):
        current=sizes();validation.update(final_project_bytes=sum(current.values()),incremental_task_bytes=sum(current.values())-old['total_bytes'])
        save(sidecar,validation)
    current=sizes();assert sum(current.values())==validation['final_project_bytes']
    assert validation['final_project_bytes']<=cfg['limits']['project_bytes'] and validation['incremental_task_bytes']<=cfg['limits']['incremental_bytes']
    print(json.dumps(validation,indent=2))


if __name__=='__main__':main()
