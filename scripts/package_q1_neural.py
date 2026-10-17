"""Stdlib-only packaging of the already executed neural pilot; no fitting."""
import csv
import difflib
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import zipfile

ROOT=Path(__file__).resolve().parents[1];TASK='Q1_2B_NN001'
WORK=ROOT/'workflow/work'/TASK;OUT=ROOT/'workflow/outbox'/TASK
def read(p):return json.loads(p.read_text(encoding='utf-8'))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(p,obj):
    p.parent.mkdir(parents=True,exist_ok=True);p.write_text(json.dumps(obj,indent=2,allow_nan=False)+'\n',encoding='utf-8')
def copy(p,dest):dest.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(p,dest)
def size(p):return sum(f.stat().st_size for f in p.rglob('*') if f.is_file())


def main():
    assert not OUT.exists(),'Preserve existing return'
    runs=list(WORK.glob('science-*'));controls=list(WORK.glob('controls-*'))
    assert len(runs)==len(controls)==1
    run=runs[0];m=read(run/'metrics.json');execution=read(run/'execution.json');control=read(controls[0]/'execution.json')
    assert execution['status']=='PASSED' and control['status']=='CONTROL_VERIFIED'
    assert m['complete'] and not m['required_failures'] and m['trained_neural_network']
    assert 'Ran 8 tests' in (run/'test_output.txt').read_text(encoding='utf-8')
    plan=read(WORK/'evaluation_plan.json');sources=read(run/'source_manifest.json')
    for p,h in sources.items():assert sha(ROOT/p)==h,p
    for p,h in plan['protected_sha256'].items():assert sha(ROOT/p)==h,p
    assert sha(WORK/'MODEL_FREEZE.json')==m['model_freeze_sha256']
    assert sha(WORK/'SYMBOLIC_FREEZE.json')==m['symbolic_freeze_sha256']
    baseline=read(WORK/'baseline_hashes.json')
    allowed={'AGENTS.md','README.md','pyproject.toml','scripts/run_task.py','workflow/state.json','workflow/budget_ledger.csv'}
    for p,h in baseline.items():
        if p not in allowed:assert sha(ROOT/p)==h,p
    ledger=(ROOT/'workflow/budget_ledger.csv').read_bytes()
    assert ledger.startswith((WORK/'before/workflow/budget_ledger.csv').read_bytes())
    with (ROOT/'workflow/budget_ledger.csv').open(encoding='utf-8',newline='') as f:rows=list(csv.DictReader(f))
    starts=[r['command_id'] for r in rows if r['status']=='STARTED'];ends=[r for r in rows if r['status']!='STARTED']
    assert sorted(starts)==sorted(r['command_id'] for r in ends) and len(starts)==len(set(starts))
    state=read(ROOT/'workflow/state.json');before=read(WORK/'before/workflow/state.json')
    assert state['state_version']==25 and state['active_task_id']==TASK
    assert abs(sum(float(r['elapsed_seconds']) for r in ends)-state['cumulative_numerical_subprocess_seconds'])<1e-8
    OUT.mkdir()
    for p in run.iterdir():
        if p.is_file() and not p.name.startswith('predictions_'):copy(p,OUT/p.name)
    for p in controls[0].iterdir():
        if p.is_file():copy(p,OUT/'control_probe'/p.name)
    for name in ('prepared_plan.json','evaluation_plan.json','evaluation_plan.sha256','MODEL_FREEZE.json','SYMBOLIC_FREEZE.json','events.jsonl','baseline_hashes.json','git_status_before.txt'):
        copy(WORK/name,OUT/name)
    for p in (WORK/'before').rglob('*'):
        if p.is_file():copy(p,OUT/'before'/p.relative_to(WORK/'before'))
    for p,h in sources.items():
        copy(ROOT/p,OUT/'executed_source'/p);assert sha(OUT/'executed_source'/p)==h
    for p in ('README.md','AGENTS.md','pyproject.toml','docs/NEURAL_PILOT.md'):
        copy(ROOT/p,OUT/'project_context'/p)
    copy(ROOT/'scripts/package_q1_neural.py',OUT/'administrative/package_q1_neural.py')
    copy(ROOT.parent/'AGENTS.md',OUT/'project_context/workspace_AGENTS.md')
    caches=[]
    for d in m['datasets']:
        path=ROOT/d['cache_path'];meta=ROOT/d['metadata_path']
        assert sha(path)==d['sha256']
        caches.append(dict(case_id=d['case_id'],role=d['role'],path=d['cache_path'],sha256=d['sha256'],bytes=path.stat().st_size,
            metadata_path=d['metadata_path'],metadata_sha256=sha(meta),arrays=d['arrays']))
        copy(meta,OUT/'cache_metadata'/(d['case_id']+'.json'))
    full_predictions=[]
    for p in sorted(run.glob('predictions_*.npz')):
        full_predictions.append(dict(path=p.relative_to(ROOT).as_posix(),sha256=sha(p),bytes=p.stat().st_size,
            fields=['neural','distilled','source_FD'],shape_per_field=[65536],dtype='float64',retained_locally=True))
    save(OUT/'cache_manifest.json',dict(datasets=caches,full_prediction_vectors=full_predictions,
        policy='Full caches and prediction vectors stay local; coefficients, errors, plots, exact weights and code are in the compact packet.'))
    save(OUT/'training_history.json',m['history'])
    with (OUT/'case_metrics.csv').open('w',encoding='utf-8',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=['case_id','role','representation','relative_l2','absolute_l2','absolute_rms','maximum_absolute','reference_l2'])
        writer.writeheader()
        for cid,rec in m['cases'].items():
            role=next(k for k,v in plan['config']['splits'].items() if cid in v)
            for rep in ('neural','distilled','source_FD'):
                writer.writerow(dict(case_id=cid,role=role,representation=rep,**{k:rec[rep][k] for k in writer.fieldnames[3:]}))
    symbolic=read(OUT/'SYMBOLIC_FREEZE.json')
    with (OUT/'symbolic_candidates.csv').open('w',encoding='utf-8',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(symbolic['candidates'][0]));writer.writeheader();writer.writerows(symbolic['candidates'])
    source_digest=hashlib.sha256(json.dumps(sources,sort_keys=True).encode()).hexdigest()
    changed=[];diff=[]
    tracked=['AGENTS.md','README.md','pyproject.toml','scripts/run_task.py']
    added=['src/qgeom/q1_neural.py','src/qgeom/q1_neural_model.py','src/qgeom/q1_neural_data.py','src/qgeom/q1_neural_post.py',
           'tests/test_q1_neural.py','scripts/prepare_q1_neural.py','scripts/package_q1_neural.py',
           'configs/Q1_2B_NN001.json','workflow/inbox/Q1_2B_NN001.md','docs/NEURAL_PILOT.md']
    for p in tracked+added:
        old=WORK/'before'/p
        old_lines=old.read_text(encoding='utf-8').splitlines(keepends=True) if old.exists() else []
        diff.extend(difflib.unified_diff(old_lines,(ROOT/p).read_text(encoding='utf-8').splitlines(keepends=True),
            fromfile='a/'+p if old.exists() else '/dev/null',tofile='b/'+p))
        changed.append(dict(path=p,change='modified' if old.exists() else 'added',sha256_before=baseline.get(p),sha256_after=sha(ROOT/p)))
    (OUT/'changes.diff').write_text(''.join(diff),encoding='utf-8')
    task_spent=state['per_task_consumption'][TASK]['numerical_subprocess_seconds'];spent=state['cumulative_numerical_subprocess_seconds']
    case_table=[]
    for cid,r in m['cases'].items():
        role=next(k for k,v in plan['config']['splits'].items() if cid in v)
        case_table.append(f"| {cid} | {role} | {100*r['neural']['relative_l2']:.6f}% | {100*r['distilled']['relative_l2']:.6f}% | {100*r['source_FD']['relative_l2']:.6f}% |")
    formula_names=['0.9423411544288105 Sx/Delta','-0.9902168083479062 Sy/Delta','-0.9980611663316925','-3.128769181945754e-5 Delta^2']
    formula_table=[f"| C{i+1} | `{formula_names[i]}` | {100*c['validation_relative_l2']:.6f}% | {'PASS' if c['adequate'] else 'FAIL'} |" for i,c in enumerate(symbolic['chosen'])]
    report=f'''# Return — Q1_2B_NN001, version 1.0

Status: **READY_FOR_REVIEW — completed neural pilot with negative accuracy and coefficient-recovery findings.**
Eight implementation tests and {len(m['checks'])} numerical checks passed. The neural
1% validation/fresh-test goal was NOT met. Formula recovery is not established.
No scientific checkpoint or Q1 stage was promoted.

## 1. Authorized change and actual computation

The user's 2026-10-16 request explicitly authorized neural learning without
prescribing energy-function shapes, using Sx/Delta as an example. This superseded
the previous documentation-only restriction for this pilot. The target remains
the Nguyen–Kozii two-band reduced static interband q_x symmetric xy/yx pointwise
Kubo coefficient. No retired absorption or generic-susceptibility task was used.

One 3→32→32→4 tanh MLP with linear output (1,316 parameters) maps raw
(Delta,Sx,Sy) to four coefficient functions. Its prediction is

`Y_hat=C1*gxy + C2*gxx + C3*Dx(gxy) + C4*Dy(gxx)`.

There is no supplied inverse gap, energy power/ratio, momentum coordinate,
Hamiltonian ID, geometry input to the coefficient network, coefficient target,
source-expression penalty, old sparse coefficient initialization, or additive
response intercept. The four geometric structures remain supplied assumptions.
Sx/Sy are energy derivatives; energies alone do not specify them.

Exactly eight N256 eigensolves generated the new task inputs: H1–H4 training,
H5–H6 validation, then NN_H9/NN_H10 as newly reserved tests. H1–H6 are already
exposed; their previous full arrays were transient RAM only. They were rebuilt
once because four saved witnesses and linear sufficient statistics cannot train
this nonlinear model. The prior labels/raw quantities/geometry witnesses agree
within 1e-12. No prior scientific evaluator, LASSO trial or H7/H8 solve was rerun.
Full pointwise caches are now retained for reuse, with hashes and shape/dtype records.

One initialization, seed 20261016, received {m['adam_updates']} Adam updates and
{m['lbfgs_closures']} L-BFGS closure evaluations under the predeclared schedule.
The final L-BFGS checkpoint won validation selection. Training took
{m['training_seconds']:.9f} s within the accounted science subprocess. No repair,
architecture search, retry after test exposure or threshold change occurred.

## 2. Measured response accuracy

Each R is ||prediction-complex Y_K||_2/||complex Y_K||_2 over all 65,536 points
of one Hamiltonian. The denominator is the full vector norm, not a pointwise
relative error. case_metrics.csv also gives absolute L2, RMS, maximum error and
reference norm. Imaginary label residuals passed QA before fitting the real part.

| Case | Role | Neural R | Post-hoc distilled R | Source expression with FD geometry R |
|---|---|---:|---:|---:|
{chr(10).join(case_table)}

The equal-H validation neural score is {100*m['best_validation_score']:.6f}%.
The two NEW test errors are 2.231728% and 1.730859%, above the fixed 1% target.
These failures are preserved. The distilled expression's two response errors
are approximately 0.33%, but that is a different frozen predictor, and it does
not replace the neural test flag. The original LASSO model has separate evidence
and its old H7/H8 results are not reused as fresh tests here.

## 3. Coefficient-function interpretation

After freezing neural weights and scales, the interpretation module fitted
zero or one monomial c*Delta^p*Sx^a*Sy^b to TRAIN neural outputs, with p=-2,...,2
and a,b=0,1,2. It ranked 46 candidates per coefficient using validation NEURAL
outputs. This symbolic grammar is an explicit post-training assumption, never
an input feature basis or teacher for the neural network. All 184 candidates
and their errors are returned. Symbolic choices were frozen before test access.

| Channel | Highest-ranked post-hoc formula | Discrepancy from validation NN outputs | <5% coefficient approximation |
|---|---|---:|---|
{chr(10).join(formula_table)}

Thus Sx/Delta and -Sy/Delta are the preferred first-two term structures in this
small grammar, but their 38.89% and 11.90% discrepancies mean that the network
has not learned those coefficient functions accurately enough for reliable
formula recovery. C3 is near -1. C4 retains a small spurious term; it was not
rounded to zero. The distilled predictor is not a faithful compression of all
four NN functions even though it happens to predict the held-out response better.

The source comparison was evaluated only after both freezes and never entered
the optimizers. metrics.json includes each channel's error against the source
law on every case, plus geometry-weighted contribution error. The exact zero
source channel uses absolute RMS/max; a relative coefficient error is undefined
there and is recorded as null. `coefficient_samples.csv` saves 1024 deterministic
rows per case containing raw inputs, source diagnostics, learned coefficients
and distilled coefficients. It demonstrates the mismatch rather than hiding it.

One scalar response constrains the sum of four flexible functions. A small
response residual does not uniquely determine each function, particularly where
a geometric contribution is weak or correlated. Optimization error and limited
coefficient identifiability are both possible explanations; this single pilot
does not isolate their relative importance. This is conditional coefficient
learning in a known geometry basis, not unrestricted tensor discovery or proof.

## 4. Independent numerical verification and implementation tests

q1_kernel.py produces labels by differentiating the matrix Kubo expression,
without geometric input. q1_geometry.py constructs projector differences; the
additional metric derivative uses the same periodic central-difference rule.
q1_neural_data.py extends the SAME Hamiltonian matrix family to the two new IDs,
without weakening an old evaluator's whitelist. Analytical geometry is QA only.

For all eight cases: finite arrays; gap >=0.5 and occupied/empty separation at
mu=0; Hermitian/current, eigenpair, normalization and projector algebra;
independent trace/amplitude contractions; and imaginary residuals <=1e-10.
Geometry relative L2 <0.0075 uses the accepted N256 protocol, with absolute
RMS/max <=1e-10 for analytic RMS <=1e-12. Full values and denominators appear in
metrics.json and cache_metadata/. All {len(m['checks'])} checks passed.

The eight tests share one batch. They verify the tiny head gradient and autograd
gradient check before physics, raw-input contract, training-only scaling,
checkpoint reload, validation-only selection, freeze/exposure chronology,
all eight cases' saved full-vector errors, the complete symbolic search, two
thread caps, cache hashes and unchanged historical evidence. A failed scientific
goal is reported as false rather than being misclassified as a software failure.

![Neural response results](neural_response.png)

![Coefficient-function diagnostics](neural_coefficients.png)

Both figures were generated from saved run diagnostics with existing Matplotlib
and visually inspected. No extra physics or optimization was run for plotting.

## 5. Accounting and preservation

Control: {float(control['elapsed_seconds']):.9f} s including overhead, 1.0 s configured
intentional timeout. Science/tests/diagnostics/plots: {float(execution['elapsed_seconds']):.9f} s.
Task total {task_spent:.9f}/240 s. Project total {spent:.9f}/600 s, preserving
the prior {before['cumulative_numerical_subprocess_seconds']:.9f} s. Remaining project
allowance {600-spent:.9f} s. No budget was reset and no repair cycle was consumed.
AI interaction usage is unavailable. Editing/packaging time is separate.

The runner enforces a 180-second command cap, remaining cumulative time,
project-wide lock and one-worker Windows Job containment. All seven numerical
thread variables were 2 before imports; Torch used two intra-op and one inter-op
threads. CPU only. PeakWorkingSetSize was {execution['peak_memory_bytes']} bytes
({execution['peak_memory_bytes']/1024**2:.3f} MiB); the 2 GiB target is advisory.
All command records, captured output and STARTED/terminal ledger rows are saved.

Full data caches ({sum(c['bytes'] for c in caches)} compressed bytes) and full
prediction vectors remain local with hashes in cache_manifest.json. The compact
packet includes weights, all scalar metrics, coefficient samples, plots, source,
tests and state. It does not duplicate the large data/prediction arrays.
The packaging validator checks return <=10 MiB, cache <=40 MiB and incremental
retained artifacts <=60 MiB. Final sizes/hash/CRC appear in the sibling
Q1_2B_NN001_return.validation.json to avoid a self-referential archive hash.

## 6. Reproduction and provenance

Actually executed from the canonical repository in PowerShell:

```powershell
& 'C:\\Users\\goose\\AppData\\Local\\Programs\\Python\\Python313\\python.exe' -B scripts\\run_task.py --task Q1_2B_NN001 --phase controls
& 'C:\\Users\\goose\\AppData\\Local\\Programs\\Python\\Python313\\python.exe' -B scripts\\run_task.py --task Q1_2B_NN001 --phase science
```

These document the completed commands; the live runner refuses a duplicate
success. Do not reset its ledger to replay training. docs/NEURAL_PILOT.md gives
saved-model inference usage through q1_neural_model.load_weights/predict.
Weights use numeric-only NPZ, loaded with allow_pickle=False.

Python {m['versions']['python']}, NumPy {m['versions']['numpy']}, PyTorch
{m['versions']['torch']}; available Matplotlib {plan['versions_available']['matplotlib']}.
No install or download occurred. Full configuration is preserved with seed,
all parameters/splits, loss scaling, architecture and optimizer settings.
The execution source digest is `{source_digest}`; source_manifest.json records
every component and executed_source/ contains byte-matched source files.
Source files were not changed after the run. Documentation and optional-dependency
metadata were updated afterward and are distinguished in changes.diff.

The base Git commit is `f2ce675afe1b07170bcbbd4a4144618d31c70abf`.
The new work is local, not committed or pushed. Historical scientific modules,
frozen sparse coefficients, outbox packets and paper files remain byte-identical.

## 7. Failures and exposure

No software/numerical test failed. Negative scientific findings are the neural
validation/test accuracy flags and three unsuccessful coefficient-distillation
adequacy checks. No parameter was rejected or replaced. Two initial read-only
path guesses (q1_features.py/q1_kubo.py) were absent; the actual existing modules
were found before coding. No numerical action depended on those failed reads.

The chronological events.jsonl persists plan freeze, access before every solve,
data completion, training, neural freeze, symbolic freeze, source inspection,
fresh-test access and completion. H1–H8 remain historically exposed. NN_H9/NN_H10
are now exposed too, and cannot be fresh tests after retuning. The known manuscript
identity was already known to the project; the claim is a withheld training
target/formula, not investigator blindness to the answer.

## 8. Returned state and next scientific decision

State {before['state_version']} → 25 authorized → 26 returned. Q1 stages 1–5 remain
accepted; T006 still awaits its separate review. The neural pilot is
READY_FOR_REVIEW with neural_accuracy_goal_met=false and
coefficient_recovery_established=false. No local acceptance is implied.

Review the distinction between response fitting and coefficient identification
before another run. A useful proposed follow-up would independently vary scalar
band-energy tilts across fixed geometric families to improve separation of the
four contributions, then reserve new untouched Hamiltonians. That design and
any further training require a separate decision. This pilot stops here.
'''
    (OUT/'report.md').write_text(report,encoding='utf-8')
    save(OUT/'provenance.json',dict(task_id=TASK,base_commit='f2ce675afe1b07170bcbbd4a4144618d31c70abf',
        executed_source_digest=source_digest,executed_source_sha256=sources,source_changed_after_execution=False,
        input_sha256=plan['input_sha256'],historical_evidence_unchanged=True,changed_files=changed,
        prior_ledger_prefix_preserved=True,paired_ledger_commands=len(ends),weights_sha256=sha(OUT/'neural_weights.npz'),
        model_freeze_sha256=m['model_freeze_sha256'],symbolic_freeze_sha256=m['symbolic_freeze_sha256'],
        exposure_sha256=sha(WORK/'events.jsonl'),plots_visually_inspected=True,ai_usage='unavailable'))
    state['state_version']=26;state['scientific_status']='READY_FOR_REVIEW';state['latest_return_path']=f'workflow/outbox/{TASK}/report.md'
    state['repository_version_or_hash']='sha256:'+source_digest
    state['per_task_consumption'][TASK].update(status='READY_FOR_REVIEW',repair_cycles_remaining=1,
        base_solves=8,adam_updates=m['adam_updates'],lbfgs_closures=m['lbfgs_closures'],neural_training_initializations=1,
        test_methods_passed=8,checks_passed=len(m['checks']),neural_accuracy_goal_met=False)
    evidence=dict(task_id=TASK,status='READY_FOR_REVIEW',tests_passed=8,checks_passed=len(m['checks']),solver_calls=8,
        trained_neural_network=True,parameter_count=1316,neural_accuracy_goal_met=False,coefficient_recovery_established=False,
        validation_score=m['best_validation_score'],fresh_test_errors={c:m['cases'][c]['neural']['relative_l2'] for c in ('NN_H9','NN_H10')},
        symbolic_test_errors={c:m['cases'][c]['distilled']['relative_l2'] for c in ('NN_H9','NN_H10')},
        fresh_test_now_exposed=['NN_H9','NN_H10'],model_freeze_sha256=m['model_freeze_sha256'],scientifically_accepted=False,
        metrics_path=f'workflow/outbox/{TASK}/metrics.json')
    state['measured_evidence_by_task'][TASK]=evidence;state['measured_local_evidence']=evidence.copy()
    state['branches']['Q1_2B']['neural_pilot']=dict(evidence,scope='Unconstrained neural coefficient functions on raw Delta/Sx/Sy; fixed numerical geometric basis',
        event_log=f'workflow/work/{TASK}/events.jsonl',event_log_sha256=sha(WORK/'events.jsonl'),
        historical_H1_H8_exposure_preserved=True,retuning_requires_new_test_protocol=True)
    state['project_identity'].update(neural_network=True,learning_method='Preserved LASSO/OLS baseline plus separate trained coefficient MLP pilot',
        active_scope='Nguyen-Kozii reduced static interband q^1 symmetric kernel; sparse baseline and neural coefficient-function pilot')
    state['decision_history'].append(dict(date='2026-10-16',actor='local_executor',decision='RETURN_NEURAL_PILOT_WITH_NEGATIVE_ACCURACY_AND_RECOVERY_FINDINGS',
        task_id=TASK,neural_accuracy_goal_met=False,scientific_acceptance=False,new_test_exposure=['NN_H9','NN_H10'],no_post_test_retuning=True))
    state['unresolved_questions']=[
        'Q1_2B_T006 frozen sparse final-test return still awaits its separate scientific review.',
        'Q1_2B_NN001 neural errors exceed 1% and its individual coefficient functions are not reliably identified.',
        'Post-hoc monomial ranking favors Sx/Delta and -Sy/Delta, but high coefficient-fit discrepancies prevent a formula-recovery claim.',
        'H1-H8 and NN_H9/NN_H10 are exposed; further model development requires a separately designed fresh evaluation.',
        'No additional optimization or experiment is authorized by completion of this pilot.']
    state['current_summary']='Canonical Q1_2B program: sparse stages T001-T005 accepted; T006 awaits review. New user-authorized NN001 pilot trained a raw Delta/Sx/Sy coefficient MLP. Tests/QA pass, but frozen neural test errors 2.23% and 1.73% miss 1%; post-hoc symbolic shapes are suggestive, coefficient recovery remains unestablished. All new tests exposed; stop for review.'
    for name in ('report.md','metrics.json','neural_weights.npz','MODEL_FREEZE.json','SYMBOLIC_FREEZE.json','events.jsonl',
                 'case_metrics.csv','coefficient_samples.csv','neural_response.png','neural_coefficients.png','test_output.txt','provenance.json'):
        state['artifact_manifest'].append(dict(path=f'workflow/outbox/{TASK}/{name}',sha256=sha(OUT/name)))
    save(ROOT/'workflow/state.json',state);copy(ROOT/'workflow/state.json',OUT/'state.json');copy(ROOT/'workflow/budget_ledger.csv',OUT/'budget_ledger.csv')
    save(OUT/'resource_accounting.json',dict(task_seconds=task_spent,project_seconds=spent,project_remaining=600-spent,
        science=execution,control=control,ai_usage='unavailable',memory_target='2GiB advisory',worker_limit=1,numerical_threads=2,
        raw_cache_bytes=sum(c['bytes'] for c in caches),full_prediction_bytes=sum(c['bytes'] for c in full_predictions),
        final_size_check='Sibling Q1_2B_NN001_return.validation.json; final packet/retained sizes checked without deleting history'))
    (OUT/'git_status_after.txt').write_text(subprocess.check_output(['git','status','--short'],cwd=ROOT,text=True),encoding='utf-8')
    manifest=dict(task_id=TASK,manifest_excludes_itself=True,files={p.relative_to(OUT).as_posix():dict(bytes=p.stat().st_size,sha256=sha(p)) for p in sorted(OUT.rglob('*')) if p.is_file()})
    save(OUT/'MANIFEST.json',manifest)
    archive=ROOT/'workflow/outbox'/f'{TASK}_return.zip'
    with zipfile.ZipFile(archive,'x',compression=zipfile.ZIP_DEFLATED,compresslevel=6) as z:
        for p in sorted(OUT.rglob('*')):
            if p.is_file():z.write(p,TASK+'/'+p.relative_to(OUT).as_posix())
    with zipfile.ZipFile(archive) as z:
        assert z.testzip() is None
        for rel,item in manifest['files'].items():assert hashlib.sha256(z.read(TASK+'/'+rel)).hexdigest()==item['sha256']
    taskbytes=size(WORK)+size(OUT)+archive.stat().st_size
    assert archive.stat().st_size<=10*1024**2 and size(WORK/'cache')<=40*1024**2 and taskbytes<=60*1024**2
    assert (ROOT/'workflow/budget_ledger.csv').read_bytes()==ledger
    for p,h in sources.items():assert sha(ROOT/p)==h,p
    for p,h in plan['protected_sha256'].items():assert sha(ROOT/p)==h,p
    result=dict(task_id=TASK,archive_sha256=sha(archive),archive_bytes=archive.stat().st_size,packet_directory_bytes=size(OUT),
        work_bytes=size(WORK),new_task_artifact_bytes=taskbytes,raw_cache_bytes=size(WORK/'cache'),all_size_targets_passed=True,
        zip_crc_passed=True,manifest_files_verified=len(manifest['files']),source_and_historical_evidence_preserved=True,
        cumulative_ledger_preserved=True,state_version=26,project_seconds=spent,tests_passed=8,checks_passed=len(m['checks']),
        neural_accuracy_goal_met=False,coefficient_recovery_established=False,status='READY_FOR_REVIEW')
    save(ROOT/'workflow/outbox'/f'{TASK}_return.validation.json',result)
    print(json.dumps(result,indent=2))


if __name__=='__main__':main()
