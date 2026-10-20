"""Administrative return assembly from saved evidence; no numerical solvers/fits."""
import csv
import gzip
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys
import zipfile
from datetime import datetime,timezone
from prepare_nlom import ROOT,WORK,INBOX,TASK,digest,save,git

OUT=ROOT/'workflow/outbox'/TASK

def read(path):return json.loads(path.read_text(encoding='utf-8'))

def prepare_return():
    if (WORK/'return_preparation.json').exists():
        raise RuntimeError('Return already prepared; reuse closed state and saved report')
    # Summarize existing scalar diagnostics only; never recompute arrays or labels.
    stopped=read(WORK/'STOP.json');assert stopped['status']=='INCONCLUSIVE_ZERO_SIGNAL'
    predictions=read(WORK/'perturbative_predictions.json')
    checks={}
    for table in ['operator_checks','response_checks','symmetry_origin_checks']:
        with (WORK/(table+'.csv')).open(newline='',encoding='utf-8') as f:rows=list(csv.DictReader(f))
        checks[table]=dict(count=len(rows),passed=sum(r['passed']=='True' for r in rows),
             maximum_value=max(float(r['value']) for r in rows),
             largest_fraction_of_gate=max(float(r['value'])/float(r['limit']) for r in rows if float(r['limit'])>0))
    largest=max(abs(complex(r['kappa_real'],r['kappa_imag'])) for r in predictions)
    circular=max(abs(complex(r['kappa_real'],r['kappa_imag'])) for r in predictions if 'circular' in r['polarization'])
    maximum_route=max(r['route_difference'] for r in predictions)
    # The failed stage produced no finite-field labels and authorizes no repairs.
    assert not (WORK/'FLOQUET_COMPLETE.json').exists()
    (WORK/'floquet_checks.csv').write_text('case,check,value,limit,passed,detail\n',encoding='utf-8')
    save(WORK/'FLOQUET_NOT_RUN.json',dict(status='NOT_RUN_DEPENDENT_STAGE',finite_field_eigensolves=0,
        reason='Required nonvacuity gate failed; STOP retained.',implemented=True,
        tested='Sambe construction signs/Hermiticity only; finite-field tracking and agreement not calibrated'))
    metrics=dict(task_id=TASK,version='1.0',status='INCONCLUSIVE_ZERO_SIGNAL',
        phase_A='PASS',phase_B='INCONCLUSIVE_ZERO_SIGNAL',primary_cases=len(predictions),
        generic_controls_passed=8,baseline_smoke_tests_passed=4,checks=checks,
        largest_absolute_kappa=largest,largest_circular_absolute_kappa=circular,
        largest_route_difference=maximum_route,nonzero_signal_floor=1e-8,
        nonvacuity_passed=False,floquet_eigensolves=0,floquet_validation='NOT_RUN',
        repairs_used=0,representation_kind='finite_sample_total',raw_prediction_freeze_status='failed stage preservation only',
        claims=dict(nonzero_calibration=False,bulk_formula=False,geometric_formula=False,
                    final_answer_consulted=False,old_experiments_rerun=False,regression_or_training=False))
    save(WORK/'metrics.json',metrics)
    statepath=ROOT/'workflow/state.json';s=read(statepath);task=s['per_task_consumption'][TASK]
    task.update(status='INCONCLUSIVE_ZERO_SIGNAL',remaining_task_seconds=200-task['numerical_subprocess_seconds'],
                repair_cycles_consumed=0,scientific_stop_reason='Prescribed models produced no signal above frozen floor')
    s['state_version']+=1;s['scientific_status']='INCONCLUSIVE_ZERO_SIGNAL';s['active_task_id']=TASK
    s['latest_return_path']=f'workflow/outbox/{TASK}/report.md';s['proposed_next_task_id']=None
    s['current_nlom_task'].update(status='INCONCLUSIVE_ZERO_SIGNAL',phase_A_outcome='PASS',
        phase_B_outcome='INCONCLUSIVE_ZERO_SIGNAL',primary_cases_completed=24,floquet_eigensolves=0,
        code_commit=read(WORK/'CONSTRUCTION_FREEZE.json')['payload']['git_commit'],
        accepted_by_advisor=False,closed_for_review=True,no_further_work_authorized=True,
        prediction_freeze_sha256=digest(WORK/'PERTURBATIVE_PREDICTION_FREEZE.json'))
    save(statepath,s)
    budget=dict(task_id=TASK,starting_cumulative_seconds=s['current_nlom_task']['starting_cumulative_seconds'],
        task_seconds=task['numerical_subprocess_seconds'],phase_seconds=task['phase_seconds'],
        cumulative_seconds=s['cumulative_numerical_subprocess_seconds'],project_ceiling_seconds=1200,
        remaining_project_seconds=s['remaining_project_seconds'],repairs_used=0,
        failed_commands_count=1,scientific_commands=4,limits=dict(task=200,phase_A=30,phase_B=170,command=45,threads=2,workers=1))
    with (ROOT/'workflow/budget_ledger.csv').open(newline='',encoding='utf-8') as f:
        ledger=[r for r in csv.DictReader(f) if r['task_id']==TASK]
    terminal=[r for r in ledger if r['status']!='STARTED']
    budget['peak_memory_bytes']=max(int(r['peak_memory_bytes']) for r in terminal)
    budget['memory_target_bytes_advisory']=2*1024**3
    save(WORK/'ACCOUNTING.json',budget);save(WORK/'executed_commands.json',terminal)
    # Confirm that every old ledger byte is a prefix, not a replaced/reset account.
    old=(WORK/'before/workflow/budget_ledger.csv').read_bytes();now=(ROOT/'workflow/budget_ledger.csv').read_bytes()
    assert now.startswith(old)
    save(WORK/'ledger_prefix_check.json',dict(passed=True,before_sha256=hashlib.sha256(old).hexdigest(),
                after_sha256=hashlib.sha256(now).hexdigest(),historical_bytes=len(old)))
    inputs=read(INBOX/'INSPECTED_INPUTS.json');comparison=[]
    for row in inputs['source_files']:
        p=ROOT/row['repository_path'];actual=digest(p) if p.is_file() else None
        comparison.append(dict(path=row['repository_path'],historical_sha256=row['sha256'],live_sha256=actual,
                matches=actual==row['sha256'],policy='Live preserved bytes authoritative; no archive restoration'))
    archives=[]
    for row in inputs['archives']:
        p=ROOT/'workflow/outbox'/row['name'];actual=digest(p) if p.exists() else None
        archives.append(dict(**row,live_sha256=actual,matches=actual==row['sha256']))
    save(WORK/'SOURCE_INPUT_MAP.json',dict(microscopic_input='handoff/MICROSCOPIC_CONSTRUCTION.md',
        final_geometric_source_consulted=False,live_api_comparisons=comparison,archive_comparisons=archives,
        reused=['solve_liouville nonzero frequency unchanged','contract_current generic complex trace unchanged',
          'extract_harmonics Fourier metadata','freeze_record/require_frozen_record','jsonable provenance',
          'existing accounted runner/Windows Job Objects/ledger'],
        new=['core.embedded_lattice','observables.magnetic_source','observables.perturbative_density',
             'validation.floquet_reference','benchmarks.nonlinear_orbital_magnetization'],
        rationale='Existing pointwise model/band API requires momentum states; finite samples have a separate explicit representation.',
        source_boundaries='Raw source and density modules import no geometry, discovery or benchmarks; checked in controls.'))
    frozen=read(WORK/'CONSTRUCTION_FREEZE.json')['payload']['source_sha256']
    changed=[p for p,h in frozen.items() if digest(ROOT/p)!=h]
    assert not changed
    save(WORK/'executed_source_check.json',dict(passed=True,source_files=len(frozen),changed=changed))
    commands=[]
    for row in terminal:
        phase=row['attempt_id'][0];timeout=json.loads(row['notes'])['timeout_seconds']
        commands.append(f"- {row['attempt_id']}: {row['status']}, {row['elapsed_seconds']} s\n\n"
            f"  Child: `{row['command']}`\n\n"
            f"  Wrapper: `python313 -B scripts/run_framework_checks.py --task {TASK} --phase {phase} --timeout {timeout:g} {row['attempt_id']} <child arguments after -B>`\n")
    (WORK/'EXECUTED_COMMANDS.md').write_text('# Actually executed commands\n\n'
        'All child commands below were launched by the accounted wrapper from the repository root.\n'
        'command.json in each attempt records exact interpreter, argv, cwd and thread environment.\n'
        'There were no automatic retries, repair commands or independent Floquet eigensolves.\n\n'+ '\n'.join(commands),encoding='utf-8')
    (WORK/'REPRODUCTION.md').write_text('# Executed reproduction and reuse\n\n'
        'The exact production command actually executed was:\n\n```powershell\n'
        "& 'C:/Users/goose/AppData/Local/Programs/Python/Python313/python.exe' -B scripts/run_framework_checks.py --task QGEOM_BASELINE_NLOM_T001 --phase B --timeout 40 B-primary -m qgeom.benchmarks.nonlinear_orbital_magnetization.run primary\n"
        '```\n\nIt completed all 24 cases, then exited 1 at the frozen nonvacuity gate. '
        'B-primary/test_output.txt and failure_traceback.txt preserve that output. '
        'The current runner correctly refuses a rerun because STOP.json and the closed state persist. '
        'Do not delete either to replay. Any future forensic rerun requires separate authorization '
        'and a separate accounted workspace using source_frozen, the configuration and model freeze.\n\n'
        'The supplied example only reads saved predictions and checks their file hash: with PYTHONPATH=src, '
        '`python -B examples/finite_orbital_moment.py`. It was not separately executed after the stop. '
        'The displayed coefficients are failed nonvacuity evidence, not a successful nonzero calibration.\n',encoding='utf-8')
    baseline=read(WORK/'BASELINE_FREEZE.json')
    report=f'''# QGEOM_BASELINE_NLOM_T001 return

Version 1.0. **INCONCLUSIVE_ZERO_SIGNAL**. Phase A passed; Phase B stopped at the
required nonvacuity gate. The fixed settings, thresholds, original failures and
all earlier evidence are preserved. No repair, parameter search or later task ran.

## Phase A: preserved local baseline

Entry branch feature/two-band-workflow, HEAD 0103a9321a50e577ec3eb90f4445c40c26eda4fc.
All 35 dirty source/workflow paths staged for preservation matched exact bytes
in earlier immutable returns. The full {len((WORK/'before/status.txt').read_text(encoding='utf-8').splitlines())}-entry initial status and separate
staged/unstaged diffs are retained. Unrelated historical untracked artifacts were
left in place and unstaged. Large evidence was indexed, not duplicated into Git.

Maintenance branch: maintenance/verified-baseline-t009. Baseline commit:
{baseline['commit']}. Annotated local tag: {baseline['tag']}.
Research branch: research/nonlinear-orbital-magnetization, created from that exact
commit. Git operations were local only: no push, merge, rewrite, reset or cleanup.
The final git_map.json records the scoped commit sequence and exact final HEAD.

Four existing saved-evidence smoke tests passed without solves, fitting or old
benchmark reruns. All 13,152 protected source/model/result/evidence bytes were
unchanged at the Phase A gate; final preservation audit is included separately.
The benchmark registry attributes review assertions to the supplied seed and
records missing original online reviews. It does not fabricate local acceptance.
QCNM remains blocked; T007R and all other failed intermediates remain preserved.

## Phase B: implemented, but nonzero calibration not established

The source/preparation derivation and contact audit preceded production labels.
The generic finite-lattice, magnetic-source and order-two density modules were
added without modifying existing scientific primitives. The existing nonzero
Liouvillian, complex trace, harmonics and freeze/provenance APIs are reused.
The zero-frequency guard is unchanged. A projected orbital-space solve plus
projector-idempotency blocks defines rho20. An independent entrywise eigenbasis
route uses the same source inputs but never the primary density.

Eight focused algebraic/API controls passed, including the irrelevant
same-occupation resonance case and the independent Sambe sign construction.
Both prescribed flakes, all three frequencies and all four polarizations ran:
24 primary cases. All 34 operator checks, 216 response checks and 162
symmetry/origin/basis/current checks passed. Each attempted matrix and diagnostic
is saved. The largest operator/entrywise moment discrepancy was
{maximum_route:.17g}. The largest total |kappa| was {largest:.17g}; the largest
circular |kappa| was {circular:.17g}. Both are far below the prescribed
1e-8*max(||m||_F,1) floor (1e-8 for these flakes). No case passes nonvacuity.

This is a negative calibration result. Agreement between the two perturbative
paths and exact-control residuals does not establish a useful nonzero observable
or a bulk identity. No diagnosis of the cancellation is asserted from extra
calculations. The current models and all failed-stage predictions are retained.

The independent finite-field Floquet reference and its fixed 36-solve schedule
are implemented. **Zero finite-field solves ran**: the prerequisite nonvacuity
gate failed. Only the Sambe matrix sign/Hermiticity control was executed; state
tracking, amplitude extrapolation and finite-field agreement remain unvalidated.
floquet_checks.csv therefore has a header and no measurement rows, with the
explicit reason in FLOQUET_NOT_RUN.json. A preservation-only prediction freeze
records nonvacuity_passed=false and authorizes_floquet=false; it is not a passed
stage freeze. No fabricated Floquet values are supplied.

## Budget and reproducibility

Phase A: {task['phase_seconds']['A']:.12f} s / 30. Phase B:
{task['phase_seconds']['B']:.12f} s / 170. Total task use:
{task['numerical_subprocess_seconds']:.12f} s / 200, including the failed command.
Cumulative use: {s['cumulative_numerical_subprocess_seconds']:.12f} / 1200 s;
remaining: {s['remaining_project_seconds']:.12f} s. No budget reset or increase.
Peak measured subprocess memory: {budget['peak_memory_bytes']} bytes, below the
advisory 2 GiB target. CPU, two numerical threads, one worker; no installs or agents.

See REPRODUCTION.md for the actually executed wrapper command and its expected
failed nonvacuity outcome, not an unexecuted claim of successful reproduction.
Exact argv/environment, Python/NumPy/SciPy/BLAS configuration, stdout/traceback,
source/configuration/model hashes, staged/committed diffs, immutable chronology,
ledger prefix verification and live state are included. Scientific source bytes
match the pre-calculation construction freeze. Packaging performs I/O and summary
of saved scalars only, with no new scientific calculations.

## Scope and stop

representation_kind=finite_sample_total; T=0, q=-1, hbar=1, no phenomenological
scattering, adiabatically continued occupied projector. No spin or atomic moment.
No geometry/tomography/regression/ML, final geometric source equation, bulk limit,
q2 response or revived semiclassical adapter entered this work.

Review the preserved zero-signal outcome and the source/model symmetries before
authorizing another calibration design. BULK_EXTENSION_OPEN_QUESTIONS.md remains
a proposal only; no further calculations, publication or next task are authorized.
'''
    (WORK/'report.md').write_text(report,encoding='utf-8')
    docs=ROOT/'docs/research/nlom/RESULT.md';docs.write_text(report,encoding='utf-8')
    agents=ROOT/'AGENTS.md'
    agents.write_text('## QGEOM_BASELINE_NLOM_T001 closed for review\n\n'
        'Phase A passed; baseline local tag baseline-ulrich-t009-validated binds\n'
        f'{baseline["commit"]}. Research branch is\n'
        'research/nonlinear-orbital-magnetization. Phase B stopped as\n'
        'INCONCLUSIVE_ZERO_SIGNAL: all 24 perturbative cases and 412 other checks\n'
        'passed, but largest |kappa|=3.7956528352459167e-19 is below the 1e-8\n'
        'nonvacuity floor. No finite-field Floquet solves or repairs ran. Preserve\n'
        'STOP, failed predictions and all prior evidence. Read docs/research/nlom/RESULT.md.\n'
        f'Task use {task["numerical_subprocess_seconds"]} s; cumulative {s["cumulative_numerical_subprocess_seconds"]}/1200.\n'
        'No rerun, new model, bulk calculation, push or next task is authorized.\n\n'+agents.read_text(encoding='utf-8'),encoding='utf-8')
    save(WORK/'return_preparation.json',dict(status='prepared_from_saved_evidence',utc=datetime.now(timezone.utc).isoformat()))
    print(json.dumps(metrics,indent=2))

def assemble():
    assert read(WORK/'preservation_final.json')['passed']
    assert read(ROOT/'workflow/state.json')['per_task_consumption'][TASK]['status']=='INCONCLUSIVE_ZERO_SIGNAL'
    OUT.mkdir(parents=True,exist_ok=False)
    for p in WORK.rglob('*'):
        if p.is_file():
            q=OUT/p.relative_to(WORK);q.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,q)
    shutil.copytree(INBOX,OUT/'handoff')
    for rel in ['AGENTS.md','workflow/state.json','workflow/budget_ledger.csv','configs/benchmarks/registry.json',
        'configs/QGEOM_BASELINE_NLOM_T001.json','scripts/prepare_nlom.py','scripts/nlom_admin.py','scripts/package_nlom.py',
        'scripts/run_framework_checks.py','scripts/run_support.py','docs/status/validated_benchmarks.md','docs/architecture.md']:
        q=OUT/'live'/rel;q.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(ROOT/rel,q)
    before=read(WORK/'before/git.json')['head'];baseline=read(WORK/'BASELINE_FREEZE.json')['commit']
    for rel in ['configs/benchmarks/registry.json','docs/status/validated_benchmarks.md','workflow/state.json','workflow/budget_ledger.csv']:
        p=OUT/'baseline_snapshot'/rel;p.parent.mkdir(parents=True,exist_ok=True)
        p.write_bytes(subprocess.check_output(['git','show',baseline+':'+rel],cwd=ROOT))
    assert digest(OUT/'baseline_snapshot/configs/benchmarks/registry.json')==read(WORK/'BASELINE_FREEZE.json')['registry_sha256']
    mapping=dict(entry=before,baseline=baseline,baseline_tag=read(WORK/'BASELINE_FREEZE.json')['tag'],
         branch=git('branch','--show-current').strip(),final_head=git('rev-parse','HEAD').strip(),
         commits=git('log','--reverse','--format=%H %s',before+'..HEAD').splitlines(),
         remote=git('remote','-v'),pushed=False)
    save(OUT/'git_map.json',mapping)
    (OUT/'git_after_status.txt').write_text(git('status','--porcelain=v1','--untracked-files=all'),encoding='utf-8')
    (OUT/'research_changes.patch').write_text(git('diff',baseline,'HEAD'),encoding='utf-8')
    (OUT/'full_task_committed.patch').write_text(git('diff',before,'HEAD'),encoding='utf-8')
    source={p.relative_to(OUT).as_posix():digest(p) for base in ['source_frozen','live'] for p in (OUT/base).rglob('*') if p.is_file()}
    save(OUT/'SOURCE_MANIFEST.json',source)
    manifest={p.relative_to(OUT).as_posix():dict(sha256=digest(p),bytes=p.stat().st_size) for p in OUT.rglob('*') if p.is_file()}
    save(OUT/'MANIFEST_SHA256.json',dict(excludes_self=True,files=manifest))
    archive=ROOT/'workflow/outbox'/f'{TASK}_return.zip'
    with zipfile.ZipFile(archive,'x',zipfile.ZIP_DEFLATED,compresslevel=6) as z:
        for p in OUT.rglob('*'):
            if p.is_file():z.write(p,p.relative_to(OUT).as_posix())
    with zipfile.ZipFile(archive) as z:
        assert z.testzip() is None
        for name,row in manifest.items():assert hashlib.sha256(z.read(name)).hexdigest()==row['sha256']
    assert archive.stat().st_size<=20*1024**2
    receipt=dict(path=str(archive),sha256=digest(archive),bytes=archive.stat().st_size,
                 files=len(manifest)+1,payload_hashes_verified=True,git_head=mapping['final_head'])
    save(WORK/'package_receipt.json',receipt);print(json.dumps(receipt,indent=2))

if __name__=='__main__':
    {'prepare':prepare_return,'assemble':assemble}[sys.argv[1]]()
