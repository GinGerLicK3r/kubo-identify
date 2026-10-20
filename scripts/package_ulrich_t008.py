"""Package saved T008 evidence: file I/O, hashing and transcription only."""
import csv
from datetime import datetime, timezone
import difflib
import gzip
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import zipfile

ROOT=Path(__file__).resolve().parents[1]
TASK='ULRICH_NLHE_T008'
WORK=ROOT/'workflow/work'/TASK
OUT=ROOT/'workflow/outbox'/TASK
ARCHIVE=OUT.with_name(TASK+'_return.zip')
INBOX=ROOT/'workflow/inbox'/TASK


def read(p):return json.loads(p.read_text(encoding='utf-8'))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(p,v):
    p.parent.mkdir(parents=True,exist_ok=True)
    p.write_text(json.dumps(v,indent=2,allow_nan=False)+'\n',encoding='utf-8')
def copy(a,b):
    b.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(a,b)
def git(*args):return subprocess.check_output(['git',*args],cwd=ROOT).decode('utf-8')


def main():
    if OUT.exists() or ARCHIVE.exists():raise RuntimeError('Existing packet: inspect/reuse')
    metrics=read(WORK/'metrics.json');assert metrics['status']=='PROSPECTIVE_SPECTRAL_PASS'
    assert (metrics['response_blocks'],metrics['blocks_passed'],metrics['target_values'])==(128,128,4096)
    assert metrics['raw_component_attempts']==24 and metrics['raw_scalar_component_attempts']==12288
    assert metrics['refits']==metrics['symbolic_searches']==metrics['tomography_fits']==metrics['new_geometry_generation']==0
    assert (WORK/'T008_PROSPECTIVE_RESULT_FREEZE.json').is_file()
    protected=json.loads(gzip.decompress((WORK/'protected_evidence.json.gz').read_bytes()))
    for i,(name,digest) in enumerate(protected.items(),1):
        assert sha(ROOT/name)==digest,name
        if i%5000==0:print('Preserved prior files:',i,flush=True)
    hashes=read(WORK/'input_hashes.json');assert read(WORK/'input_hashes_after.json')==hashes
    for name,digest in hashes.items():assert sha(ROOT/name)==digest,name
    frozen_sources=read(WORK/'SOURCE_FREEZE.json')['payload']['hashes']
    for name,digest in frozen_sources.items():assert sha(ROOT/name)==digest,name
    for i in range(4):
        directory=WORK/'batches'/f'{i:02d}'
        record=read(directory/'COMPLETE.json');assert record['passed']
        for name,digest in record['hashes'].items():assert sha(directory/name)==digest,name
    before=read(WORK/'before/workflow/state.json');state=read(ROOT/'workflow/state.json')
    for key,value in before['per_task_consumption'].items():assert state['per_task_consumption'][key]==value,key
    for key,value in before.items():
        if key.startswith('current_'):assert state[key]==value,key
    assert state['latest_ulrich_structured_candidate_freeze']==before['latest_ulrich_structured_candidate_freeze']
    assert (ROOT/'workflow/budget_ledger.csv').read_bytes().startswith((WORK/'before/workflow/budget_ledger.csv').read_bytes())
    with (ROOT/'workflow/budget_ledger.csv').open(newline='',encoding='utf-8') as f:ledger=list(csv.DictReader(f))
    assert {r['command_id'] for r in ledger if r['status']=='STARTED'}=={r['command_id'] for r in ledger if r['status']!='STARTED'}
    runs=[r for r in ledger if r['task_id']==TASK and r['status']!='STARTED']
    assert len(runs)==2 and all(r['status']=='PASSED' for r in runs)
    elapsed=sum(float(r['elapsed_seconds']) for r in runs)  # Administrative budget accounting only.
    assert state['cumulative_numerical_subprocess_seconds']==before['cumulative_numerical_subprocess_seconds']+elapsed
    assert elapsed<=15 and state['cumulative_numerical_subprocess_seconds']<=900
    exposure=read(WORK/'exposure_register.json')
    assert exposure['prediction_exposed_ids']==exposure['raw_exposed_ids']==exposure['completed_ids']==list(range(128,160))
    assert exposure['closed_ids']==[] and exposure['previously_exposed_ids']==[]
    # Check saved event ordering by IDs and file hashes; no scientific recalculation.
    events=[json.loads(line) for line in (WORK/'exposure_events.jsonl').read_text(encoding='utf-8').splitlines()]
    assert events[0]['event']=='verification_plan_frozen'
    for batch in read(ROOT/'configs'/f'{TASK}.json')['test']['batches']:
        names=[e['event'] for e in events if e.get('point_ids')==batch]
        assert names.index('prediction_exposure')<names.index('prediction_frozen')<names.index('raw_exposure')
        assert names.index('raw_exposure')<names.index('raw_component_started')<names.index('batch_compared')
    save(WORK/'preservation_audit.json',dict(protected_files_verified=len(protected),
        prior_source_and_outbox_unchanged=True,old_ulrich_work_unchanged=True,
        original_failures_and_STOPs_preserved=True,prior_task_states_unchanged=True,
        original_candidate_pointer_unchanged=True,ledger_prefix_preserved=True,unmatched_started_events=0,
        input_hashes_before_after_identical=True,executed_source_unchanged=True,
        completed_batch_hashes_match=True,prediction_freeze_precedes_raw_in_every_batch=True))
    save(WORK/'ACCOUNTING.json',dict(scientific_test_control_seconds=elapsed,task_limit_seconds=15,
        per_command_limit_seconds=8,project_cumulative_seconds=state['cumulative_numerical_subprocess_seconds'],
        project_limit_seconds=900,project_remaining_seconds=state['remaining_project_seconds'],
        repair_cycles_consumed=0,threads=2,workers=1,ai_usage='Unavailable; subprocess time is not AI usage',
        no_more_execution_authorized=True,commit_or_push=False))
    save(WORK/'executed_commands.json',runs)
    commands='# Actually executed T008 commands\n\nWorking directory: `D:/Machine Learning And Quantum Geometry/quantum_geometry_discovery`.\n\nThese commands were executed once, in this order, under the cumulative ledger. The closed task refuses repetition; these are the reproduction record, not authorization to reopen exposed spectra. Reuse saved outputs.\n\n'
    for row in runs:
        command=read(WORK/row['attempt_id']/'command.json')
        commands+=f"## {row['attempt_id']}\n\nStatus: {row['status']}; accounted seconds: {row['elapsed_seconds']}.\n\n```powershell\n"
        commands+=f"& '{command['command'][0]}' -B scripts/run_framework_checks.py --task {TASK} --timeout {command['timeout_seconds']} {row['attempt_id']} "+' '.join(command['command'][2:])+'\n```\n\n'
    commands+='The original command/result/versions/test output files are retained under prepare-01 and verify-01. Python 3.13.1, NumPy 2.2.2 and SciPy 1.15.3 were installed already. No dependencies were installed.\n'
    (WORK/'EXECUTED_COMMANDS.md').write_text(commands,encoding='utf-8')
    axes='''# Array and metric layout

Batch directories 00, 01, 02, 03 map respectively to point IDs 128..135,
136..143, 144..151, 152..159, all in original row order.

Each predictions.npz contains point_ids (8,), local_indices (64,), components
["yxx", "xyy"], coefficients (8,11), prediction (8,64,2) and fine_prediction
(8,64,2). Canonical channel order and homogeneity degrees are those in the plan
and original feature_reconstruction.json. Prediction axes are point, local jet,
component. Fine predictions use the same coefficient vectors.

Each raw_reference.npz contains point_ids (8,), local_indices (64,) and raw,
hall, ohmic, each float64 (8,64,2,2,2), with axes point, local jet, output a,
input b, input c. yxx=(1,0,0) and xyy=(0,1,1). Individual component archives
retain value (8,64), IDs and immediate call records. raw_tensor_before_projection
retains the full unprojected tensor before Hall decomposition.

response_errors.csv has 128 rows, one per point/component/half. Half 0 is
local IDs 0..31, half 1 is 32..63. raw_rms refers to the independent Hall target
RMS. Each row includes actual errors, signed residual mean, gate and result.
tensor_checks.csv has finite-output and four tensor-identity checks per point.
geometry_sensitivity.csv contains fine-minus-Richardson diagnostics; the primary
prediction is always Richardson and the gates are unchanged.

No aggregate array reconstruction is needed: the batch NPZs are the indexed
prediction and reference arrays required by the ticket. Upstream model/data
byte copies are under input_reference/ with their original repository paths.
The final freeze binds immutable CSVs and batch files. metrics.json is the
unaltered numerical summary from the accounted process; ACCOUNTING.json is the
subsequent administrative ledger summary.
'''
    (WORK/'ARRAY_LAYOUT.md').write_text(axes,encoding='utf-8')
    remaining='''# Remaining questions (no next task authorized)

- Does this unchanged numerical candidate transfer to new geometry families or periodic Hamiltonians?
- Does an exact analytical identity exist, including justified coefficients and constants?
- What changes with Gamma or temperature outside this fixed experiment?
- How should the outstanding normalization convention be resolved?
- What happens for converged Brillouin-zone integrals and integration-by-parts forms?
- What is the continuum error beyond the reported finite-difference sensitivity?

IDs 128..159 are now exposed. They cannot be reused as fresh holdouts. These
questions are review items only, not proposed calculations authorized here.
'''
    (WORK/'REMAINING_QUESTIONS.md').write_text(remaining,encoding='utf-8')
    pre=read(WORK/'preflight.json')
    report=f'''# {TASK} — return, version 1.0

**Status: PROSPECTIVE_SPECTRAL_PASS.** All 32 originally reserved spectra,
IDs 128..159, completed in the four prescribed batches. All 128 response
blocks pass, covering 4,096 target predictions on the existing 64-jet bank.
No failed numerical checks or implementation repairs occurred in T008.
The previously frozen candidate is unchanged; a separate
T008_PROSPECTIVE_RESULT_FREEZE.json records this verification.

## Actual results

| Quantity | Saved result |
|---|---|
| Worst block relative L2 | {metrics['maximum_relative_l2']} |
| Worst block absolute RMS | {metrics['maximum_absolute_rms']} |
| Largest absolute residual | {metrics['maximum_absolute_residual']} |
| Aggregate relative L2 | {metrics['aggregate_relative_l2']} |
| Aggregate absolute RMS | {metrics['aggregate_absolute_rms']} |
| Largest normalized tensor residual | {metrics['maximum_tensor_normalized']} |
| Largest fine-minus-Richardson block RMS | {metrics['maximum_geometry_sensitivity_rms']} |
| Raw evaluations | 24 vectorized calls; 12,288 scalar component values |
| Fit/search/tomography/new geometry counts | 0 / 0 / 0 / 0 |

The primary gate remains relative L2 <= 1e-8 for Hall-target RMS > 1e-10,
otherwise absolute RMS <= 1e-12. All point/component/half-bank errors and signed
residual means are preserved in response_errors.csv. Tensor checks retain
their 1e-12 normalized tolerance (absolute 1e-12 for negligible tensors).
The fine-versus-Richardson diagnostic is separate from acceptance and provides
no continuum certificate. No averaging of passing/failing blocks hid a failure.

## What was implemented and checked

A thin new reserved_spectra_run adapter and task wiring reuse the existing
stable factored model evaluator, domain guards, feature scaling, affine jets,
raw orbital backend and Hall/Ohmic projector. No physics or solver function
was rewritten. Old task guards and STOPs remain untouched.

Preflight verified 80 input identities, the supplied archive identities,
internal candidate/design/selection payloads and eight selected numerical
models plus three already-frozen zero channels. It checked original parameter
rows and reserved roles against T006's frozen design. Available live history
showed no earlier prediction or response for these reserved IDs; that history
and its hashes are saved in exposure_preflight.json.

The plan was frozen before reserved prediction or scaling. Seven mock cases
passed: absent/mutated model, candidate or plan, and wrong task authorization
all prevented the callback. The exposed-ID-0 saved-coefficient and four-block
reference replay passed without new physics. Previously passing cache-schema
tests were reused by hash against unchanged loader code.

For each fixed batch, prediction exposure was recorded, all eleven unchanged
coefficients evaluated, and predictions frozen before raw response evaluation.
The raw reference came independently from transformed original microscopic
jets and six ordered backend calls. It did not use candidate coefficients or
geometric features. All raw, Hall and Ohmic arrays, component call records and
prediction freezes are saved by batch. See ARRAY_LAYOUT.md.

## Identity, scope and preservation

Accepted candidate file SHA-256:
`{pre['candidate_file_sha256']}`.
Candidate internal payload SHA-256:
`{pre['candidate_payload_sha256']}`.
Both are unchanged. The exact INPUT_IDENTITIES.json is in handoff/;
input_hashes.json and input_hashes_after.json match. Candidate/model/data byte
copies accompany the packet under input_reference/.

This establishes prospective spectral transfer of this frozen
construction-informed numerical candidate at T=0, mu=0, Gamma=0.18, q=0,
in the original center/gap domain and existing 64-jet geometry bank. Units
remain e=hbar=kB=1 and normalization remains provisional S8 unit-integral.
The information regime is construction_informed_no_final_answer.

Neither half-bank is a new-geometry holdout. This result does not establish an
exact analytical identity, arbitrary Gamma/T, new periodic-Hamiltonian
generalization, resolved full normalization, converged integrated response,
or the paper's final integrated/IBP expression. No source answer was consulted,
constant recognized, coefficient adjusted or point substituted.

All {len(protected)} protected prior source/evidence files retain their hashes.
All prior task states, original failed checks and STOPs, the old candidate
pointer, and the complete earlier ledger prefix are preserved. No commit or
push was made. IDs 128..159 are now exposed, with no reserved IDs left closed
in this original spectral design. The live state adds a separate prospective
result pointer; it does not replace the candidate.

## Execution and resources

The two actually executed commands are in EXECUTED_COMMANDS.md. Their command,
result, stdout/test output and versions files are under prepare-01 and
verify-01. Source files and changes.patch are included. The numerical source
freeze is unchanged after execution. Python {pre['python'].split()[0]},
NumPy {pre['versions']['numpy']} and SciPy {pre['versions']['scipy']} were
already available; no installation was performed.

Task numerical/test/control use: **{elapsed} / 15 seconds**.
Cumulative project use: **{state['cumulative_numerical_subprocess_seconds']} / 900 seconds**.
Remaining cumulative budget: **{state['remaining_project_seconds']} seconds**.
Both commands used a 7-second timeout, within the 8-second cap, two numerical
threads and one worker. No repair cycle was consumed. The budget was never
reset. AI usage is unavailable and is not inferred from subprocess timings.
Packaging used only file I/O, hashing, administrative accounting and
transcription of saved results; no new scientific diagnostics were computed.

The task is complete and stopped for review. See REMAINING_QUESTIONS.md.
No automatic next task, additional calculation, commit or push is authorized.
'''
    (WORK/'report.md').write_text(report,encoding='utf-8')
    state['state_version']+=1;state['scientific_status']=metrics['status']
    state['latest_return_path']=f'workflow/outbox/{TASK}/report.md'
    state['per_task_consumption'][TASK].update(status=metrics['status'],remaining_seconds=15-elapsed,
        repair_cycles_consumed=0,no_further_execution_authorized=True)
    state['current_ulrich_reserved_task'].update(status=metrics['status'],summary=metrics,
        completed_utc=datetime.now(timezone.utc).isoformat(),return_path=state['latest_return_path'],
        packet_path=f'workflow/outbox/{TASK}_return.zip',exposed_ids=exposure['completed_ids'],
        stop_for_review=True,next_task_authorized=False)
    state['latest_ulrich_prospective_result_freeze']=dict(task_id=TASK,
        path=f'workflow/outbox/{TASK}/T008_PROSPECTIVE_RESULT_FREEZE.json',
        sha256=sha(WORK/'T008_PROSPECTIVE_RESULT_FREEZE.json'),prospective=True,accepted_by_advisor=False,
        unchanged_candidate_file_sha256=pre['candidate_file_sha256'])
    save(ROOT/'workflow/state.json',state)
    sources=['AGENTS.md','scripts/run_framework_checks.py','scripts/prepare_ulrich_t008.py',
        'scripts/package_ulrich_t008.py','src/qgeom/benchmarks/ulrich_nlhe/reserved_spectra_run.py',
        'tests/test_ulrich_reserved_guard.py','docs/ULRICH_NLHE_RESERVED_SPECTRA.md',f'configs/{TASK}.json']
    save(WORK/'current_source_hashes.json',{p:sha(ROOT/p) for p in sources})
    diff=[]
    for name in sources:
        p=WORK/'before'/name
        old=p.read_text(encoding='utf-8').splitlines(keepends=True) if p.exists() else []
        new=(ROOT/name).read_text(encoding='utf-8').splitlines(keepends=True)
        diff.extend(difflib.unified_diff(old,new,fromfile='a/'+name if old else '/dev/null',tofile='b/'+name))
    (WORK/'changes.patch').write_text(''.join(diff),encoding='utf-8')
    save(WORK/'git_after.json',dict(head=git('rev-parse','HEAD').strip(),branch=git('branch','--show-current').strip(),
        status=git('status','--short'),commit_or_push=False))
    shutil.copytree(WORK,OUT)
    for name in sources:copy(ROOT/name,OUT/'current_source'/name)
    for p in INBOX.iterdir():
        if p.is_file():copy(p,OUT/'handoff'/p.name)
    for name in hashes:copy(ROOT/name,OUT/'input_reference'/name)
    for name in ('workflow/state.json','workflow/budget_ledger.csv','AGENTS.md'):
        copy(ROOT/name,OUT/'live'/name)
    manifest={str(p.relative_to(OUT)).replace('\\','/'):sha(p) for p in OUT.rglob('*') if p.is_file()}
    save(OUT/'MANIFEST_SHA256.json',manifest)
    with zipfile.ZipFile(ARCHIVE,'x',compression=zipfile.ZIP_DEFLATED,compresslevel=6) as z:
        for p in sorted(OUT.rglob('*')):
            if p.is_file():z.write(p,str(p.relative_to(OUT)).replace('\\','/'))
    with zipfile.ZipFile(ARCHIVE) as z:
        assert z.testzip() is None
        for name,digest in manifest.items():assert hashlib.sha256(z.read(name)).hexdigest()==digest,name
        assert TASK in z.read('report.md').decode('utf-8')
        assert len(z.namelist())==len(manifest)+1
        assert json.loads(z.read('metrics.json'))==metrics
    validation=dict(task_id=TASK,archive=str(ARCHIVE),sha256=sha(ARCHIVE),bytes=ARCHIVE.stat().st_size,
        files=len(manifest)+1,crc_and_payload_hashes_passed=True,
        prior_evidence_preserved=True,ledger_append_only=True,status=metrics['status'])
    save(ARCHIVE.with_suffix('.validation.json'),validation);print(json.dumps(validation,indent=2))


if __name__=='__main__':main()
