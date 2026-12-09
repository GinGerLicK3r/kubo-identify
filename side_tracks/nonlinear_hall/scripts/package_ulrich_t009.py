"""T009 return: I/O, hashes, array headers and saved-result transcription only."""
import ast
import csv
from datetime import datetime, timezone
import difflib
import gzip
import hashlib
import json
from pathlib import Path
import shutil
import struct
import subprocess
import zipfile

ROOT=Path(__file__).resolve().parents[1]
TASK='ULRICH_NLHE_T009';WORK=ROOT/'workflow/work'/TASK;OUT=ROOT/'workflow/outbox'/TASK
ARCHIVE=OUT.with_name(TASK+'_return.zip');INBOX=ROOT/'workflow/inbox'/TASK
def read(p):return json.loads(p.read_text(encoding='utf-8'))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(p,v):
    p.parent.mkdir(parents=True,exist_ok=True);p.write_text(json.dumps(v,indent=2,allow_nan=False)+'\n',encoding='utf-8')
def copy(a,b):
    b.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(a,b)
def git(*args):return subprocess.check_output(['git',*args],cwd=ROOT).decode('utf-8')
def headers(p):
    output={}
    with zipfile.ZipFile(p) as z:
        for name in z.namelist():
            with z.open(name) as f:
                assert f.read(6)==b'\x93NUMPY'
                version=f.read(2)
                length=struct.unpack('<H' if version[0]==1 else '<I',f.read(2 if version[0]==1 else 4))[0]
                output[name]=ast.literal_eval(f.read(length).decode('latin1'))
    return output


def main():
    if OUT.exists() or ARCHIVE.exists():raise RuntimeError('Existing T009 return: inspect/reuse')
    cfg=read(ROOT/'configs'/f'{TASK}.json');m=read(WORK/'metrics.json');pre=read(WORK/'preflight.json')
    assert m['status']=='NEW_GEOMETRY_TRANSFER_PASS' and m['completed_batches']==cfg['batch_order']
    assert m['response_gate_rows']==m['passed_response_rows']==132 and m['target_predictions']==61632
    assert m['raw_scalar_components']==184896 and m['raw_vector_calls']==42
    assert m['refits']==m['searches']==m['tomography']==0
    protected=json.loads(gzip.decompress((WORK/'protected_evidence.json.gz').read_bytes()))
    for i,(name,digest) in enumerate(protected.items(),1):
        assert sha(ROOT/name)==digest,name
        if i%5000==0:print('Preserved snapshot files:',i,flush=True)
    inputs=read(WORK/'input_hashes.json');assert read(WORK/'input_hashes_after.json')==inputs
    for name,digest in inputs.items():assert sha(ROOT/name)==digest,name
    plan=read(WORK/'T009_GEOMETRY_PLAN_FREEZE.json')
    repair=read(WORK/'REPAIR_01_FREEZE.json')['payload']
    assert sha(WORK/'STOP.json')==repair['original_stop_sha256']
    assert sha(WORK/'T009_GEOMETRY_PLAN_FREEZE.json')==repair['original_plan_sha256']
    for name,digest in repair['repaired_source_hashes'].items():assert sha(ROOT/name)==digest,name
    for name,digest in repair['original_source_hashes'].items():
        p=WORK/'repair_01/before'/name
        assert sha(p if p.exists() else ROOT/name)==digest,name
    assert read(WORK/'repair_01/control.json')['passed']
    batch_results={}
    for name in cfg['batch_order']:
        directory=WORK/'batches'/name;record=read(directory/'COMPLETE.json');assert record['passed']
        for file,digest in record['hashes'].items():assert sha(directory/file)==digest,file
        batch_results[name]=record
    events=[json.loads(line) for line in (WORK/'exposure_events.jsonl').read_text(encoding='utf-8').splitlines()]
    for name in cfg['batch_order']:
        sequence=[e['event'] for e in events if e.get('batch')==name]
        assert sequence.index('geometry_exposure')<sequence.index('prediction_frozen')<sequence.index('raw_exposure')
        assert sequence.index('raw_exposure')<sequence.index('raw_call_start')<sequence.index('batch_completed')
    exposure=read(WORK/'exposure_register.json')
    assert exposure['completed_batches']==exposure['raw_exposed_batches']==cfg['batch_order'] and not exposure['closed_batches']
    before=read(WORK/'before/workflow/state.json');state=read(ROOT/'workflow/state.json')
    for key,value in before['per_task_consumption'].items():assert state['per_task_consumption'][key]==value,key
    for key,value in before.items():
        if key.startswith('current_') or key.startswith('latest_ulrich_'):assert state[key]==value,key
    assert (ROOT/'workflow/budget_ledger.csv').read_bytes().startswith((WORK/'before/workflow/budget_ledger.csv').read_bytes())
    with (ROOT/'workflow/budget_ledger.csv').open(newline='',encoding='utf-8') as f:ledger=list(csv.DictReader(f))
    assert {r['command_id'] for r in ledger if r['status']=='STARTED'}=={r['command_id'] for r in ledger if r['status']!='STARTED'}
    runs=[r for r in ledger if r['task_id']==TASK and r['status']!='STARTED']
    assert len(runs)==11 and sum(r['status']=='FAILED' for r in runs)==1
    elapsed=sum(float(r['elapsed_seconds']) for r in runs)
    assert elapsed==state['per_task_consumption'][TASK]['numerical_subprocess_seconds']
    assert state['cumulative_numerical_subprocess_seconds']==before['cumulative_numerical_subprocess_seconds']+elapsed
    assert elapsed<=180 and state['project_numerical_ceiling_seconds']==1200
    save(WORK/'ACCOUNTING.json',dict(task_id=TASK,task_seconds=elapsed,task_limit_seconds=180,command_limit_seconds=45,
        project_cumulative_seconds=state['cumulative_numerical_subprocess_seconds'],project_limit_seconds=1200,
        remaining_project_seconds=state['remaining_project_seconds'],commands=11,failed_commands=1,repair_cycles=1,
        budget_reset=False,threads=2,workers=1,ai_usage='Not available; subprocess timing is not AI usage'))
    save(WORK/'preservation_audit.json',dict(verified_snapshot_files=len(protected),
        snapshot_includes_new_model_file_created_during_administrative_preflight=True,
        prior_source_work_outboxes_and_failures_unchanged=True,all_86_input_identities_unchanged=True,
        original_T009_STOP_and_plan_unchanged=True,original_executed_code_preserved=True,
        original_shape_error_before_raw=True,prior_task_states_and_result_pointers_unchanged=True,
        ledger_prefix_preserved=True,unmatched_started_events=0,predictions_frozen_before_raw=True,
        protected_backend_and_candidate_unchanged=True))
    save(WORK/'array_metadata.json',{str(p.relative_to(WORK)).replace('\\','/'):headers(p) for p in WORK.rglob('*.npz')})
    save(WORK/'executed_commands.json',runs)
    commands='# Actually executed T009 commands\n\nWorking directory: `D:/Machine Learning And Quantum Geometry/quantum_geometry_discovery`.\n\nThese are the recorded reproduction commands, including the failed attempt. The task is now closed; rerunning exposed tests is not authorized. The single repair reuses the first batch geometry and preserves its old STOP and plan.\n\n'
    for row in runs:
        command=read(WORK/row['attempt_id']/'command.json')
        commands+=f"## {row['attempt_id']}\n\n{row['status']}; {row['elapsed_seconds']} accounted seconds.\n\n```powershell\n"
        commands+=f"& '{command['command'][0]}' -B scripts/run_framework_checks.py --task {TASK} --timeout {command['timeout_seconds']} {row['attempt_id']} "+' '.join(command['command'][2:])+'\n```\n\n'
    commands+='The administrative scripts prepare_ulrich_t009.py, repair_ulrich_t009_shape.py and package_ulrich_t009.py were also actually executed, outside scientific accounting, and perform only file I/O, provenance, state and budget bookkeeping. All eleven numerical commands retain command.json, result.json, test_output.txt and versions.json. No dependency installation occurred.\n'
    (WORK/'EXECUTED_COMMANDS.md').write_text(commands,encoding='utf-8')
    (WORK/'GENERIC_API_CHANGE_JUSTIFICATION.md').write_text('''# API reuse

No generic scientific API changed. The raw Kubo backend, Hall projection,
canonical grammar, projector geometry, band state and frozen-model evaluator
retain their protected hashes. The private normalization chain rule is inside
the new input-model adapter, with norm/derivative identities and direct finite
difference controls. It is not a new response or geometry formula.

The only generic runner change is a separate T009 authorization branch and
its one explicitly recorded implementation-repair exception. All old task
guards remain present. The inference adapter flattens arbitrary leading
coordinate axes for the unchanged one-dimensional-coordinate evaluator, then
restores them. No solver, factor registry, numerator or denominator changed.
''',encoding='utf-8')
    (WORK/'ARRAY_LAYOUT.md').write_text('''# Saved axes and provenance

local_jets.npz: H0 (3,32,2,2), J (3,32,2,2,2), K (3,32,2,2,2,2);
unscaled_J (3,32,2,4), unscaled_K (3,32,3,4). Axes are anchor, probe,
spatial derivative axes, matrix axes; unscaled coefficients end in Pauli order
I,x,y,z. Independent Hessian components were drawn in order xx,xy,yy.

Each batch's coordinates.npz saves k (P,2), row_ids (P,), grid_indices and
offsets (O,). Local P=32,O=1. Periodic P=N*N,O=3, ij mesh indexing. Grid rows
are flattened in C order; the four quadrants use original integer i,j.

features.npz saves primary/fine/coarse (P,11,2,2,2) Hall-projected tensors,
energies (P,2), H (P,2,2), J (P,2,2,2), K (P,2,2,2,2), k and local_indices.
The canonical channel order is fixed in the config. Primary=(4*fine-coarse)/3.
Periodic features at a fixed grid are shared only across the three constant
scalar center shifts; their projectors and Hamiltonian derivatives are unchanged.

predictions.npz saves energies (O,P,2), coefficients (O,P,11), prediction and
fine_prediction (O,P,2), offsets, row_ids and components ["yxx","xyy"].
raw_reference.npz saves raw,hall,ohmic (O,P,2,2,2), row_ids and offsets.
Last three tensor axes are output a,input b,input c. The two target components
are (1,0,0) and (0,1,1). Each independent raw call has separate START/DONE and
value arrays. raw_before_projection.npz retains the unprojected tensor.

response_errors.csv: 12 local half-bank rows; 24 full-grid periodic rows;
96 additional quadrant rows. Aggregate metrics count full grids once and
exclude duplicate quadrant contributions. Fine-primary sensitivity has one
row for every response block. Integrated diagnostics have one row per periodic
grid/offset/target; mesh_changes.csv compares the specified N64/N32 means and
RMS, without claiming integral convergence. array_metadata.json contains
the actual serialized array headers, read without scientific recalculation.

The exact original failure and its executed source are retained under
repair_01/before and STOP.json. REPAIR_01_FREEZE.json binds their hashes,
the unchanged original plan, corrected source and reusable first-batch files.
No raw evaluation occurred before the shape repair.
''',encoding='utf-8')
    report=make_report(m,pre,state,elapsed,batch_results)
    (WORK/'report.md').write_text(report,encoding='utf-8')
    (WORK/'REMAINING_QUESTIONS.md').write_text('''# Remaining review questions

- What further evidence or derivation would establish an exact identity and exact coefficients?
- Does the unchanged candidate transfer beyond these two periodic texture families?
- How should the provisional normalization be resolved?
- What happens at other Gamma or temperature, outside the fixed experiment?
- Are signed BZ integrals converged, and how do integrated/IBP representations compare?
- What rigorous continuum error follows beyond this finite-difference sensitivity?

No item authorizes further work. The new local jets and both periodic families
are exposed and cannot be reused as fresh tests of a subsequently tuned model.
''',encoding='utf-8')
    state['state_version']+=1;state['scientific_status']=m['status'];state['latest_return_path']=f'workflow/outbox/{TASK}/report.md'
    state['per_task_consumption'][TASK].update(status=m['status'],remaining_seconds=180-elapsed,no_further_execution_authorized=True)
    state['current_ulrich_geometry_task'].update(status=m['status'],summary=m,stop_for_review=True,
        completed_utc=datetime.now(timezone.utc).isoformat(),return_path=state['latest_return_path'],
        packet_path=f'workflow/outbox/{TASK}_return.zip',exposed_batches=cfg['batch_order'],next_task_authorized=False)
    state['latest_ulrich_new_geometry_result_freeze']=dict(task_id=TASK,
        path=f'workflow/outbox/{TASK}/T009_NEW_GEOMETRY_RESULT_FREEZE.json',
        sha256=sha(WORK/'T009_NEW_GEOMETRY_RESULT_FREEZE.json'),candidate=pre['candidate'],
        accepted_by_advisor=False,claims=cfg['claims'])
    save(ROOT/'workflow/state.json',state)
    sources=['AGENTS.md','scripts/run_framework_checks.py','scripts/prepare_ulrich_t009.py','scripts/repair_ulrich_t009_shape.py',
        'scripts/package_ulrich_t009.py','src/qgeom/benchmarks/ulrich_nlhe/geometry_transfer_models.py',
        'src/qgeom/benchmarks/ulrich_nlhe/geometry_transfer_run.py','tests/test_ulrich_geometry_transfer.py',
        'docs/ULRICH_NLHE_NEW_GEOMETRY.md',f'configs/{TASK}.json']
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
    for name in inputs:copy(ROOT/name,OUT/'input_reference'/name)
    for name in ('workflow/state.json','workflow/budget_ledger.csv','workflow/budget_amendments.jsonl','AGENTS.md'):
        copy(ROOT/name,OUT/'live'/name)
    manifest={str(p.relative_to(OUT)).replace('\\','/'):sha(p) for p in OUT.rglob('*') if p.is_file()}
    save(OUT/'MANIFEST_SHA256.json',manifest)
    with zipfile.ZipFile(ARCHIVE,'x',compression=zipfile.ZIP_DEFLATED,compresslevel=6) as z:
        for p in sorted(OUT.rglob('*')):
            if p.is_file():z.write(p,str(p.relative_to(OUT)).replace('\\','/'))
    with zipfile.ZipFile(ARCHIVE) as z:
        assert z.testzip() is None
        for name,digest in manifest.items():assert hashlib.sha256(z.read(name)).hexdigest()==digest,name
        assert TASK in z.read('report.md').decode('utf-8') and json.loads(z.read('metrics.json'))==m
        assert len(z.namelist())==len(manifest)+1
    retained=sum(p.stat().st_size for root in (WORK,OUT,INBOX) for p in root.rglob('*') if p.is_file())
    retained+=ARCHIVE.stat().st_size+sum((ROOT/p).stat().st_size for p in sources)
    assert ARCHIVE.stat().st_size<=60*1024**2 and retained<=160*1024**2
    validation=dict(task_id=TASK,archive=str(ARCHIVE),sha256=sha(ARCHIVE),bytes=ARCHIVE.stat().st_size,
        files=len(manifest)+1,retained_new_task_bytes=retained,crc_and_payload_hashes_passed=True,
        prior_evidence_preserved=True,ledger_append_only=True,status=m['status'])
    save(ARCHIVE.with_suffix('.validation.json'),validation);print(json.dumps(validation,indent=2))


def make_report(m,pre,state,elapsed,batches):
    batch_table='\n'.join(f"| {name} | {value['response_gate_rows']} | {value['maximum_relative_l2']} | PASS |" for name,value in batches.items())
    return f'''# ULRICH_NLHE_T009 — return, version 1.0

**Status: NEW_GEOMETRY_TRANSFER_PASS.** The unchanged candidate passed all
seven prescribed batches: 96 new local jets and two new periodic texture
families at both grids and all three scalar center shifts. All 132 response
gate rows passed, covering 61,632 distinct target predictions. Nonvacuity
passed for each of LOCAL, UG9_A and UG9_B and both targets.

## Results and scope

| Batch | Gate rows | Worst relative L2 | Result |
|---|---:|---:|---|
{batch_table}

The 132 rows comprise 12 local half-bank blocks, 24 full periodic grids and
96 quadrant guards. Aggregate metrics count each target value once:
relative L2 **{m['aggregate_relative_l2']}**, absolute RMS
**{m['aggregate_absolute_rms']}**. The maximum block absolute RMS is
{m['maximum_absolute_rms']}; largest absolute residual is
{m['maximum_absolute_residual']}. Maximum normalized tensor residual:
{m['maximum_tensor_normalized']}.

The response threshold stayed relative L2 <=1e-8 when raw Hall-target RMS
>1e-10, otherwise absolute RMS <=1e-12. The tensor threshold stayed 1e-12.
All actual block errors, sums of squares, signed means and gate branches are
saved. No failed block was discarded or hidden by a favorable aggregate.

Fine-minus-primary geometry sensitivity reached maximum block RMS
{m['maximum_geometry_sensitivity_rms']}. Primary always used the prescribed
Richardson combination with h=.001 and h/2=.0005. Sensitivity did not change
the gate or choose a different prediction. It is not a continuum certificate.
Equal-grid means, RMS/absolute contributions and N64-minus-N32 changes are
saved in integrated_diagnostics.csv and mesh_changes.csv; they are secondary
diagnostics, not evidence that signed material-response integrals converged.

This is prospective geometry transfer at fixed T=0, mu=0, Gamma=.18, q=0,
within the original spectral domain, using provisional S8 unit-integral
normalization. The two periodic families share the same dispersions and
offsets but have different projectors. The information regime remains
construction_informed_no_final_answer.

The result does not prove an arbitrary two-band theorem, exact rational
constants, arbitrary Gamma/T, resolved normalization, convergence of integrated
responses or equality with every integrated/asymptotic/IBP representation.
No published final formula was consulted.

## Implementation and tests

New code is limited to input-model adapters, task orchestration, focused
controls and budget wiring. The existing Kubo evaluator, full tensor Hall
projector, spectral-projector geometry, 19-template grammar and stable frozen
coefficient evaluator were reused without changes. The original eleven
canonical channels include all three prior numerical zeros. No fitting, search,
tomography, coefficient pruning, recognition or model substitution occurred.

Preflight verified 86 input identities, both supplied prior archive identities,
internal candidate/result freezes, selected models and the canonical basis.
No earlier T009 attempts or occurrences of the proposed geometry names/seed
were found in the searched live manifests. Old spectral IDs 0..159 were
already exposed; the experiment makes no claim that they are new holdouts.

The plan froze all config, code, seeds, sampling, identities and gates before
new geometry. One PCG64 stream generated exactly 96 new local jets in the
prescribed order; their unscaled draws and full H0/J/K arrays were frozen.
The new periodic models use analytic normalization derivatives and whole-model
shifts for geometric derivatives, not BZ array rolls or local Taylor surrogates.
Only constant scalar shifts share new structural arrays within a model/grid.

Twelve focused mock/import/runtime controls passed, including missing/mutated
model or plan rejection, blocking later batches after a scientific failure,
and fit/search/tomography rejection before the function body. The existing
T008 ID128 four-block replay passed without a new raw response. Model checks
saved 200 derivative/identity rows; fine-step derivative errors met 2e-7.
Primitive guards checked Hermiticity, eigenpair/projector reconstruction,
mixed derivatives, stencil gaps, metric/curvature symmetries and the frozen
canonical identities. Domain ranges are saved per batch.

For every batch predictions were frozen before the independent raw call.
The raw reference received only microscopic H/J/K; no candidate coefficients
or geometric tensors entered it. Exactly 42 vectorized calls produced 184,896
raw scalar components, with the six-component order and contact term intact.
All raw, Hall, Ohmic, coefficients and primary/fine/coarse features are saved.
See ARRAY_LAYOUT.md and actual array_metadata.json.

## Preserved implementation failure and single repair

The first LOCAL_anchor0 attempt failed with:
`ValueError: operands could not be broadcast together with shapes (1,64) (2,)`.
The frozen evaluator expects one-dimensional coordinate arrays, while the
new adapter initially passed offset/probe axes directly. This happened after
geometry and prediction exposure were recorded and before any raw call.

The single authorized repair flattens those leading axes for inference and
restores the output shape. Its focused control used only exposed ID128 and
passed. The first batch resumed from saved geometry; no random bank or features
were regenerated and no raw response was repeated. The original failure,
STOP.json, executed source, plan and elapsed time remain preserved. The
additive REPAIR_01_FREEZE.json binds both code versions and the saved geometry.
There were no scientific gate failures and no second implementation repair.

## Identity, reproduction and accounting

Candidate file SHA-256: `{pre['candidate']['file_sha256']}`.
Candidate payload SHA-256: `{pre['candidate']['payload_sha256']}`.
The candidate is unchanged. T009_NEW_GEOMETRY_RESULT_FREEZE.json separately
binds the plan, repair, local bank, batch completion/prediction/raw hashes
and result summaries. Every upstream input hash matches before and after.
Prior task states, STOPs, failures, source/evidence and result pointers are
preserved; the live state adds a new verification pointer.

Actual commands and saved stdout/results/versions accompany the return,
including the failed command. Python {pre['python'].split()[0]}, NumPy
{pre['versions']['numpy']} and SciPy {pre['versions']['scipy']} were installed
already. No dependency installation, subagent, external service, commit or
push was used. The archive includes changed source, the original failed
source, minimal diff, immutable model references and manifests.

The additive amendment raised the cumulative ceiling from 900 to 1200 seconds,
retaining the prior 890.0882997001592 seconds. Eleven scientific/test/control
commands consumed **{elapsed} / 180 seconds**, including one failed attempt.
Project cumulative use is **{state['cumulative_numerical_subprocess_seconds']}
/ 1200 seconds**, leaving **{state['remaining_project_seconds']} seconds**.
No command exceeded the 45-second cap; two numerical threads and one worker
were enforced. AI usage is unavailable and is separate from subprocess time.
Packaging used only I/O, hashing, array-header inspection, administrative budget
accounting and transcription of saved numerical summaries.

All prescribed new geometry is now exposed. The task is complete and stopped
for review. Remaining questions are listed separately; no next calculation,
refit, experiment or GitHub push is authorized.
'''


if __name__=='__main__':main()
