"""Package already saved replay evidence using standard-library I/O only."""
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
TASK='ULRICH_NLHE_T007S_CACHE_REPAIR'
WORK=ROOT/'workflow/work'/TASK
OUT=ROOT/'workflow/outbox'/TASK
ARCHIVE=OUT.with_name(TASK+'_return.zip')
INBOX=ROOT/'workflow/inbox'/TASK
OLD=ROOT/'workflow/outbox/ULRICH_NLHE_T007S'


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
    metrics=read(WORK/'metrics.json');assert metrics['status']=='CANDIDATE_FROZEN_ON_EXPOSED_DATA'
    assert (metrics['response_blocks'],metrics['response_blocks_passed'],metrics['response_values'])==(512,512,16384)
    assert metrics['refits']==metrics['searches']==metrics['new_physical_evaluations']==metrics['reserved_evaluations']==0
    assert (WORK/'STRUCTURED_CANDIDATE_FREEZE.json').is_file()
    assert not (ROOT/'workflow/work/ULRICH_NLHE_T007S_STRUCTURED_SPECTRAL/STRUCTURED_CANDIDATE_FREEZE.json').exists()
    protected=json.loads(gzip.decompress((WORK/'protected_evidence.json.gz').read_bytes()))
    for name,digest in protected.items():assert sha(ROOT/name)==digest,name
    hashes=read(WORK/'input_hashes.json');assert read(WORK/'input_hashes_after.json')==hashes
    for name,digest in hashes.items():assert sha(ROOT/name)==digest,name
    before=read(WORK/'before/workflow/state.json');state=read(ROOT/'workflow/state.json')
    for key,value in before['per_task_consumption'].items():assert state['per_task_consumption'][key]==value,key
    for key,value in before.items():
        if key.startswith('current_'):assert state[key]==value,key
    assert (ROOT/'workflow/budget_ledger.csv').read_bytes().startswith((WORK/'before/workflow/budget_ledger.csv').read_bytes())
    with (ROOT/'workflow/budget_ledger.csv').open(newline='',encoding='utf-8') as f:ledger=list(csv.DictReader(f))
    assert {r['command_id'] for r in ledger if r['status']=='STARTED'}<={r['command_id'] for r in ledger if r['status']!='STARTED'}
    runs=[r for r in ledger if r['task_id']==TASK and r['status']!='STARTED']
    assert len(runs)==2 and all(r['status']=='PASSED' for r in runs)
    elapsed=sum(float(r['elapsed_seconds']) for r in runs)
    assert state['cumulative_numerical_subprocess_seconds']==before['cumulative_numerical_subprocess_seconds']+elapsed
    metrics.update(scientific_test_control_seconds=elapsed,task_limit_seconds=12,per_command_limit_seconds=8,
        project_cumulative_seconds=state['cumulative_numerical_subprocess_seconds'],
        project_limit_seconds=900,project_remaining_seconds=state['remaining_project_seconds'],
        repair_cycles_consumed=0,no_more_execution_authorized=True,prospective=False,
        analytically_verified=False,exact_constants=False,git_push_performed=False,
        ai_usage='unavailable; subprocess timing is not AI usage')
    save(WORK/'metrics.json',metrics)
    save(WORK/'preservation_audit.json',dict(protected_files_verified=len(protected),prior_source_and_outbox_unchanged=True,
        original_T007S_work_unchanged=True,original_T007S_status_unchanged=True,original_STOP_preserved=True,
        prior_task_states_unchanged=True,ledger_prefix_preserved=True,unmatched_started_events=0,
        input_hashes_before_after_identical=True))
    save(WORK/'exposure_record.json',dict(task_id=TASK,information_regime='construction_informed_no_final_answer',
        train_ids=list(range(96)),exposed_development_ids=list(range(96,128)),reserved_closed_ids=list(range(128,160)),
        raw_files_read=256,response_blocks_replayed=512,new_physical_evaluations=0,refits=0,searches=0,
        reserved_predictions=0,reserved_raw_responses=0,reserved_diagnostics=0,prospective=False))
    save(WORK/'executed_commands.json',runs)
    commands='# Actually executed commands\n\nWorking directory: canonical repository root. Both commands used the installed Python 3.13 explicitly. These recorded commands are not permission to rerun the closed task; a fresh authorized replay must retain the original inputs and ledger.\n\n'
    for row in runs:
        command=read(WORK/row['attempt_id']/'command.json')
        commands+=f"## {row['attempt_id']}\n\nStatus: {row['status']}; accounted seconds: {row['elapsed_seconds']}.\n\n```powershell\n"
        commands+=f"& '{command['command'][0]}' -B scripts/run_framework_checks.py --task {TASK} --timeout {command['timeout_seconds']} {row['attempt_id']} "+' '.join(command['command'][2:])+'\n```\n\n'
    (WORK/'EXECUTED_COMMANDS.md').write_text(commands,encoding='utf-8')
    mapping='''# Cache schema and adapter mapping

The original stopped response adapter is preserved. The new accounted entry
point is `qgeom.benchmarks.ulrich_nlhe.cache_repair_run`, commands `controls`
and `replay`. Its loader accepts path, allowed point IDs, tensor shapes,
expected local IDs and file SHA-256. It never requests an aggregate cache.

For each point 0..127, load `groups/NNN/calibration_raw.npz` and
`groups/NNN/validation_raw.npz` from the T006 outbox with allow_pickle=False.
`raw`, `hall`, `ohmic` must be finite float64 (32,2,2,2); `local_indices`
must be integer shape (32,), unique and exactly the declared stage index set.
Calibration uses 0..31; validation uses 32..63. Map storage rows to that order
through local_indices, then select the corresponding base-feature rows.

Base feature keys are richardson_from_T004, fine_h0.0005, coarse_h0.001,
all float64 (64,11,2,2,2). Channel order, degrees and base_gap come from the
unchanged feature_reconstruction.json. Scalar weights are lambda**degrees
with lambda=(xi_plus-xi_minus)/base_gap. There is no coefficient adjustment.

response_predictions.npz layout:
- point_ids: (128,), IDs 0..127;
- stages: calibration, validation;
- components: yxx, xyy;
- local_indices: (128,2,32), aligned local row IDs;
- prediction, reference, fine_prediction: (128,2,2,32).

The 16,384 primary predictions are indexed by point, stage, component, local row.
The fine array is a separate diagnostic. The CSV contains one metric row per
32-row component block: 512 rows. Raw RMS refers to the norm of the saved Hall
target for the block, not to a new evaluation of the microscopic response.

Saved raw is independently passed through the unchanged project_quadratic_tensor.
Both Hall and Ohmic outputs match exactly; the declared consistency tolerance
was rtol=atol=1e-12. Primary response gates remain relative L2<=1e-8 for
target RMS>1e-10, otherwise absolute RMS<=1e-12.

All 256 cache hashes are in raw_cache_identities.json and bound into both
INPUT_MODEL_FREEZE.json and STRUCTURED_CANDIDATE_FREEZE.json. All 57 supplied
candidate artifacts are immutable, including eight model.json and eleven
predictions.npz files. The freeze also binds all result, raw-expression,
factor/search/source, coefficient-table and base-feature identities.
'''
    (WORK/'CACHE_SCHEMA_MAPPING.md').write_text(mapping,encoding='utf-8')
    with (WORK/'exposed_response_closure.csv').open(newline='',encoding='utf-8') as f:checks=list(csv.DictReader(f))
    nearzero=sum(r['gate']=='absolute_near_zero' for r in checks)
    report=f'''# {TASK} — return, version 1.0

**Status: CANDIDATE_FROZEN_ON_EXPOSED_DATA.** The cache repair and local replay
completed. All 512 response blocks pass the original gates, covering 16,384
predicted values from the existing 128 exposed spectra. A new
`STRUCTURED_CANDIDATE_FREEZE.json` was written only in this repair workspace.
The original T007S remains `NUMERICAL_IMPLEMENTATION_INCONCLUSIVE`, with its
STOP, missing-cache traceback and interpreter failure preserved.

## What changed

The original response stage expected nonexistent measured_tensors.npz. The new
task adapter reads the actual 256 T006 per-group cache files and aligns rows by
local_indices. It validates IDs before I/O, checks hash, dtype, shape and index
sets, then selects the corresponding cached feature rows. A small reusable
schema loader implements those checks. The existing stable evaluator, domain
checks, Hall projection and freeze/provenance helpers are reused unchanged.

The old stopped adapter source is deliberately retained to preserve its frozen
identity. `cache_repair_run` is the working replacement entry point. No generic
solver, factor compiler, coefficient, zero decision or old result was changed.

## Completed checks and results

| Check | Actual outcome |
|---|---|
| Provenance | 323 file identities verified before arrays/replay; two source archives matched supplied hashes. |
| Synthetic cache controls | All seven bundles passed: valid schemas/alignment; deliberate permutation; duplicate/missing/wrong shape; reserved ID before I/O; missing-file schema error with no physics fallback; failed validation prevents freeze; changed model prevents freeze. |
| Frozen-candidate replay | Eight stable models and three frozen zeros exactly reproduce saved predictions; relative/absolute discrepancies are zero. |
| Raw-cache schema | All 256 files pass; explicit storage and aligned local indices saved. |
| Saved raw projection | Recomputed Hall and Ohmic projections match saved tensors exactly. |
| Response closure | 512/512 blocks pass, both y;xx and x;yy and both 32-probe groups. |
| Immutable inputs after replay | Every input/model hash matches its before-replay value. |

Worst response relative L2: **{metrics['maximum_response_relative_l2']:.14g}**,
below 1e-8. Largest response absolute RMS:
{metrics['maximum_response_absolute_rms']:.14g}; largest absolute residual:
{metrics['maximum_response_absolute_residual']:.14g}. The CSV records target
RMS, relative/absolute errors, maximum residual, signed residual mean and the
exact gate for every block. There were {nearzero} near-zero blocks using the
RMS<=1e-10 / absolute-RMS<=1e-12 branch.

Fine-versus-Richardson sensitivity is recorded in geometry_sensitivity.csv and
the fine_prediction array. Its largest RMS is
{metrics['maximum_fine_richardson_sensitivity_rms']:.14g}. This remains a
discretization diagnostic, not a rigorous continuum bound; it did not alter
any primary threshold. No online audit decimal was used as a target.

## Scope and interpretation

The information regime remains construction_informed_no_final_answer, at fixed
T=0, Gamma=0.18, mu=0, q=0, pointwise source-defined Hall response and provisional
S8 unit-integral normalization. Candidate denominators/numerators and the
canonical basis are unchanged. No fit, search, numerical-zero retest, Kubo
evaluation, eigensolve, geometry generation or constant recognition occurred.

IDs 0..95 are TRAIN and 96..127 are already exposed DEVELOPMENT. This successful
replay completes an exposed-data check. It is not prospective validation,
analytical verification, exact constant recovery or proof of a general physical
identity. IDs 128..159 remain closed: no target, geometry, prediction or
diagnostic was accessed. No commit or push was made.

## Freeze and preservation

The new freeze binds every actual model.json, result.json, predictions.npz and
available raw_expression.json, the original raw declaration and factor/search/
source freezes, original coefficient table and feature metadata/base arrays,
all 256 raw cache hashes, repaired source/config hashes, response-check hash,
prediction hash, settings/domain and closed reserved IDs.

All {len(protected)} protected prior source/evidence files match their original
hashes, including the entire old T007S work directory and its return packet.
Previous task states and the full prior ledger prefix are unchanged. The live
state points additively to this task and its new candidate freeze.

## Reproduction and accounting

The actual commands are in EXECUTED_COMMANDS.md, with saved command.json,
result.json, versions.json and test_output.txt under controls-01 and replay-01.
Python 3.13.1, NumPy 2.2.2 and SciPy 1.15.3 were already installed; no installation
was performed. Source and minimal diff accompany the packet. Candidate-reference
files are byte copies, not refitted models. T006 raw arrays remain at the
canonical paths recorded by the verified cache manifest.

Both accounted subprocesses passed; no repair/retest cycle was consumed.
Task usage: **{elapsed:.12f} / 12 seconds**. Cumulative usage:
**{state['cumulative_numerical_subprocess_seconds']:.12f} / 900 seconds**.
Remaining cumulative allocation: {state['remaining_project_seconds']:.12f}
seconds. Each command had a 7-second timeout, within the 8-second cap; two
numerical threads and one worker were enforced. Memory measurements are in the
ledger. AI interaction usage is unavailable and is separate from these timings.
Packaging used only file I/O, saved scalar summaries and hashing.

The task is closed for review. No further symbolic search or prospective
verification is authorized.
'''
    (WORK/'report.md').write_text(report,encoding='utf-8')
    state['state_version']+=1;state['scientific_status']=metrics['status']
    state['latest_return_path']=f'workflow/outbox/{TASK}/report.md'
    state['per_task_consumption'][TASK].update(status=metrics['status'],remaining_seconds=12-elapsed,
        repair_cycles_consumed=0,no_further_execution_authorized=True)
    state['current_ulrich_cache_repair_task'].update(status=metrics['status'],summary=metrics,
        completed_utc=datetime.now(timezone.utc).isoformat(),return_path=state['latest_return_path'],
        packet_path=f'workflow/outbox/{TASK}_return.zip',stop_for_review=True)
    state['latest_ulrich_structured_candidate_freeze']=dict(task_id=TASK,
        path=f'workflow/outbox/{TASK}/STRUCTURED_CANDIDATE_FREEZE.json',
        sha256=sha(WORK/'STRUCTURED_CANDIDATE_FREEZE.json'),prospective=False,accepted_by_advisor=False)
    save(ROOT/'workflow/state.json',state)
    sources=['AGENTS.md','scripts/run_framework_checks.py','scripts/prepare_ulrich_cache_repair.py',
        'scripts/package_ulrich_cache_repair.py','src/qgeom/results/tensor_cache.py',
        'src/qgeom/benchmarks/ulrich_nlhe/cache_repair_run.py','tests/test_ulrich_cache_repair.py',
        'docs/ULRICH_NLHE_CACHE_REPAIR.md',f'configs/{TASK}.json']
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
    cfg=read(ROOT/'configs'/f'{TASK}.json')
    for name in cfg['candidate_file_sha256']:copy(OLD/name,OUT/'candidate_reference'/name)
    for name in ('SPECTRAL_FACTOR_FREEZE.json','SEARCH_SCHEDULE_FREEZE.json','SOURCE_FREEZE.json','RAW_CONSTRUCTION_DECLARATION.json'):
        copy(OLD/name,OUT/'candidate_reference'/name)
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
        assert json.loads(z.read('metrics.json'))['status']==metrics['status']
    retained=sum(p.stat().st_size for root in (WORK,OUT,INBOX) for p in root.rglob('*') if p.is_file())
    retained+=ARCHIVE.stat().st_size+sum((ROOT/p).stat().st_size for p in sources)
    assert ARCHIVE.stat().st_size<=10*1024**2 and retained<=25*1024**2,(ARCHIVE.stat().st_size,retained)
    validation=dict(task_id=TASK,archive=str(ARCHIVE),sha256=sha(ARCHIVE),bytes=ARCHIVE.stat().st_size,
        files=len(manifest)+1,retained_new_task_bytes=retained,crc_and_payload_hashes_passed=True,
        prior_evidence_preserved=True,ledger_append_only=True,status=metrics['status'])
    save(ARCHIVE.with_suffix('.validation.json'),validation);print(json.dumps(validation,indent=2))


if __name__=='__main__':main()
