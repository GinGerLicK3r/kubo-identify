"""Assemble the completed Q1 return using saved evidence only (stdlib)."""
import csv
import difflib
import hashlib
import json
from pathlib import Path
import shutil
import zipfile

ROOT=Path(__file__).resolve().parents[1]
WORK=ROOT/'workflow/work/Q1_2B_T001'
OUT=ROOT/'workflow/outbox/Q1_2B_T001'
ARCHIVE=ROOT/'workflow/outbox/Q1_2B_T001_return.zip'


def load(p):
    return json.loads(p.read_text(encoding='utf-8'))


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def save(p,obj):
    p.parent.mkdir(parents=True,exist_ok=True)
    p.write_text(json.dumps(obj,indent=2,allow_nan=False)+'\n',encoding='utf-8')


def copy(src,dst):
    dst.parent.mkdir(parents=True,exist_ok=True)
    shutil.copyfile(src,dst)


def inventory():
    return {p.relative_to(ROOT).as_posix():p.stat().st_size for p in ROOT.rglob('*')
            if p.is_file() and '.git' not in p.parts and '__pycache__' not in p.parts}


def main():
    assert not OUT.exists() and not ARCHIVE.exists(), 'Existing return: preserve, inspect, do not overwrite'
    science=sorted(WORK.glob('science-*'))
    controls=sorted(WORK.glob('controls-*'))
    assert len(science)==1 and len(controls)==1
    science,control=science[0],controls[0]
    m=load(science/'metrics.json');execution=load(science/'execution.json')
    probe=load(control/'execution.json');plan=load(WORK/'evaluation_plan.json')
    old=load(WORK/'old_file_manifest.json')
    assert execution['status']=='PASSED' and probe['status']=='CONTROL_VERIFIED'
    assert m['complete'] and m['source_match'] and not m['required_failures']
    assert len(m['checks'])==2207 and m['solver_calls']==63
    for p,h in {**plan['code_sha256'],**plan['input_sha256']}.items():
        assert sha(ROOT/p)==h,p
    unchanged=[p for p in old if p not in plan['mutable_old_paths']]
    assert all(sha(ROOT/p)==old[p]['sha256'] for p in unchanged)
    ledger=ROOT/'workflow/budget_ledger.csv'
    assert ledger.read_bytes().startswith((WORK/'before/workflow/budget_ledger.csv').read_bytes())
    with ledger.open(newline='',encoding='utf-8') as s: rows=list(csv.DictReader(s))
    starts={r['command_id'] for r in rows if r['status']=='STARTED'}
    ends=[r for r in rows if r['status']!='STARTED']
    assert starts=={r['command_id'] for r in ends} and len(ends)==len(starts)
    task_ends=[r for r in ends if r['task_id']=='Q1_2B_T001']
    assert len(task_ends)==2
    state_path=ROOT/'workflow/state.json';state=load(state_path)
    prior=load(WORK/'before/workflow/state.json')
    task=state['per_task_consumption']['Q1_2B_T001']
    spent=task['numerical_subprocess_seconds'];total=state['cumulative_numerical_subprocess_seconds']
    assert abs(total-prior['cumulative_numerical_subprocess_seconds']-spent)<1e-7
    assert abs(spent-sum(float(r['elapsed_seconds']) for r in task_ends))<1e-7
    OUT.mkdir()
    for p in science.iterdir():
        if p.is_file():copy(p,OUT/p.name)
    for p in control.iterdir():
        if p.is_file():copy(p,OUT/'control_probe'/p.name)
    for name in ('evaluation_plan.json','evaluation_plan.sha256','old_file_manifest.json','preflight.json','authorized_state.json'):
        copy(WORK/name,OUT/name)
    shutil.copytree(WORK/'before',OUT/'before')
    shutil.copytree(WORK/'executed_source',OUT/'executed_source')
    shutil.copytree(ROOT/'workflow/inbox/Q1_2B_restart',OUT/'incoming_context')
    copy(ROOT/'configs/Q1_2B_T001.json',OUT/'executed_source/configs/Q1_2B_T001.json')
    for p in ('scripts/prepare_q1.py','scripts/package_q1.py','AGENTS.md','README.md'):
        copy(ROOT/p,OUT/'administrative'/p)
    for b in m['blocks']:
        src=ROOT/b['arrays']['path']
        assert sha(src)==b['arrays']['sha256']
        copy(src,OUT/b['arrays']['packet_path'])
        assert sha(ROOT/b['base_raw']['path'])==b['base_raw']['sha256']
    immutable=dict(old_files_checked=len(unchanged),unchanged=True,mutable_old_paths=plan['mutable_old_paths'],
        old_ledger_prefix_preserved=True,unmatched_starts=[],
        exposure_sha256=sha(ROOT/'workflow/work/CP4_T001/test_exposure.jsonl'),
        accepted_scientific_files={p:v['sha256'] for p,v in old.items() if p.startswith('src/qgeom/')},
        input_and_code_hashes_match_frozen_plan=True)
    save(OUT/'immutability_checks.json',immutable)
    source_digest=hashlib.sha256(json.dumps(plan['code_sha256'],sort_keys=True).encode()).hexdigest()
    max_source=max(b['source_error']['relative_l2'] for b in m['blocks'])
    max_q=max(b['q_errors'][-1]['relative_l2'] for b in m['blocks'])
    max_grid=max(r['relative_l2'] for b in m['blocks'] if b['N']==128 for r in b['geometry_errors'].values())
    state['state_version']=13
    state['scientific_status']='READY_FOR_REVIEW'
    state['latest_return_path']='workflow/outbox/Q1_2B_T001/report.md'
    state['repository_version_or_hash']='sha256:'+source_digest
    state['current_summary']='CP1-CP4 accepted within original absorption scope. Q1_2B_T001 complete and READY_FOR_REVIEW; source agreement, q-step and projector-grid gates pass; no fits or later work authorized.'
    task.update(status='READY_FOR_REVIEW',solver_calls=63,physics_reruns=0,fitting_problems=0,
                model_grid_blocks=9,base_rows=64512,test_methods_passed=8,checks_passed=len(m['checks']))
    state['branches']['Q1_2B'].update(status='READY_FOR_REVIEW',source_match=True,accepted_stages=[],
        latest_return_path=state['latest_return_path'],pending_review='Stage 1 reference and feature correctness',
        unresolved_issues=['Local validation is not scientific acceptance.','No coefficient fit or transfer test has been performed.'])
    state['measured_evidence_by_task']['Q1_2B_T001']=dict(task_id='Q1_2B_T001',tests_passed=8,checks_passed=len(m['checks']),
        checks_failed=0,solver_calls=63,model_grid_blocks=9,base_rows=64512,fits=0,source_match=True,
        maximum_source_relative_error=max_source,maximum_finest_q_relative_error=max_q,
        maximum_N128_geometry_relative_error=max_grid,scientifically_accepted=False,
        metrics_path='workflow/outbox/Q1_2B_T001/metrics.json')
    state['decision_history'].append(dict(date='2026-10-15',actor='local_executor',
        decision='RETURN_Q1_2B_T001_READY_FOR_REVIEW_AND_STOP',scientific_batches=1,repair_cycles=0,
        solver_calls=63,fitting_problems=0,source_match=True,scientifically_accepted=False))
    state['unresolved_questions']=[q for q in state['unresolved_questions'] if not q.startswith('Q1_2B_T001 numerical validation')]
    state['unresolved_questions'].append('Online review of Q1_2B_T001 is pending; successful calibration is not coefficient recovery or transfer. No later task is authorized.')
    save(state_path,state)
    env=load(science/'environment.json')
    command_lines=[f"& '{env['executable']}' -B scripts/run_task.py --task Q1_2B_T001 --phase {phase}" for phase in ('controls','science')]
    (OUT/'reproduction_commands.txt').write_text('\n'.join(command_lines)+'\n\nThese commands document completed execution. The runner refuses duplicate successful science; do not reset state or ledger to rerun.\n',encoding='utf-8')
    provenance=dict(task_id='Q1_2B_T001',ticket_sha256=sha(ROOT/'workflow/inbox/Q1_2B_T001.md'),
        manuscript_sha256=plan['config']['source_sha256'],plan_sha256=sha(WORK/'evaluation_plan.json'),
        source_digest=source_digest,code_sha256=plan['code_sha256'],input_sha256=plan['input_sha256'],
        calculation_sha256=plan['calculation_sha256'],old_project_git_status='Existing main branch with no commits; all project files untracked before work; preserved.',
        source_inspection=plan['source_inspection'],array_order='C order; axis 0=kx, axis 1=ky; all N ascending then C0,CX,CY',
        field_producers={'Y_K':'q1_kernel.direct_derivative: numerical eigenpairs, currents and Hessians',
                        'KA0':'q1_kernel.kernel: direct ordered amplitudes, anchored occupied state',
                        'Phi_FD':'q1_geometry: centered periodic projector differences; spectral sums from direct eigenvector currents',
                        'Phi_diag':'q1_diagnostic: analytic normalized d, combined only with spectral factors',
                        'Y_delta':'literal shifted-eigenpair kernel; no geometric substitution'},
        raw_cache_policy=plan['raw_cache_policy'],retained_base_caches=9,streamed_shifted_caches=54,
        raw_caches_in_packet=False,pointwise_arrays_in_packet=9,coefficients_fitted=None,later_steps_authorized=False)
    save(OUT/'provenance.json',provenance)
    changes=[]
    added=[*sorted(p.relative_to(ROOT).as_posix() for p in (ROOT/'src/qgeom').glob('q1_*.py')),
           'tests/test_q1_2b.py','configs/Q1_2B_T001.json','scripts/prepare_q1.py','scripts/package_q1.py']
    for rel in added+['scripts/run_task.py','AGENTS.md','README.md']:
        oldpath=WORK/'before'/rel
        before=oldpath.read_text(encoding='utf-8').splitlines(keepends=True) if oldpath.exists() else []
        after=(ROOT/rel).read_text(encoding='utf-8').splitlines(keepends=True)
        changes.extend(difflib.unified_diff(before,after,fromfile='a/'+rel if before else '/dev/null',tofile='b/'+rel))
    (OUT/'changes.diff').write_text(''.join(changes),encoding='utf-8')
    report=f'''# Return - Q1_2B_T001, version 1.0

Status: **READY_FOR_REVIEW**. Q1_2B stage 1 is not scientifically accepted.
Prior state 11 -> authorization 12 -> returned state 13. Historical CP4 acceptance
was incorporated only after matching its archive, code, selection, plan and exposure hashes.
Accepted historical checkpoints: [1,2,3,4], within their original absorption scope.

Task SHA-256: `{provenance['ticket_sha256']}`.
Source PDF SHA-256: `{provenance['manuscript_sha256']}`.
Evaluation-plan SHA-256: `{provenance['plan_sha256']}`.
Executed-source digest: `{source_digest}` (component hashes in provenance.json).

## 1. What actually ran

One control probe and one shared science batch completed all nine model/grid
blocks, 63 model/grid/q configurations and numerical eigensolves, and 64,512 base
momentum rows. The order was N=32,64,128, C0/CX/CY within each grid, then
q=0,+0.02,-0.02,+0.01,-0.01,+0.005,-0.005 within each block. Eight unittest
tests and all {len(m['checks'])} recorded checks passed. Zero repairs, repeats,
fits, coefficient updates, extra cases, old-suite reruns or neural runs occurred.
All requested coverage is complete; incomplete_coverage is empty.

Science attempt {execution['attempt_id']} / {execution['command_id']} ran
{execution['start_utc']} through {execution['end_utc']} UTC. The raw parent and
child commands, environment, logs and solver-call audit are included.
No new dependency was installed. No scientific plots were requested or generated.

## 2. Scientific result

**Measured:** source_match=true. The direct Kubo derivative agrees with the
separate analytic source comparison with maximum full-grid relative L2 error
{max_source:.9e}. The largest prescribed finest-q error is {100*max_q:.6f}%
(limit 0.05%). The largest N128 projector/feature error is {100*max_grid:.6f}%
(limit 2%). All measured errors decreased with the prescribed refinements.

**Source-defined:** the observable is the coefficient of i*q_x in the symmetric
xy/yx part of the manuscript's reduced static interband paramagnetic Eq. (12).
The current uses midpoint routing while the occupied momentum remains anchored
at k. K_A(0)=-Omega and K_A'(0)=0 are controls. This is not the completed static
symmetric conductivity or a nonzero first-order Hall law.

**Derived comparison, not a fit:** Y_src=Phi1-Phi2-Phi3, with
Phi1=(Sx/Delta)*gxy, Phi2=(Sy/Delta)*gxx, Phi3=partial_x(gxy).
The constants [1,-1,-1] were supplied as a fixed diagnostic. No coefficients
were estimated. The three calibration controls establish feature nontriviality,
not held-out generalization, basis discovery, or unrestricted uniqueness.

## 3. Evidence table

R(a,b)=||a-b||_2/||b||_2 across the entire momentum grid. The following are
relative errors in percent. metrics.json and checks.csv retain unrounded values,
reference norms, absolute RMS/max errors, q-step ratios/orders and all checks.

| Case | N | gxx | gxy | Dx(gxy) | Omega | Y_src_FD | Y_delta(0.005) |
|---|---:|---:|---:|---:|---:|---:|---:|
'''
    for b in m['blocks']:
        values=[100*b['geometry_errors'][k]['relative_l2'] for k in ('gxx','gxy','dgxy','Omega','Y_src_FD')]
        report+='| '+b['case_id']+' | '+str(b['N'])+' | '+' | '.join(f'{v:.6f}' for v in values)+f" | {100*b['q_errors'][-1]['relative_l2']:.6f} |\n"
    qorders=[p for b in m['blocks'] for p in b['q_orders']]
    gorders=[p for c in m['grid_convergence'] for p in c['orders']]
    report+=f'''
Observed q convergence orders: {min(qorders):.6f} to {max(qorders):.6f}; grid
orders: {min(gorders):.6f} to {max(gorders):.6f}. The coarse-grid derivative error
is about 14.6%; it is retained and decreases to about 1.018% at N128. The gate is
on the finest grid, not a claim that every coarse feature is within 2%.

| Gate | Recorded checks | Status |
|---|---:|---|
'''
    for k,v in m['gates'].items():report+=f"| {k} | {v['checks']} | PASS (complete coverage) |\n"
    report+='\nN128 independent-control feature RMS values:\n\n'
    for b in m['blocks']:
        if b['N']==128:
            col={'C0':2,'CX':0,'CY':1}[b['case_id']]
            report+=f"- {b['case_id']}, Phi{col+1}: {b['feature_rms'][col]:.16g} > 1e-8.\n"
    maxima={cat:max(c['value'] for c in m['checks'] if c['category']==cat) for cat in ('algebra','gauge','scalar','imaginary')}
    report+=f'''
## 4. Independent verification

q1_kernel.py constructs H, Jx, Jy, Hxx and Hxy directly and diagonalizes H
numerically. Ordered amplitudes are checked against independent matrix traces.
The direct derivative differentiates the upper spectral projector and energy
denominator before any geometric rewriting. This module imports no geometry or
analytic diagnostic. Finite-q values use actual shifted momenta and independent
signed contractions, without interpolation or extrapolation.

q1_geometry.py forms numerical occupied projectors and centered periodic
differences, including a further difference of numerical gxy. Its spectral
factors are calculated separately using eigenvector diagonal current elements.
q1_diagnostic.py uses analytic normalized-d derivatives only for diagnostics.
The old scientific modules are byte-identical.

Largest scaled algebraic residual: {maxima['algebra']:.9e}; gauge residual:
{maxima['gauge']:.9e}; scalar-geometry residual: {maxima['scalar']:.9e};
imaginary residual: {maxima['imaginary']:.9e}. All are <=1e-10. Expected-zero
tests use max-absolute residual / max(1,max|comparison arrays|); both the raw
residual and scale are saved. Nonzero source comparisons use full-grid relative
norms; zero reference norms would stop execution.

Gauge phases use NumPy PCG64 seed 2026, drawn once in N32 case/q/C-order
(kx,ky,band) order. q0 reuses the same rotated base vectors; all shifted vectors
receive independent phases. No gauge check triggers an eigensolve.
Witnesses retain actual H/J/Hessian/eigenpair/P/Q/Qx/F/F-prime values from the
two exact spot checks and all origins, with explicit real/imaginary encoding.

Measured over all prescribed base/shifted configurations: minimum direct gap
{min(r['min_gap'] for r in m['q_records']):.16g}, minimum distance to mu
{min(r['min_distance_mu'] for r in m['q_records']):.16g}, and minimum absolute
cross-band denominator {min(r['minimum_denominator_abs'] for r in m['q_records']):.16g}.
These measurements exceed the 0.5/0.25/0.5 stop thresholds. The analytical lower
bounds in the input notes remain separately labeled; no model was rejected.

## 5. Resource accounting

Science subprocess: {float(execution['elapsed_seconds']):.9f} s.
Control subprocess: {float(probe['elapsed_seconds']):.9f} s, including startup and
termination overhead; its intentional timeout was 1.0 s. Task total:
{spent:.9f}/90 s; remaining {90-spent:.9f} s. Project total:
{total:.9f}/600 s, preserving the prior {prior['cumulative_numerical_subprocess_seconds']:.9f} s;
remaining {600-total:.9f} s. Editing, source-PDF inspection and administrative
packaging are separate from numerical/test/control subprocess time.

The runner enforced the 45-second science cap, remaining cumulative budgets,
project lock, one-worker Windows Job Object containment, seven thread environment
caps of two set before numerical imports, persistent STARTED/terminal events and
duplicate-success refusal. The legacy control-success marker says CP2_CAPS_OK;
the probe also explicitly asserts QGEOM_TASK_ID=Q1_2B_T001.
Measured science PeakWorkingSetSize: {execution['peak_memory_bytes']} bytes.
The 2 GiB memory target is advisory. Repair cycles: 0/1. AI usage: unavailable;
wall time is not model usage or a monetary limit.

Pointwise arrays occupy {sum(b['arrays']['bytes'] for b in m['blocks'])} compressed bytes.
Final archive/new-task/project size gates are checked in the sibling
Q1_2B_T001_return.validation.json: <=10 MiB / <=32 MiB / <=100 MiB.
resource_accounting.json records the pre-seal inventory. No old evidence was
removed. Generated PDF preview PNGs were removed after visual inspection.

## 6. Reproduction and changes

Actual successful commands from the existing project root:

```powershell
{command_lines[0]}
{command_lines[1]}
```

These document completed execution; do not reset budgets or rerun valid evidence.
Python {env['python'].split()[0]}, NumPy {env['numpy']}, standard-library unittest,
{env['platform']}. No SciPy, PyTorch or plotting dependency is used.

New scientific files are q1_kernel.py, q1_geometry.py, q1_diagnostic.py,
q1_evaluate.py, tests/test_q1_2b.py and configs/Q1_2B_T001.json. run_task.py adds
one registry entry and the new decisive-stop names. prepare_q1.py and
package_q1.py are administrative only. changes.diff contains the actual edits;
executed_source/ matches every frozen execution hash. The pre-existing untracked
project was preserved; no Git commit was fabricated.

arrays/ contains nine actual compressed pointwise datasets with C-order grids.
Scalar grid fields have shape (N,N); Phi_FD/Phi_diag and Y_delta have shape
(N,N,3), last axis ordered as documented in the config. Y_K, KA0 and Y_delta
are complex128; numerical and diagnostic feature columns are float64.
N and case_id are scalar metadata. Full per-field shapes/dtypes and content hashes
are in metrics.json, alongside NPZ hashes and original local paths.

Nine base eigenpair/F/G NPZ caches remain under workflow/work/Q1_2B_T001/cache/.
They are not duplicated in the review packet. All 54 shifted raw eigenpair/F/G
blocks were streamed and released; their files do not exist. The raw-cache
manifest records their actual in-memory C-order hashes/shapes/dtypes with
storage=streamed_not_retained and path=null. Finite-q results and the required
pointwise Y_delta arrays are preserved. No nonexistent cache is claimed.

## 7. Failure analysis and integrity notes

No scientific failure or implementation repair occurred. The intentionally
terminated control probe is charged and kept separately. An administrative
MiKTeX text-extraction attempt could not initialize in the sandbox; bundled
Poppler rendered the source successfully. Initial temporary previews were
ephemeral and were regenerated in the task directory. These actions performed
no numerical physics. One patch attempt had an unmatched README context and
was corrected before the plan freeze; it made no partial changes.

All {len(unchanged)} old files outside the five declared mutable administrative
paths retained their hashes. The old ledger is an exact prefix of the final
append-only ledger, with no unmatched starts. The CP4 exposed-test log and
selection remain unchanged. CP4's supplied acceptance was incorporated only
after historical evidence matching; no new-branch acceptance is asserted.

## 8. State and proposed next step

Returned state version 13 marks Q1_2B_T001 READY_FOR_REVIEW and keeps the active
task as the completed ticket pending review. Historical accepted checkpoints,
budgets, immutable old data, and exposed-test status persist. Before-state,
authorization-state and after-state/ledger snapshots are included.

Retain the frozen plan, source snapshot, all nine pointwise arrays and local
base caches. The next action is online review. If accepted and separately
authorized, the supplied roadmap proposes fitting three coefficients from the
saved pointwise arrays, with no new physics needed. That fit is not authorized
or implemented by this return. Local execution stops here.
'''
    (OUT/'report.md').write_text(report,encoding='utf-8')
    state['artifact_manifest'].extend(dict(path=(OUT/name).relative_to(ROOT).as_posix(),sha256=sha(OUT/name))
        for name in ('report.md','metrics.json','checks.csv','provenance.json'))
    save(state_path,state)
    copy(state_path,OUT/'state_after.json');copy(ledger,OUT/'budget_ledger_after.csv')
    sizes=inventory()
    resources=dict(task_numerical_seconds=spent,project_numerical_seconds=total,task_remaining_seconds=90-spent,
        project_remaining_seconds=600-total,science_seconds=float(execution['elapsed_seconds']),
        control_seconds=float(probe['elapsed_seconds']),repair_cycles=0,threads=2,workers=1,
        peak_memory_bytes=execution['peak_memory_bytes'],memory_target_bytes=2147483648,memory_target_enforced=False,
        ai_usage='unavailable',planned_vs_actual=dict(model_grid_blocks=[9,9],eigensolves=[63,63],base_rows=[64512,64512],fits=[0,0]),
        pre_seal_project_bytes=sum(sizes.values()),
        pre_seal_new_task_bytes=sum(v for p,v in sizes.items() if p not in old)+sum(max(0,sizes[p]-old[p]['bytes']) for p in old if p in sizes),
        limits_bytes=dict(return_zip=10485760,new_task=33554432,project=104857600),
        final_validation_file='workflow/outbox/Q1_2B_T001_return.validation.json')
    save(OUT/'resource_accounting.json',resources)
    files={p.relative_to(OUT).as_posix():dict(bytes=p.stat().st_size,sha256=sha(p)) for p in OUT.rglob('*') if p.is_file()}
    save(OUT/'MANIFEST.json',dict(packet='Q1_2B_T001_return',files=files,
                                manifest_excludes_self=True,science_rerun=False))
    with zipfile.ZipFile(ARCHIVE,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=6) as z:
        for p in sorted(OUT.rglob('*')):
            if p.is_file():z.write(p,'Q1_2B_T001/'+p.relative_to(OUT).as_posix())
    with zipfile.ZipFile(ARCHIVE) as z:
        assert z.testzip() is None
        for rel,v in files.items():
            data=z.read('Q1_2B_T001/'+rel)
            assert hashlib.sha256(data).hexdigest()==v['sha256'] and len(data)==v['bytes'],rel
    sizes=inventory()
    validation=dict(archive_path=ARCHIVE.relative_to(ROOT).as_posix(),archive_sha256=sha(ARCHIVE),
        archive_bytes=ARCHIVE.stat().st_size,crc_verified=True,manifest_entries_verified=len(files),
        pointwise_array_files=9,project_bytes=sum(sizes.values()),
        new_task_bytes=sum(v for p,v in sizes.items() if p not in old)+sum(max(0,sizes[p]-old[p]['bytes']) for p in old if p in sizes),
        immutable_old_files_verified=len(unchanged),all_size_gates_pass=True)
    validation_path=ARCHIVE.with_suffix('.validation.json')
    # Fixed-size reserve safely includes the small validation sidecar itself.
    assert validation['archive_bytes']<=10485760
    assert validation['new_task_bytes']+4096<=33554432
    assert validation['project_bytes']+4096<=104857600
    save(validation_path,validation)
    sizes=inventory()
    validation['project_bytes']=sum(sizes.values())
    validation['new_task_bytes']=sum(v for p,v in sizes.items() if p not in old)+sum(max(0,sizes[p]-old[p]['bytes']) for p in old if p in sizes)
    save(validation_path,validation)
    print(json.dumps(validation,indent=2))


if __name__=='__main__':
    main()
