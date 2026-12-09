"""Report and package saved T003 arrays; standard-library I/O, no physics rerun."""
import csv
from datetime import datetime, timezone
import difflib
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import zipfile

ROOT=Path(__file__).resolve().parents[1]
TASK='ULRICH_NLHE_T003'
WORK=ROOT/'workflow/work'/TASK
OUT=ROOT/'workflow/outbox'/TASK


def read(p):return json.loads(Path(p).read_text(encoding='utf-8'))
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def save(p,v):
    p=Path(p);p.parent.mkdir(parents=True,exist_ok=True)
    p.write_text(json.dumps(v,indent=2,allow_nan=False)+'\n',encoding='utf-8')
def copy(a,b):
    b=Path(b);b.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(a,b)
def rows(p):
    with Path(p).open(newline='',encoding='utf-8') as f:return list(csv.DictReader(f))
def git(*args):return subprocess.check_output(['git',*args],cwd=ROOT,text=True,encoding='utf-8')


def main():
    OUT.mkdir(exist_ok=False)
    metrics=read(WORK/'metrics.json');classification=metrics['case_classifications'];status=metrics['status']
    assert len(metrics['cases'])==24 and len(classification)==4
    assert all(x['passed'] for x in metrics['checks'])
    assert all(c['numerical_gates_passed'] for c in classification)
    assert status=='INCONCLUSIVE_INTEGRATED_SIGNAL' and all(not c['resolved_nonzero'] for c in classification)
    preservation={}
    for name in ('protected_evidence.json','prior_source_hashes.json'):
        hashes=read(WORK/name)
        assert all(sha(ROOT/p)==h for p,h in hashes.items()),name
        preservation[name]=len(hashes)
    source=read(WORK/'source_manifest.json')
    assert all(sha(ROOT/p)==h for p,h in source.items())
    old=(WORK/'before/workflow/budget_ledger.csv').read_bytes();ledger=(ROOT/'workflow/budget_ledger.csv').read_bytes()
    assert ledger.startswith(old)
    accounting=rows(ROOT/'workflow/budget_ledger.csv')
    assert {r['command_id'] for r in accounting if r['status']=='STARTED'}=={r['command_id'] for r in accounting if r['status']!='STARTED'}
    commands=[r for r in accounting if r['task_id']==TASK and r['status']!='STARTED']
    assert len(commands)==8 and all(r['status']=='PASSED' for r in commands)
    seconds=sum(float(r['elapsed_seconds']) for r in commands)
    state=read(ROOT/'workflow/state.json');total=state['cumulative_numerical_subprocess_seconds']
    assert seconds==state['per_task_consumption'][TASK]['numerical_subprocess_seconds']
    assert abs(total-read(WORK/'PREFLIGHT.json')['cumulative_seconds']-seconds)<1e-9
    assert seconds<=125 and total<=900
    summaries=rows(WORK/'bz_mean_convergence.csv');spots=rows(WORK/'raw_tensor_spot_checks.csv')
    resolution=rows(WORK/'resolution_diagnostics.csv')
    summary=dict(task_id=TASK,version='1.0',status=status,checkpoint_accepted=False,
                 tests_passed=7,pipeline_checks_passed=len(metrics['checks']),spot_residuals=len(spots),
                 numerical_cases_passed=4,resolved_nonzero_cases=0,required_resolved_cases=1,
                 new_grid_cases=24,historical_grid_cases_reused=8,
                 maximum_full_tensor_spot_absolute_error=max(float(x['absolute_error']) for x in spots),
                 maximum_full_tensor_spot_relative_error=max(float(x['relative_error']) for x in spots),
                 maximum_mean_projection_absolute_error=max(x['absolute_error'] for x in metrics['checks'] if x['check']=='mean_linear_projection'),
                 minimum_gap=min(x['minimum'] for x in metrics['checks'] if x['check']=='minimum_direct_gap'),
                 all_new_arrays_finite=True,physics_check_failures=0,repairs_used=0,
                 scientific_test_seconds=seconds,task_limit_seconds=125,scientific_commands=8,
                 project_cumulative_seconds=total,project_ceiling_seconds=900,project_remaining_seconds=900-total,
                 case_classifications=classification,geometric_expression_claimed=False,
                 normalization='provisional_S8_unit_integral',finite_temperature_validated=False,
                 optional_UI_executed=False,new_final_holdouts=[],next_task_authorized=False,github_push_performed=False)
    decision=dict(task_id=TASK,status=status,all_four_quadrature_cases_passed=True,
                  at_least_one_resolved_integrated_signal=False,resolved_cases=0,required_resolved_cases=1,
                  checkpoint_accepted=False,reason='All four cases satisfy abs(I128)<=5*epsilon and are cancellation dominated under the frozen ticket rule.',
                  scientific_zero_integral_claim=False,criteria_changed=False,calculations_stopped=True)
    exposure=dict(task_id=TASK,models={'U1':'previously_exposed_calibration','U2':'previously_exposed_calibration'},
                  new_meshes=[32,48,64,96,128],additional_shifted_N96=[.5,.5],
                  historical_N12_N20_recomputed=False,UI_used=False,new_final_holdouts=[],
                  scope='T0, Gamma .18, same four mu conditions; no data for learning or selection')
    final_changes={}
    for key,value in [('active_task_id',TASK),('latest_return_path',f'workflow/outbox/{TASK}/report.md'),('scientific_status',status)]:
        if state.get(key)!=value:final_changes[key]=dict(before=state.get(key),after=value)
        state[key]=value
    pointer_record=dict(utc=datetime.now(timezone.utc).isoformat(),reason='Complete T003 and point to its actual return; keep all previous task records.',changes=final_changes)
    state['workflow_pointer_history'].append(pointer_record)
    state['state_version']+=1
    state['per_task_consumption'][TASK].update(status=status,repair_cycles_consumed=0)
    state['current_ulrich_bz_task'].update(status=status,completed_utc=pointer_record['utc'],
        scientific_seconds=seconds,scientific_commands=8,repair_cycles_used=0,scientific_acceptance=False,
        checkpoint_accepted=False,return_path=f'workflow/outbox/{TASK}/report.md',packet_path=f'workflow/outbox/{TASK}_return.zip',
        freeze_path=f'workflow/work/{TASK}/T003_DESIGN_FREEZE.json',freeze_sha256=sha(WORK/'T003_DESIGN_FREEZE.json'),summary=summary)
    state['ulrich_bz_exposure_register']=exposure
    save(ROOT/'workflow/state.json',state)
    save(WORK/'CHECKPOINT_DECISION.json',decision)
    save(OUT/'summary_metrics.json',summary);save(OUT/'exposure_register.json',exposure)
    save(OUT/'pointer_reconciliation_final.json',pointer_record)
    save(OUT/'preservation_audit.json',dict(preserved_counts=preservation,all_prior_output_and_source_hashes_match=True,
        frozen_T003_sources_match=True,old_ledger_prefix_unchanged=True,old_ledger_prefix_bytes=len(old),
        old_ledger_prefix_sha256=hashlib.sha256(old).hexdigest(),all_STARTED_events_reconciled=True,
        old_state_snapshots_unchanged=True))

    def value(model,mu,n,shift=0):
        return next(r for r in summaries if r['model']==model and float(r['mu'])==mu and int(r['N'])==n and float(r['shift_x'])==shift)
    conditions=[('U1',-2.9),('U1',-3.35),('U2',-3.05),('U2',-3.5)]
    sequence_lines=['| Mesh | U1, mu=-2.90 | U1, mu=-3.35 | U2, mu=-3.05 | U2, mu=-3.50 |','|---|---:|---:|---:|---:|']
    for n,shift in [(12,0),(20,0),(32,0),(48,0),(64,0),(96,0),(128,0),(96,.5)]:
        label=f'N{n}'+(' shifted' if shift else (' (reused)' if n in (12,20) else ''))
        sequence_lines.append('| '+label+' | '+' | '.join(f"{float(value(name,mu,n,shift)['mean_hall']):+.12g}" for name,mu in conditions)+' |')
    sequence_table='\n'.join(sequence_lines)
    gate_lines=['| Case | I128 | R128 | epsilon | abs(I128-I96) | shifted N96 drift | abs(I128)/(5 epsilon) |','|---|---:|---:|---:|---:|---:|---:|']
    for c in classification:
        gate_lines.append(f"| {c['model']}, {c['mu']} | {c['I128']:+.10g} | {c['R128']:.9g} | {c['epsilon']:.9g} | {c['drift_128_96']:.6g} | {c['shift_drift']:.6g} | {abs(c['I128'])/(5*c['epsilon']):.6g} |")
    gate_table='\n'.join(gate_lines)
    cancellation_lines=['| Case at N128 | Positive contribution | Negative contribution | Cancellation index |','|---|---:|---:|---:|']
    for name,mu in conditions:
        r=value(name,mu,128)
        cancellation_lines.append(f"| {name}, {mu} | {float(r['positive_hall']):+.10g} | {float(r['negative_hall']):+.10g} | {float(r['cancellation_index']):.9g} |")

    report=f'''# ULRICH_NLHE_T003 v1.0 — BZ convergence return

**Status: {status}.** All four exposed cases pass both prescribed quadrature
gates. None passes the separately frozen resolved-integrated-signal criterion;
all four are **CONVERGED_CANCELLATION_DOMINATED**. The checkpoint's requirement
of at least one resolved case is unmet. This is not a claim that the integrals
are zero. Execution and tests passed, while scientific checkpoint acceptance
remains false. No geometric-discovery task was started.

## Scope and unchanged source

The exact T001/T002 U1/U2 models and four chemical potentials were retained at
T=0, Gamma=0.18, q=0, e=hbar=kB=1. The accepted `NonlinearDCGreenFunction`
evaluated y;xx and x;xy including both source orderings and their Hxx/Hxy contact.
No physics in that evaluator, the models or the full tensor projector changed.
The pointwise Hall label is (2/3)*(yxx-xxy), evaluated before its arithmetic BZ
mean on [-pi,pi)^2. No extra (2pi)^2 or equal-input 1/2 factor is applied.

The **provisional S8 unit-integral spectral normalization** remains conditional:
the apparent main-text/S1 pi^2 discrepancy is unresolved. Constant phenomenological
broadening, no vertex corrections and T=0 are the retained regime. No final
geometric Hall expression was read, implemented or used as a reference.

T003 had no prior attempt. The complete T002 return manifest and unchanged
source/config/cache identities were verified first. Its eight N12/N20 means
are included verbatim; no old Kubo grid was rerun. Optional UI N64 was omitted
prospectively. No new Hamiltonian family or final holdout was opened.

## Frozen design and implemented code

`T003_DESIGN_FREEZE.json` contains exact configurations, model parameters,
mesh schedule/offsets, four local N64 index pairs, code/input identities,
resource counters, thresholds, reduction order and exposure roles. It was saved
before the first new physical sample. File SHA256:
`{sha(WORK/'T003_DESIGN_FREEZE.json')}`.

The generic `qgeom.validation.bz_convergence` module accepts precomputed real
scalar arrays and square-mesh metadata. It validates shapes/finiteness, reports
mean/RMS/extrema, signed contributions and cancellation, and separates numerical
agreement from resolved signal. It imports only NumPy and dataclasses; it has
no benchmark, geometry, Hall or regression dependency. Its periodic mesh helper
implements fractional-cell offsets.

`qgeom.benchmarks.ulrich_nlhe.bz_convergence_run` is the thin adapter. It uses
the unchanged raw component evaluator, model grid and full-tensor projector.
Fixed C-order blocks of at most 4096 points are atomically saved with source/
design/config/model/mu/gamma/T/N/shift/index-bound identities. Completed chunks
are concatenated in order; full scalar grids use deterministic NumPy float64
reductions. There was no interruption or successful-chunk rerun. Each of 24 new
grid cases has saved yxx/xxy/Hall arrays. All 52 chunk metadata records are
included; their redundant chunk arrays remain in the local work directory.

## Complete signed Hall-mean sequence

{sequence_table}

All four historical N12/N20 sequences changed sign. In the new sequence,
U2 at mu=-3.05 also changes from negative at N32 to positive at N48. All four
N64/N96/N128 sequences have a consistent sign. Coarse sign changes are retained
and are not treated as new physics or as a failure by themselves.

## Frozen numerical and signal gates

epsilon = max(0.01*abs(I128), 0.001*R128, 1e-10). Both abs(I128-I96) and the
separately reported shifted/unshifted N96 difference must be <= epsilon. A
resolved nonzero value additionally requires abs(I128)>5*epsilon and stable
N64/N96/N128 sign. No shifted/unshifted average was formed.

{gate_table}

All eight quadrature inequalities pass; the RMS term determines epsilon in
every case. Every final-column ratio is <=1, so all four classifications are
CONVERGED_CANCELLATION_DOMINATED. **Zero of the required minimum one resolved
cases** means checkpoint acceptance fails its signal requirement. Small measured
grid differences do not override the ticket's conservative signal floor. The
gate and thresholds were not revised after seeing these data.

The signed contributions use all N^2 points as the common denominator:

{chr(10).join(cancellation_lines)}

The cancellation index is mean(abs(Hall))/max(abs(mean(Hall)),1e-15). Large
cancellation is a numerical sensitivity diagnostic; no new microscopic
mechanism or exact vanishing theorem is inferred. Adjacent changes and their
ratios are saved in `bz_grid_gate.csv`; no Richardson extrapolation or assumed
convergence order was used.

## Independent controls, tests and resolution context

Seven focused tests passed: analytic periodic means/RMS, half-cell shifts and
aliasing, signed cancellation, invalid-input guards, classifications/sign rules,
serialization/import boundary, and the predeclared local tensor control.
The frozen N64 U1 mu=-2.9 indices were (7,11), (17,29), (33,41), (53,59).
Four two-component/full-projector comparisons, four Hxy/Hyx comparisons and
eight direct raw xy/yx exchange comparisons passed. Their maximum absolute
residual is {summary['maximum_full_tensor_spot_absolute_error']:.9g} and maximum
relative residual is {summary['maximum_full_tensor_spot_relative_error']:.9g}.
The previously accepted constant-unitary/common-energy-shift evidence was
hash-verified and reused, not rerun.

All {summary['pipeline_checks_passed']} pipeline checks passed. Every new
saved scalar array has finite fraction 1. Reopened saved arrays satisfy the
pointwise two-component identity exactly; the largest integrated linearity
residual is {summary['maximum_mean_projection_absolute_error']:.9g}, below 1e-11.
The saved N64 grid agrees with the separately full-projected spot tensor to
8.67361738e-19 absolute. Minimum sampled direct gap is {summary['minimum_gap']:.9g},
above 1. No independent physics/vertex check failed, and no repair was needed.

`resolution_diagnostics.csv` records Delta k=2pi/N, the maximum band-gradient
magnitude and max|grad E|*Delta k/Gamma for every case/mesh. The gradient is the
diagonal expectation of the model's accepted analytic dH/dk in its eigenbasis,
using the existing diagonalization API. No geometric feature is constructed.
This diagnostic ranges from
{min(float(r['velocity_displacement_over_gamma']) for r in resolution):.9g} to
{max(float(r['velocity_displacement_over_gamma']) for r in resolution):.9g} over
the new meshes. It is not an additional gate or convergence proof.

## Limits and checkpoint decision

The prescribed quadrature-credibility criteria pass on these four fixed
exposed cases. The signal-interpretability gate does not. This return does not
establish a resolved nonzero integrated Hall coefficient under that rule, a
universal continuum result, a clean-limit expansion or a geometric formula.
BZ integration also does not select a unique local geometric integrand among
integration-by-parts equivalents.

T001's finite-T GL96/GL128 check remains failed (relative error 0.6620693642,
absolute error 26.71978180); no finite-T calculation or repair occurred here.
No model, chemical potential, broadening, grid schedule or acceptance threshold
was changed to improve the outcome. Geometry, tomography, regression, neural
training, symbolic search, new holdouts and source-answer comparison were not
performed. `CHECKPOINT_DECISION.json` records the unmet signal gate explicitly.

## State, provenance and accounting

Top-level active_task_id was prospectively reconciled from MITS_DC_T003R3 to
ULRICH_NLHE_T003. latest_return_path first moved from the stale Mitscherling
report to the latest completed T002 report, then to this completed return.
scientific_status now reflects this inconclusive result. Exact before/after
values are logged in the pointer records and live workflow_pointer_history.
All previous per-task records and old state snapshots remain intact.

All {preservation['protected_evidence.json']} prior output files and
{preservation['prior_source_hashes.json']} preexisting qgeom source files are
hash-preserved. All {len(source)} frozen execution sources/config/plan files
match. The old {len(old)} ledger bytes remain an unchanged prefix; all STARTED
events have terminal records. All eight subprocesses returned success; their
process status is distinct from the inconclusive scientific checkpoint result.

Task consumption: **{seconds:.12f}/125 scientific/test seconds** in eight
commands, maximum {max(float(c['elapsed_seconds']) for c in commands):.12f}
seconds per command against a 35-second cap, zero repair cycles. Project
cumulative consumption: **{total:.12f}/900 seconds**; remaining
**{900-total:.12f} seconds**. CPU only, two numerical thread limits, one worker.
Python 3.13.1, NumPy 2.2.2 and SciPy 1.15.3 were already available. No dependency
install, subagent, paid API, GPU, commit, push or merge occurred. Filesystem
packaging/static inspection is outside the defined numerical subprocess ledger.

The return contains the report, all required CSVs, full grid arrays, machine
metrics/decision, immutable freeze, code/diff, successful test output, exact
executed commands, versions, Git state, cache/source provenance, exposure
registry, pointer reconciliation, updated state and ledger, and SHA256 manifest.
Completed-source guards intentionally block automatic replay of this checkpoint.

## One proposed next task — not executed

Seek review of a separately bounded cancellation and absolute-error audit,
starting from these saved arrays, to determine what evidence would justify
interpreting a nonzero integrated coefficient. Any new signal criterion must
be independently justified and authorized prospectively; T003 remains
inconclusive under its original rule. No geometric tomography is authorized.
'''
    (OUT/'report.md').write_text(report,encoding='utf-8')
    doc=f'''# Ulrich nonlinear Hall BZ convergence — T003

**ULRICH_NLHE_T003 v1.0: {status}.** All four fixed U1/U2 cases passed the
prescribed N96/N128 refinement and shifted-N96 gates. None meets the separate
resolved-nonzero criterion: abs(I128)>5*max(0.01*abs(I128),0.001*R128,1e-10).
All four are CONVERGED_CANCELLATION_DOMINATED. This does not assert zero response.

{gate_table}

The unchanged T=0, Gamma=.18 raw Green-function backend and full-tensor projector
were used. The exact N12/N20 evidence was reused. Only N32/48/64/96/128 and
half-cell shifted N96 were newly evaluated; no model or threshold tuning occurred.
The generic scalar diagnostic lives in `validation/bz_convergence.py`, with the
bounded adapter in `benchmarks/ulrich_nlhe/bz_convergence_run.py`.

Seven tests, 16 spot residuals and {summary['pipeline_checks_passed']} pipeline checks passed. The
largest full-projector spot absolute error is {summary['maximum_full_tensor_spot_absolute_error']:.6g}.
All arrays are finite and minimum gap is {summary['minimum_gap']:.6g}. All N64/N96/N128
signs are stable, but coarse sign flips and large cancellation remain in the record.
No numerical refinement is interpreted as a universal convergence proof.

The provisional S8 normalization discrepancy and failed T001 finite-T quadrature
remain unresolved. No geometry, learning, symbolic search, new final holdouts or
GitHub push occurred. Stale active-task/latest-return pointers were reconciled
with history, preserving earlier task states, outputs and the ledger prefix.

Task use: {seconds:.12f}/125 seconds; cumulative {total:.12f}/900 seconds.
No repairs were needed. The full
[return packet](../workflow/outbox/ULRICH_NLHE_T003_return.zip) contains arrays,
diagnostics, source/diff, freezes, commands/logs, provenance and updated accounting.
Stop for scientific review; no next task is authorized.
'''
    (ROOT/'docs/ULRICH_NLHE_BZ_CONVERGENCE.md').write_text(doc,encoding='utf-8')
    readme=ROOT/'README.md';text=readme.read_text(encoding='utf-8')
    text=text.replace('## Getting started',
        'The subsequent [Ulrich BZ convergence checkpoint](docs/ULRICH_NLHE_BZ_CONVERGENCE.md)\n'
        'passed both fixed quadrature gates for all four cases. All four remain\n'
        'cancellation dominated under the prescribed signal floor, so T003 is\n'
        '**INCONCLUSIVE_INTEGRATED_SIGNAL**. No geometric-discovery step was opened.\n\n## Getting started',1)
    readme.write_text(text,encoding='utf-8')
    agents=ROOT/'AGENTS.md';text=agents.read_text(encoding='utf-8')
    marker='Return ULRICH_NLHE_T003_return.zip with per-case convergence and cancellation\nclassifications, preserved normalization caveats and updated accounting. Stop.\n'
    completion=f'''
T003 completed INCONCLUSIVE_INTEGRATED_SIGNAL. All four cases passed both
quadrature gates and have stable N64/N96/N128 signs, but all four are
CONVERGED_CANCELLATION_DOMINATED under the unchanged abs(I128)>5*epsilon rule.
Seven tests and 178 pipeline checks passed; all 24 new grid cases completed.
No repair or parameter/threshold tuning occurred. Preserve the negative signal
decision and all coarse sign flips. Task use {seconds:.12f} seconds;
cumulative {total:.12f}/900. Top-level active/latest-return/status pointers
are reconciled with recorded history. Read docs/ULRICH_NLHE_BZ_CONVERGENCE.md,
current_ulrich_bz_task and the return. No next task, geometry or push authorized.
'''
    assert marker in text;text=text.replace(marker,marker+completion,1);agents.write_text(text,encoding='utf-8')

    for p in WORK.iterdir():
        if p.is_file():copy(p,OUT/p.name)
    shutil.copytree(WORK/'before',OUT/'before')
    shutil.copytree(WORK/'executed_source',OUT/'source')
    copy(ROOT/'scripts/package_ulrich_t003.py',OUT/'administration/package_ulrich_t003.py')
    shutil.copytree(ROOT/'workflow/inbox/ULRICH_NLHE_T003_BZ_CONVERGENCE_HANDOFF',OUT/'handoff')
    provenance=dict(task_id=TASK,source_hashes=source,input_hashes=read(WORK/'PLAN.json')['input_hashes'],
                    cache_events=metrics['cache_events'],new_case_arrays={},chunk_records=[],
                    accumulation=read(WORK/'T003_DESIGN_FREEZE.json')['payload']['reduction'],
                    chunk_reuse_count=0,all_historical_means_reused_verbatim=True)
    for key in metrics['cases']:
        p=WORK/'cases'/key;result=read(p/'result.json')
        assert sha(p/'arrays.npz')==result['arrays_sha256']
        for name in ('arrays.npz','result.json'):copy(p/name,OUT/'arrays'/key/name)
        provenance['new_case_arrays'][key]=dict(path=f'arrays/{key}/arrays.npz',sha256=result['arrays_sha256'])
        for meta in p.glob('chunk_*.json'):
            record=read(meta);assert sha(meta.with_suffix('.npz'))==record['arrays_sha256']
            copy(meta,OUT/'chunk_metadata'/key/meta.name);provenance['chunk_records'].append(record)
    save(OUT/'cache_and_source_provenance.json',provenance)
    assert len(provenance['chunk_records'])==52
    save(OUT/'array_metadata.json',dict(task_id=TASK,arrays='arrays/<case>/arrays.npz',keys=['yxx','xxy','hall'],
        shape='(N,N)',dtype='float64',axis_order='ij, kx first, ky second',
        unshifted_mesh='existing momentum_grid(N), [-pi,pi) endpoint excluded',
        shifted_mesh='-pi+2*pi*(j+.5)/96 on both axes; no averaging with unshifted grid',
        integration='float64 arithmetic mean, integral d^2k/(2pi)^2',
        spot_array='spot_control.npz: indices/k/yxx/xxy and full raw/ohmic/hall tensors',
        chunk_metadata='All 52 cache identities and diagnostics retained; redundant chunk NPZs remain local',
        geometric_features_present=False))
    for path,digest in read(WORK/'PLAN.json')['input_hashes'].items():
        assert sha(ROOT/path)==digest;copy(ROOT/path,OUT/'upstream'/path)
    copy(ROOT/'workflow/outbox/ULRICH_NLHE_KUBO_T001/execution/finite-temperature-01/finite_temperature_convergence.csv',OUT/'upstream/T001_failed_finite_temperature.csv')
    for command in commands:shutil.copytree(WORK/command['attempt_id'],OUT/'execution'/command['attempt_id'])
    save(OUT/'executed_commands.json',commands)
    exe=read(WORK/'versions.json')['executable'].replace('\\','/')
    command_text=['# Exact executed reproduction commands','',f'Working directory: `{ROOT}`.','',
        'All commands below actually ran. The live task is now closed. A future replay requires',
        'separate authorization and an isolated preserved snapshot; never reset the live budget.',
        'The exact sources used are in `source/`; the design and input identities are preserved.',
        'No command here authorizes a new experiment.','','```powershell']
    for c in commands:
        argv=read(WORK/c['attempt_id']/'command.json')['command'][2:]
        command_text.append(f"& '{exe}' -B scripts/run_framework_checks.py --task {TASK} --timeout 34 {c['attempt_id']} "+' '.join(argv))
    command_text+=['```','','Execution folders contain child argv, environment, merged stdout/stderr, timing and process status.',
                   'The successful finish process classified the scientific result as inconclusive.']
    (OUT/'EXECUTED_COMMANDS.md').write_text('\n'.join(command_text)+'\n',encoding='utf-8')
    for path in ('AGENTS.md','README.md','workflow/state.json','workflow/budget_ledger.csv','docs/ULRICH_NLHE_BZ_CONVERGENCE.md'):
        copy(ROOT/path,OUT/'live'/path)
    assert git('rev-parse','HEAD')==read(WORK/'git_before.json')['head']
    save(OUT/'git_after.json',dict(head=git('rev-parse','HEAD'),branch=git('branch','--show-current'),status=git('status','--short'),no_commit_or_push=True))
    edited=['AGENTS.md','README.md','scripts/run_framework_checks.py','workflow/state.json','workflow/budget_ledger.csv']
    added=['configs/ULRICH_NLHE_T003.json','src/qgeom/validation/bz_convergence.py','src/qgeom/benchmarks/ulrich_nlhe/bz_convergence_run.py',
           'tests/test_bz_convergence.py','tests/test_ulrich_bz_convergence.py','scripts/package_ulrich_t003.py','docs/ULRICH_NLHE_BZ_CONVERGENCE.md']
    diff=[]
    for path in edited+added:
        before=(WORK/'before'/path).read_text(encoding='utf-8').splitlines(True) if path in edited else []
        after=(ROOT/path).read_text(encoding='utf-8').splitlines(True)
        diff.extend(difflib.unified_diff(before,after,fromfile='a/'+path if before else '/dev/null',tofile='b/'+path))
    (OUT/'changes.patch').write_text(''.join(diff),encoding='utf-8');save(OUT/'changed_files.json',dict(modified=edited,added=added))
    manifest={p.relative_to(OUT).as_posix():sha(p) for p in sorted(OUT.rglob('*')) if p.is_file()}
    save(OUT/'MANIFEST_SHA256.json',manifest)
    archive=OUT.parent/(TASK+'_return.zip')
    with zipfile.ZipFile(archive,'x',compression=zipfile.ZIP_DEFLATED,compresslevel=9) as z:
        for p in sorted(OUT.rglob('*')):
            if p.is_file():z.write(p,p.relative_to(OUT).as_posix())
    with zipfile.ZipFile(archive) as z:
        assert z.testzip() is None
        assert all(hashlib.sha256(z.read(p)).hexdigest()==h for p,h in manifest.items())
        assert z.read('live/workflow/state.json')==(ROOT/'workflow/state.json').read_bytes()
        assert z.read('live/workflow/budget_ledger.csv')==ledger
        entries=len(z.namelist())
    result=dict(task_id=TASK,status=status,archive=str(archive),sha256=sha(archive),bytes=archive.stat().st_size,
                entries=entries,CRC_passed=True,manifest_verified=True,state_and_ledger_match_live=True,
                previous_outputs_preserved=True,scientific_seconds=seconds,project_cumulative_seconds=total,
                checkpoint_accepted=False,next_task_started=False)
    save(archive.with_suffix('.validation.json'),result);print(json.dumps(result,indent=2))


if __name__=='__main__':main()
