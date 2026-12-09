"""Package already measured T002 evidence using only standard-library I/O.

This script performs no scientific evaluation and never changes the ledger.
"""
import csv
from datetime import datetime, timezone
import difflib
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import zipfile

ROOT = Path(__file__).resolve().parents[1]
TASK = 'ULRICH_NLHE_T002'
WORK = ROOT / 'workflow/work' / TASK
OUT = ROOT / 'workflow/outbox' / TASK


def read(path):
    return json.loads(path.read_text(encoding='utf-8'))


def save(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=2, allow_nan=False) + '\n', encoding='utf-8')


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rows(path):
    with path.open(newline='', encoding='utf-8') as stream:
        return list(csv.DictReader(stream))


def copy(source, target):
    target.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(source, target)


def git(*args):
    return subprocess.run(['git', *args], cwd=ROOT, text=True, capture_output=True,
                          check=True, encoding='utf-8').stdout


def main():
    OUT.mkdir(exist_ok=False)
    measured = read(WORK / 'metrics.json')
    repair = read(WORK / 'hall-mutation-repair-01/repair_result.json')
    assert measured['status'] == 'READY_FOR_REVIEW' and all(x['passed'] for x in measured['checks'])
    assert repair['passed'] and not (WORK / 'STOP.json').exists()
    preserved = {}
    for name in ('protected_evidence.json', 'prior_source_hashes.json'):
        hashes = read(WORK / name)
        assert all(sha(ROOT / p) == h for p, h in hashes.items()), name
        preserved[name] = len(hashes)
    old_ledger = (WORK / 'before/workflow/budget_ledger.csv').read_bytes()
    ledger = (ROOT / 'workflow/budget_ledger.csv').read_bytes()
    assert ledger.startswith(old_ledger)
    all_rows = rows(ROOT / 'workflow/budget_ledger.csv')
    assert {r['command_id'] for r in all_rows if r['status'] == 'STARTED'} == {
        r['command_id'] for r in all_rows if r['status'] != 'STARTED'}
    commands = [r for r in all_rows if r['task_id'] == TASK and r['status'] != 'STARTED']
    assert len(commands) == 5 and all(r['status'] == 'PASSED' for r in commands)
    consumption = sum(float(r['elapsed_seconds']) for r in commands)
    state = read(ROOT / 'workflow/state.json')
    cumulative = state['cumulative_numerical_subprocess_seconds']
    assert consumption == state['per_task_consumption'][TASK]['numerical_subprocess_seconds']
    assert abs(cumulative - (read(WORK / 'PREFLIGHT.json')['cumulative_seconds'] + consumption)) < 1e-10
    assert state['project_numerical_ceiling_seconds'] == 900 and consumption < 100

    tables = {p.stem: rows(p) for p in WORK.glob('*.csv')}
    def maximum(table, column, predicate=lambda row: True):
        return max(float(r[column]) for r in tables[table] if predicate(r))
    summary = dict(
        task_id=TASK, version='1.0', status='READY_FOR_REVIEW', unique_tests=6,
        test_executions=7, repaired_test_executions=1, pipeline_checks=len(measured['checks']),
        failed_scientific_checks=0, failed_test_executions=0,
        synthetic_algebra_residual_rows=len(tables['algebra_projection_checks']),
        physical_projection_residual_rows=len(tables['hall_projection_checks']),
        synthetic_algebra_normalized_max=maximum('algebra_projection_checks', 'normalized_error'),
        physical_projection_normalized_max=maximum('hall_projection_checks', 'normalized_error'),
        Hall_power_normalized_max=maximum('hall_projection_checks', 'normalized_error', lambda r: r['check'].startswith('hall_power')),
        decomposition_normalized_max=maximum('hall_projection_checks', 'normalized_error', lambda r: r['check']=='decomposition'),
        independent_xxy_relative_max=maximum('raw_backend_xxy_checks', 'relative_error', lambda r: r['check']=='x_xy_independent_eigenbasis'),
        independent_xxy_absolute_max=maximum('raw_backend_xxy_checks', 'absolute_error', lambda r: r['check']=='x_xy_independent_eigenbasis'),
        covariance_relative_max=maximum('basis_covariance_and_energy_shift', 'relative_error', lambda r: r['check']=='constant_orbital_U2'),
        energy_shift_relative_max=maximum('basis_covariance_and_energy_shift', 'relative_error', lambda r: r['check']=='common_energy_zero_shift'),
        inversion_absolute_max=maximum('inversion_null', 'absolute_residual'),
        inversion_normalized_max=maximum('inversion_null', 'normalized_residual'),
        signal_samples=len(tables['signal_gate']),
        signal_samples_nonzero=sum(r['nonzero_signal']=='True' for r in tables['signal_gate']),
        signal_ratio_min=min(float(r['signal_ratio']) for r in tables['signal_gate']),
        signal_ratio_max=maximum('signal_gate', 'signal_ratio'),
        minimum_sampled_gap=min(r['minimum'] for r in measured['checks'] if r['name'] in ('sampled_gap', 'grid_gap')),
        completed_grid_conditions=11, primary_grid_conditions=10, cached_yxx_arrays_reused=11,
        scientific_test_seconds=consumption, task_limit_seconds=100, scientific_commands=5,
        repairs_consumed=1, project_cumulative_seconds=cumulative, project_limit_seconds=900,
        project_remaining_seconds=900-cumulative, finite_temperature_validated=False,
        BZ_convergence_established=False, normalization='provisional_S8_unit_integral',
        source_final_geometric_answer_used=False, new_final_holdouts=[],
        previous_chat_recovered=True, next_task_authorized=False, github_push_performed=False)
    exposure = dict(task_id=TASK, models={m:'previously_exposed_calibration' for m in ('U1','U2','UI')},
                    grids=[12,20], newly_measured='Five additional independent components and full-tensor projection',
                    cached_component='y;xx', new_final_holdouts=[], no_training_or_selection=True,
                    record='events.jsonl', scientific_acceptance=False)
    state['state_version'] += 1
    state['per_task_consumption'][TASK].update(status='READY_FOR_REVIEW', repair_cycles_consumed=1)
    state['current_ulrich_hall_task'].update(
        status='READY_FOR_REVIEW', completed_utc=datetime.now(timezone.utc).isoformat(),
        scientific_seconds=consumption, scientific_commands=5, repair_cycles_consumed=1,
        report_path=f'workflow/outbox/{TASK}/report.md', packet_path=f'workflow/outbox/{TASK}_return.zip',
        design_freeze_path=f'workflow/work/{TASK}/T002_DESIGN_FREEZE.json',
        design_freeze_sha256=sha(WORK/'T002_DESIGN_FREEZE.json'),
        repair_freeze_path=f'workflow/work/{TASK}/REPAIR_01_FREEZE.json',
        repair_freeze_sha256=sha(WORK/'REPAIR_01_FREEZE.json'),
        scientific_acceptance=False, summary=summary)
    state['ulrich_hall_exposure_register'] = exposure
    state['latest_ulrich_hall_return_path'] = f'workflow/outbox/{TASK}/report.md'
    save(ROOT/'workflow/state.json', state)
    save(OUT/'summary_metrics.json', summary)
    save(OUT/'exposure_register.json', exposure)
    save(OUT/'preservation_audit.json', dict(
        all_prior_outputs_unchanged=True, all_preexisting_qgeom_source_unchanged=True,
        preserved_counts=preserved, old_ledger_prefix_bytes=len(old_ledger),
        old_ledger_prefix_sha256=hashlib.sha256(old_ledger).hexdigest(),
        old_ledger_is_unchanged_prefix=True, all_started_commands_reconciled=True,
        prior_QCNM_gates_unchanged=True, prior_Ulrich_T001_unchanged=True))

    # Original measured files and original freezes are byte-for-byte copies.
    for p in WORK.iterdir():
        if p.is_file():
            copy(p, OUT/p.name)
    for command in commands:
        source = WORK/command['attempt_id']
        shutil.copytree(source, OUT/'execution'/source.name)
    copy(WORK/'hall-mutation-repair-01/mixed_vertex_mutation_checks.csv', OUT/'mixed_vertex_mutation_checks_corrected.csv')
    shutil.copytree(WORK/'before', OUT/'before')
    shutil.copytree(WORK/'repair_01_source', OUT/'repair_01_source')
    recovered = WORK/'recovered_from_other_chat'
    shutil.copytree(recovered/'new', OUT/'recovered_unexecuted_drafts')
    copy(recovered/'before/file_hashes.json', OUT/'recovered_preflight_file_hashes.json')
    copy(recovered/'before/git_commands.json', OUT/'recovered_preflight_git.json')
    shutil.copytree(ROOT/'workflow/inbox/ULRICH_NLHE_T002_HALL_PROJECTION_HANDOFF', OUT/'handoff')

    plan = read(WORK/'PLAN.json')
    for path, digest in plan['input_hashes'].items():
        assert sha(ROOT/path)==digest
        copy(ROOT/path, OUT/'upstream'/path)
    copy(ROOT/'workflow/outbox/ULRICH_NLHE_KUBO_T001/report.md', OUT/'upstream/T001_report.md')
    shutil.copytree(ROOT/'workflow/outbox/ULRICH_NLHE_KUBO_T001/execution/finite-temperature-01', OUT/'upstream/T001_failed_finite_temperature')

    # Reconstruct the exact initial source snapshot, including both pre-repair files.
    frozen_sources = read(WORK/'source_manifest.json')
    for path, digest in frozen_sources.items():
        source = ROOT/path
        if sha(source)!=digest:
            source = WORK/'executed_source'/path
        assert sha(source)==digest, path
        copy(source, OUT/'executed_source_initial'/path)
    final_sources = list(ROOT.glob('src/**/*.py'))
    final_sources += [ROOT/p for p in (
        'tests/test_ulrich_hall_projection.py','tests/test_nonlinear_dc_raw.py','tests/test_ulrich_nlhe_pilot.py',
        'scripts/run_framework_checks.py','scripts/run_support.py','scripts/verify_ulrich_t002_repair.py',
        'scripts/package_ulrich_t002.py','configs/ULRICH_NLHE_T002.json','configs/ULRICH_NLHE_KUBO_T001.json')]
    for p in final_sources:
        copy(p, OUT/'source'/p.relative_to(ROOT))
    save(OUT/'final_source_hashes.json', {p.relative_to(ROOT).as_posix():sha(p) for p in final_sources})
    for path in ('AGENTS.md','README.md','docs/architecture.md','docs/ULRICH_NLHE_HALL_PROJECTION.md',
                 'workflow/state.json','workflow/budget_ledger.csv'):
        copy(ROOT/path, OUT/'live'/path)
    save(OUT/'git_after.json', dict(head=git('rev-parse','HEAD'),branch=git('branch','--show-current'),
                                  status=git('status','--short'),status_capture='Packet contents being finalized; no commit or push'))
    before = read(WORK/'git_before.json')
    assert git('rev-parse','HEAD')==before['head']

    edited = ['AGENTS.md','README.md','docs/architecture.md','scripts/run_framework_checks.py',
              'workflow/state.json','workflow/budget_ledger.csv']
    added = ['src/qgeom/observables/tensor_projection.py','src/qgeom/benchmarks/ulrich_nlhe/hall_projection.py',
             'tests/test_ulrich_hall_projection.py','scripts/verify_ulrich_t002_repair.py','scripts/package_ulrich_t002.py',
             'configs/ULRICH_NLHE_T002.json','docs/ULRICH_NLHE_HALL_PROJECTION.md']
    diff = []
    for p in edited+added:
        old=(WORK/'before'/p).read_text(encoding='utf-8').splitlines(True) if p in edited else []
        new=(ROOT/p).read_text(encoding='utf-8').splitlines(True)
        diff.extend(difflib.unified_diff(old,new,fromfile='a/'+p if old else '/dev/null',tofile='b/'+p))
    (OUT/'changes.patch').write_text(''.join(diff),encoding='utf-8')

    metadata = dict(task_id=TASK, tensor_order=['output_a','input_b','input_c'],axes={'x':0,'y':1},dtype='float64',
        grid_arrays=dict(pattern='*_tensors.npz',keys=['k','raw','ohmic','hall'],
                         k_shape='(N,N,2)',tensor_shape='(N,N,2,2,2)',
                         domain='[-pi,pi)^2, endpoint excluded, meshgrid indexing=ij',
                         integration='Unweighted grid mean approximating integral d^2k/(2pi)^2'),
        fixed_arrays=dict(file='fixed_point_tensors.npz',k_shape=[4,2],tensor_shape=[4,2,2,2],
                          keys='k plus <model>_mu<mu>_{raw,ohmic,hall}'),
        duplicate_components='Both xy/yx are stored; full_tensor_components.csv includes all 8 entries per tensor',
        normalization='T001 provisional S8 unit-integral; e=hbar=kB=1; no extra 1/2',
        original_metrics='metrics.json records initial four-stage execution unchanged',
        corrected_mutations='mixed_vertex_mutation_checks_corrected.csv; original compound mutation preserved separately',
        summary_metrics='summary_metrics.json includes repair and final accounting')
    save(OUT/'array_metadata.json',metadata)
    executable=read(WORK/'versions.json')['executable'].replace('\\','/')
    lines=['# Exact commands executed', '', f'Working directory: `{ROOT}`.', '',
           'Recorded reproduction sequence; all five commands actually ran. The live task is now closed.',
           'A replay requires separate authorization and an isolated snapshot; do not reset the live ledger or overwrite freezes.',
           'The first four stages used `executed_source_initial/`. Repair 01 used that source plus `repair_01_source/`.', '', '```powershell']
    for command in commands:
        label=command['attempt_id']
        tail=('scripts/verify_ulrich_t002_repair.py' if label=='hall-mutation-repair-01' else
              '-m qgeom.benchmarks.ulrich_nlhe.hall_projection '+label.split('-')[1])
        lines.append(f"& '{executable}' -B scripts/run_framework_checks.py --task {TASK} --timeout 29 {label} {tail}")
    lines += ['```','','Each execution folder contains the actual child argv, environment, merged stdout/stderr and measured duration.',
              'All commands used CPU, two numerical thread limits and one worker. No installations were performed.']
    (OUT/'EXECUTED_COMMANDS.md').write_text('\n'.join(lines)+'\n',encoding='utf-8')
    save(OUT/'executed_commands.json',commands)

    report = f'''# ULRICH_NLHE_T002 v1.0 — Hall projection return

**Status: READY_FOR_REVIEW.** The full T=0 microscopic quadratic tensor and its
generic Ohmic/Hall projections passed the frozen calibration gates. Scientific
acceptance remains with the reviewer. No subsequent task was started.

## Scope, source and recovery

The canonical repository is `{ROOT}`. Work was recovered from **Review course
schedule and files**. Its QCNM_SEMI_T001, QCNM_SEMI_T001R and
ULRICH_NLHE_KUBO_T001 packets already matched byte-for-byte in this repository.
The interrupted T002 work had no scientific commands: only preflight and two
unexecuted drafts. All 513 prior preflight hashes matched. The drafts and
recovery record are included; the original other-chat files were left intact.
QCNM's sign/center gate remains closed.

The unchanged T001 `NonlinearDCGreenFunction` supplies the six independent raw
components. Its provisional S8 unit-integral convention is retained with
e=hbar=kB=1, T=0, no extra equal-index factor 1/2. All eleven cached `y;xx` grid
arrays were reused exactly; only the other five independent components were
newly evaluated on these grids. Direct input-exchange checks were completed
before mirrored xy/yx entries were assigned. The entire tensor is projected:

```text
O[a,b,c] = (raw[a,b,c] + raw[b,c,a] + raw[c,a,b])/3
H = raw - O
H[y,x,x] = (2/3) * (raw[y,x,x] - raw[x,x,y])
```

`project_quadratic_tensor` supports batch dimensions and arbitrary equal trailing
dimensions; it imports only NumPy and dataclasses. Invalid, nonfinite and
appreciably input-asymmetric tensors are rejected. `quadratic_current` and
`cubic_power` supply the field contractions. The benchmark adapter imports the
existing raw evaluator and independent T001 scalar-index diagnostic, without a
geometric answer or a second Kubo trace implementation. Full source and a
task-specific diff are included.

## Freeze and executed checks

`T002_DESIGN_FREEZE.json` was persisted at
2026-10-19T02:35:14.810995+00:00 before the tests or response samples. Its
file SHA256 is `{sha(WORK/'T002_DESIGN_FREEZE.json')}`.
It contains exact models/config, seed 20261018, PCG64 fields, fixed k points,
unitary, energy shift, thresholds, source hashes and cache identities. There
are eight random fields in each of dimensions 2/3/4, plus four explicit 2D
fields. All original settings and thresholds remained unchanged.

- Six unique tests passed; seven test executions include one targeted repeat.
- All {summary['pipeline_checks']} pipeline checks passed; no scientific gate failed.
- Synthetic batched dimension 2/3/4 tests saved 103 algebra residuals.
- Physical pointwise/mean projection checks saved 480 residuals.
- Raw checks: 20 scalar-index x;xy comparisons, 40 direct raw exchange
  comparisons, and 20 Hxy/Hyx comparisons across the frozen point bank.
- Basis/shift controls: 120 comparisons covering raw, Ohmic and Hall tensors.
- UI inversion null: 48 component checks across N12/N20 and all three tensors.
- All 16 U1/U2 fixed-point signal samples passed; no parameters were selected
  using their outcomes. No new final holdouts were opened.
- Ten primary conditions and the single predeclared U1 N12, mu=-2.9,
  Gamma=0.28 condition completed, with the latter strictly after primary gates.

| Check | Largest observed residual | Prescribed gate |
|---|---:|---:|
| Synthetic algebra, normalized | {summary['synthetic_algebra_normalized_max']:.8e} | 1e-12 |
| Physical projection, normalized | {summary['physical_projection_normalized_max']:.8e} | 1e-12 (power: 1e-11) |
| Decomposition, normalized | {summary['decomposition_normalized_max']:.8e} | 1e-12 |
| Hall power, normalized | {summary['Hall_power_normalized_max']:.8e} | 1e-11 |
| Raw x;xy eigenbasis, relative | {summary['independent_xxy_relative_max']:.8e} | 1e-10 or absolute 1e-11 |
| Constant orbital covariance, relative | {summary['covariance_relative_max']:.8e} | 1e-10 or absolute 1e-11 |
| Common energy shift, relative | {summary['energy_shift_relative_max']:.8e} | 1e-10 or absolute 1e-11 |
| UI inversion, absolute | {summary['inversion_absolute_max']:.8e} | max(1e-11, 1e-10 raw scale) |

Raw and contact exchange residuals were exactly zero. Maximum independent
x;xy absolute error was {summary['independent_xxy_absolute_max']:.8e}.
The maximum UI normalized residual was {summary['inversion_normalized_max']:.8e}.
Minimum sampled gap was {summary['minimum_sampled_gap']:.8g}, above 1. Signal
ratios abs(H_yxx)/RMS(raw) ranged from {summary['signal_ratio_min']:.8g} to
{summary['signal_ratio_max']:.8g}, against 1e-8. CSVs record individual scales,
thresholds and errors, including values that are not close to zero.

## Preserved test-quality repair

Post-run inspection found that the recovered test labelled `missing_exchange`
removed one ordering **and halved Hxy**. Its passing result did not isolate the
exchange sensitivity. The initial source, three original mutation rows, full
test output, frozen design and physical response arrays are preserved unchanged.
`REPAIR_01_FREEZE.json` records the diagnosis and new hashes prospectively.

One allowed repair changed this mutant to `Hx GR Hy + Hxy`, retaining the full
contact. Only the same frozen seed-913 mixed-source test was rerun. All three
isolated mutations were detected: missing/doubled Hxy changed the reference by
0.04956771920334; missing exchange changed it by 0.22647836762236. The unchanged
detection threshold was 4.784177393098637e-7. The accounted runner also now retains
an explicitly diagnosed repair even when the original test process passed.
No physical pilot, original algebra test bank or grid response was repeated.

## Scientific limitations and negative evidence

This checkpoint validates a T=0 **operational Hall-projected label** under the
chosen source convention. The main-text/S1 versus S8 normalization discrepancy
remains unresolved. T001 finite-temperature quadrature failed: GL96/GL128
relative error 0.66206936, absolute error 26.719782. That evidence is copied into
`upstream/T001_failed_finite_temperature/`; no finite-T repair was attempted.

Hall means remain mesh sensitive. At Gamma=0.18:

| Control | mu | Hall y;xx mean N12 | Hall y;xx mean N20 |
|---|---:|---:|---:|
| U1 | -2.90 | +0.000797256598 | -0.025742860275 |
| U1 | -3.35 | +0.026070942766 | -0.003625108601 |
| U2 | -3.05 | +0.045220253080 | -0.030266794914 |
| U2 | -3.50 | -0.045845099826 | +0.001261364061 |

All four active means change sign. No continuum or clean-limit conclusion is
warranted. The optional Gamma=0.28 U1 N12 Hall mean is +0.002216198361, a single
sensitivity condition rather than a broadening extrapolation. No convergence
plot is presented because this task authorizes only these sensitivity checks.
Pointwise algebra and basis agreement cannot establish BZ integration accuracy.
Constant orbital U(2) invariance does not establish momentum-dependent basis
covariance. No geometric formula, disorder/vertex correction, coefficient
tomography, regression or symbolic result is claimed.

## Artifacts, preservation and accounting

`full_tensor_components.csv` has 264 rows: 11 conditions x 3 tensor types x 8
components. The twelve compact NPZs contain all raw/Ohmic/Hall grid and
fixed-point arrays. `array_metadata.json` defines axes/shapes and the BZ mean.
All required diagnostic CSVs, original `metrics.json`, final
`summary_metrics.json`, commands/merged stdout-stderr, configs, versions,
source snapshots, diff, before/after Git status, state and ledger are included.
`EXECUTED_COMMANDS.md` records the five commands that actually ran. The completed
live task is closed against replay; neither reproduction nor a new task is
implicitly authorized.

All {preserved['protected_evidence.json']} preexisting output files and
{preserved['prior_source_hashes.json']} preexisting qgeom source files are
hash-preserved. The {len(old_ledger)} old ledger bytes remain an exact prefix.
All STARTED events have terminal records. The repository retains its prior
dirty changes and HEAD `{before['head'].strip()}`; no commit, push or merge
was performed. Python 3.13.1, NumPy 2.2.2 and SciPy 1.15.3 were already available.
Execution used CPU, two numerical thread limits and one worker, without installs
or extra agents. Filesystem packaging and static inspection are outside the
defined scientific/test subprocess ledger.

Task use: **{consumption:.12f} / 100 seconds**, five accounted commands,
one diagnosed repair, every command below 30 seconds.
Project cumulative use: **{cumulative:.12f} / 900 seconds**;
remaining **{900-cumulative:.12f} seconds**. No budget was reset or increased.
U1/U2/UI remain exposed calibration models; the exposure register records no
new untouched Hamiltonian tests. Old QCNM gates and prior task states are retained.

## Proposed next experiment — not executed

After review of the source convention and T002, consider a separately bounded
T=0 integration-convergence study of the frozen Hall tensor, with mesh/broadening
choices and acceptance gates fixed prospectively. Resolve integration stability
before interpreting an integrated Hall coefficient or opening geometric discovery.
No such study is authorized by this return.
'''
    (OUT/'report.md').write_text(report,encoding='utf-8')
    manifest={p.relative_to(OUT).as_posix():sha(p) for p in sorted(OUT.rglob('*')) if p.is_file()}
    save(OUT/'MANIFEST_SHA256.json',manifest)
    archive=OUT.parent/(TASK+'_return.zip')
    with zipfile.ZipFile(archive,'x',compression=zipfile.ZIP_DEFLATED,compresslevel=9) as bundle:
        for p in sorted(OUT.rglob('*')):
            if p.is_file(): bundle.write(p,p.relative_to(OUT).as_posix())
    with zipfile.ZipFile(archive) as bundle:
        assert bundle.testzip() is None
        for path,digest in manifest.items():
            assert hashlib.sha256(bundle.read(path)).hexdigest()==digest,path
        assert bundle.read('live/workflow/state.json')==(ROOT/'workflow/state.json').read_bytes()
        assert bundle.read('live/workflow/budget_ledger.csv')==ledger
        assert b'ULRICH_NLHE_T002' in bundle.read('report.md')
        entries=len(bundle.namelist())
    assert archive.stat().st_size <= 10*1024*1024
    validation=dict(task_id=TASK,status=summary['status'],archive=str(archive),sha256=sha(archive),
                    bytes=archive.stat().st_size,entries=entries,CRC_passed=True,
                    all_file_hashes_verified=True,state_and_ledger_match_live=True,
                    all_prior_outputs_preserved=True,scientific_seconds=consumption,
                    project_cumulative_seconds=cumulative,next_task_started=False)
    save(archive.with_suffix('.validation.json'),validation)
    print(json.dumps(validation,indent=2))


if __name__=='__main__':
    main()
