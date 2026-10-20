"""Assemble T006's saved records with standard-library I/O; never rerun science."""
import csv
from datetime import datetime, timezone
import difflib
import gzip
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys
import zipfile
from package_ulrich_t004 import read, sha, save, copy, rows, git, table, npz_headers
from package_ulrich_t005 import read_saved_float_array

ROOT = Path(__file__).resolve().parents[1]
TASK = 'ULRICH_NLHE_T006'
WORK = ROOT / 'workflow/work' / TASK
OUT = ROOT / 'workflow/outbox' / TASK
PRIMARY = 'richardson_from_T004'


def write_csv(path, records):
    with path.open('w', newline='', encoding='utf-8') as f:
        writer = csv.DictWriter(f, fieldnames=list(records[0]))
        writer.writeheader()
        writer.writerows(records)


def frozen_payload(path):
    record = read(path)
    digest = hashlib.sha256(json.dumps(record['payload'], sort_keys=True,
        separators=(',', ':'), allow_nan=False).encode()).hexdigest()
    assert record['schema_version'] == 1 and record['kind'] == 'frozen_design'
    assert digest == record['sha256'], str(path)
    return record['payload']


def compact_metadata():
    """Lossless storage only; no arrays, scientific records or state are changed."""
    for name in ('array_metadata.json', 'protected_evidence.json'):
        path = (OUT / name).resolve()
        assert path.parent == OUT.resolve()
        if path.exists():
            data = path.read_bytes()
            target = path.with_suffix(path.suffix + '.gz')
            with target.open('xb') as raw:
                with gzip.GzipFile(fileobj=raw, mode='wb', mtime=0) as stream:
                    stream.write(data)
            assert gzip.decompress(target.read_bytes()) == data
            path.unlink()  # Verified task-local file, preserved losslessly in gzip.


def main():
    archive = OUT.parent / (TASK + '_return.zip')
    assert not OUT.exists() and not archive.exists(), 'Do not overwrite a return'
    m = read(WORK / 'metrics.json')
    assert m['status'] == 'COEFFICIENT_TABLE_READY' and m['prepared']
    assert m['completed_ids'] == list(range(128))
    counts = ['raw_component_evaluations', 'eigenbasis_component_checks', 'primary_solves',
        'sentinel_solves', 'transformed_geometry_locations', 'synthetic_raw_checks',
        'reserved_response_evaluations']
    assert [m[k] for k in counts] == [49152, 72, 384, 24, 108, 0, 0]
    assert m['tests'] == dict(run=6, failures=0, errors=0)
    checks = [json.loads(line) for line in (WORK / 'checks.jsonl').read_text().splitlines()]
    assert len(checks) == m['checks_passed'] == 3180 and m['checks_failed'] == 0
    assert all(c['passed'] for c in checks)
    assert not (WORK / 'STOP.json').exists()

    preserved = {}
    for name in ('protected_evidence.json', 'prior_source_hashes.json'):
        hashes = read(WORK / name)
        for path, digest in hashes.items():
            assert sha(ROOT / path) == digest, path
        preserved[name] = len(hashes)
    source = read(WORK / 'source_manifest.json')
    for path, digest in source.items():
        assert sha(ROOT / path) == digest and sha(WORK / 'executed_source' / path) == digest, path
    adjustment = read(WORK / 'EXECUTION_ADJUSTMENT.json')
    assert sha(ROOT / 'scripts/run_ulrich_t006_tail.py') == adjustment['driver_sha256']
    assert sha(WORK / 'source_manifest.json') == adjustment['original_source_manifest_sha256']
    assert sha(WORK / 'T006_SPECTRAL_DESIGN_FREEZE.json') == adjustment['original_design_sha256']
    plan = read(WORK / 'PLAN.json')
    for path, digest in plan['input_hashes'].items():
        assert sha(ROOT / path) == digest, path
    design = frozen_payload(WORK / 'T006_SPECTRAL_DESIGN_FREEZE.json')
    assert design['plan'] == plan and design['source_hashes'] == source
    parameters = design['spectral_rows']
    assert len(parameters) == 160 and [p['point_id'] for p in parameters] == list(range(160))
    assert [p['role'] for p in parameters] == (['future_function_training'] * 96 +
        ['future_function_development'] * 32 + ['reserved_spectral_final_UNEVALUATED'] * 32)
    assert sorted(p.name for p in (WORK / 'groups').iterdir()) == [f'{i:03d}' for i in range(128)]
    names = design['config']['canonical_order']
    events = [json.loads(line) for line in (WORK / 'events.jsonl').read_text().splitlines()]
    assert all(e['point_id'] < 128 for e in events if 'point_id' in e)
    batches = [e for e in events if e['event'] == 'batch_started']
    assert len(batches) == 32 and all(len(e['point_ids']) <= 4 for e in batches)
    assert [i for e in batches for i in e['point_ids']] == list(range(128))
    pos = lambda event: next(i for i, e in enumerate(events) if e['event'] == event)
    assert pos('spectral_design_frozen') < pos('affine_control_passed_before_responses') < pos('raw_stage_opened')
    raw_events = [e for e in events if e['event'] == 'raw_component_attempt']
    assert sum(e['scalar_evaluations'] for e in raw_events) == 49152
    raw_keys = [(e['point_id'], e['stage'], tuple(e['component'])) for e in raw_events]
    assert len(raw_keys) == len(set(raw_keys)) == 1536
    assert len([e for e in events if e['event'] == 'eigenbasis_attempt']) == 72
    assert sum(e['solves'] for e in events if e['event'] == 'tomography_attempt') == 408
    assert sum(e['probes'] for e in events if e['event'] == 'transformed_geometry_attempt') == 108

    fit = []; rank = []; transfer = []; validation = []; sensitivity = []; tensors = []
    raw_checks = []; coefficient_table = []; coefficient_sequence = []; freeze_hashes = {}
    for i in range(128):
        group = WORK / 'groups' / f'{i:03d}'
        complete = read(group / 'COMPLETE.json')
        assert complete['point_id'] == i and complete['status'] == 'PASSED'
        for name, digest in complete['artifact_hashes'].items():
            assert sha(group / name) == digest, str(group / name)
        for name, digest in read(group / 'cache.json').items():
            assert sha(group / name) == digest, str(group / name)
        frozen = frozen_payload(group / 'COEFFICIENT_FREEZE.json')
        assert frozen['row'] == parameters[i] == read(group / 'point.json')
        assert frozen['input_hashes'] == plan['input_hashes']
        assert frozen['design_sha256'] == adjustment['original_design_sha256']
        assert frozen['source_manifest_sha256'] == adjustment['original_source_manifest_sha256']
        assert frozen['base_features_sha256'] == sha(WORK / 'base_features.npz')
        for name, digest in frozen['calibration_hashes'].items():
            assert sha(group / name) == digest, str(group / name)
        freeze_hashes[f'groups/{i:03d}/COEFFICIENT_FREEZE.json'] = sha(group / 'COEFFICIENT_FREEZE.json')
        gate = read(group / 'transfer_gate.json')
        assert gate['passed'] and gate['coefficient_freeze_sha256'] == sha(group / 'COEFFICIENT_FREEZE.json')
        local_events = [e for e in events if e.get('point_id') == i]
        locate = lambda name: next(k for k, e in enumerate(local_events) if e['event'] == name)
        calibration_pos = next(k for k, e in enumerate(local_events) if e['event'] == 'raw_stage_opened' and e['stage'] == 'calibration')
        withheld_pos = next(k for k, e in enumerate(local_events) if e['event'] == 'raw_stage_opened' and e['stage'] == 'validation')
        assert calibration_pos < locate('tomography_attempt') < locate('coefficients_frozen') < locate('transfer_passed') < withheld_pos < locate('group_completed')
        assert all(k < locate('coefficients_frozen') for k, e in enumerate(local_events) if e['event'] == 'tomography_attempt')
        coefficient_table.append({k: parameters[i][k] for k in
            ('point_id', 'role', 'xi_minus', 'xi_plus', 'Gamma', 'temperature', 'center', 'gap', 'lambda')}
            | {'beta_' + n: value for n, value in zip(names, frozen['beta'])})
        rank.extend(read(group / 'rank_conditioning.json'))
        transfer.extend(rows(group / 'transfer_prediction_errors.csv'))
        validation.extend(rows(group / 'validation_prediction_errors.csv'))
        for stage in ('transfer', 'validation'):
            sensitivity.extend(rows(group / (stage + '_derivative_sensitivity.csv')))
        for stage in ('calibration', 'validation'):
            tensors.extend(dict(point_id=i, stage=stage, **r) for r in rows(group / (stage + '_tensor_checks.csv')))
        if i in (0, 24, 48, 72):
            raw_checks.extend(rows(group / 'raw_eigenbasis_checks.csv'))
        for backend in (PRIMARY, 'fine_h0.0005', 'coarse_h0.001'):
            path = group / (backend + '_fit_metrics.json')
            if not path.exists():
                assert i not in (0, 24, 48, 72) and backend != PRIMARY
                continue
            fit.append(read(path))
            binary = group / (backend + '_coefficients.npz')
            shape, beta = read_saved_float_array(binary, 'beta')
            subshape, subset = read_saved_float_array(binary, 'subset_beta')
            assert shape == (11,) and subshape == (2, 11)
            if backend == PRIMARY:
                assert beta == frozen['beta']
            for split, values in [('full', beta), ('first', subset[:11]), ('second', subset[11:])]:
                coefficient_sequence.extend(dict(point_id=i, backend=backend, subset=split,
                    coordinate=n, beta=v) for n, v in zip(names, values))

    primary = [r for r in fit if r['primary']]
    diagnostic = [r for r in fit if not r['primary']]
    transfer_primary = [r for r in transfer if r['primary_gate'] == 'True']
    validation_primary = [r for r in validation if r['primary_gate'] == 'True']
    assert len(primary) == 128 and len(diagnostic) == 8 and len(rank) == 384
    assert len(transfer_primary) == 128 and len(validation_primary) == 256
    assert all(r['passed'] for r in primary + rank)
    assert all(r['passed'] == 'True' for r in transfer_primary + validation_primary + raw_checks + tensors)
    affine = rows(WORK / 'affine_feature_checks.csv')
    jets = rows(WORK / 'affine_energy_jet_checks.csv')
    assert len(affine) == 36 and len(jets) == 3 and all(r['passed'] == 'True' for r in affine + jets)
    before = read(WORK / 'before/workflow/state.json')
    state = read(ROOT / 'workflow/state.json')
    for key, value in before['per_task_consumption'].items():
        assert state['per_task_consumption'][key] == value, key
    prior_fields = ('current_ulrich_bz_task', 'current_ulrich_identifiability_task', 'current_ulrich_response_span_task')
    assert all(state[k] == before[k] for k in prior_fields)
    ledger = (ROOT / 'workflow/budget_ledger.csv').read_bytes()
    old = (WORK / 'before/workflow/budget_ledger.csv').read_bytes()
    assert ledger.startswith(old)
    accounting = rows(ROOT / 'workflow/budget_ledger.csv')
    assert {r['command_id'] for r in accounting if r['status'] == 'STARTED'} == {r['command_id'] for r in accounting if r['status'] != 'STARTED'}
    commands = [r for r in accounting if r['task_id'] == TASK and r['status'] != 'STARTED']
    assert len(commands) == 3 and all(r['status'] == 'PASSED' for r in commands)
    seconds = sum(float(r['elapsed_seconds']) for r in commands)
    total = state['cumulative_numerical_subprocess_seconds']
    assert seconds == state['per_task_consumption'][TASK]['numerical_subprocess_seconds'] and seconds <= 60 and total <= 900
    assert abs(total - before['cumulative_numerical_subprocess_seconds'] - seconds) < 1e-9
    assert max(float(r['elapsed_seconds']) for r in commands) <= 30
    assert git('rev-parse', 'HEAD') == read(WORK / 'git_before.json')['head']
    maximum = lambda data, key: max(float(r[key]) for r in data)
    minimum = lambda data, key: min(float(r[key]) for r in data)
    summary = dict(task_id=TASK, version='1.0', status=m['status'], tests_passed=6,
        pipeline_checks_passed=3180, pipeline_primary_failures=0, repair_cycles_used=0,
        execution_adjustments=1, scientific_settings_changed=False,
        measured_spectra=128, future_function_training_spectra=96, future_function_development_spectra=32,
        reserved_parameter_records=32, reserved_coefficients=0,
        primary_calibration_max_relative_L2=maximum(primary, 'relative_L2'),
        primary_transfer_max_relative_L2=maximum(transfer_primary, 'relative_L2'),
        primary_validation_max_relative_L2=maximum(validation_primary, 'relative_L2'),
        primary_validation_max_absolute_RMS=maximum(validation_primary, 'absolute_RMS'),
        primary_validation_max_absolute_residual=maximum(validation_primary, 'maximum_absolute'),
        minimum_calibration_signal_RMS=minimum(primary, 'raw_signal_RMS'),
        maximum_theta_subset_relative_discrepancy=maximum(primary, 'theta_subset_relative_discrepancy'),
        maximum_scaling_roundtrip_relative=maximum(primary, 'roundtrip_relative'),
        maximum_common_calibration_scaled_condition=maximum(rank, 'common_calibration_scaled_condition'),
        minimum_rank=min(r['rank'] for r in rank), maximum_rank=max(r['rank'] for r in rank),
        maximum_raw_eigenbasis_relative_L2=maximum(raw_checks, 'relative_L2'),
        maximum_raw_eigenbasis_absolute=maximum(raw_checks, 'maximum_absolute'),
        maximum_tensor_normalized_error=maximum(tensors, 'normalized'),
        affine_feature_max_relative_Frobenius=maximum(affine, 'relative_L2'),
        affine_feature_max_absolute=maximum(affine, 'maximum_absolute'),
        affine_energy_jet_max_relative_L2=maximum(jets, 'relative_L2'),
        affine_energy_jet_max_absolute=maximum(jets, 'maximum_absolute'),
        diagnostic_calibration_failures=sum(not r['passed'] for r in diagnostic),
        diagnostic_subset_failures=sum(r['theta_subset_relative_discrepancy'] > 1e-6 for r in diagnostic),
        diagnostic_transfer_component_failures=sum(r['passed'] == 'False' for r in transfer if r['backend'] != PRIMARY),
        diagnostic_validation_component_failures=sum(r['passed'] == 'False' for r in validation if r['backend'] != PRIMARY),
        primary_near_zero_transfer_or_validation_blocks=sum(r['branch'] != 'relative_nonzero' for r in transfer_primary + validation_primary),
        validation_derivative_sensitivity_min_relative=minimum([r for r in sensitivity if r['stage'] == 'validation'], 'change_relative_to_signal'),
        validation_derivative_sensitivity_max_relative=maximum([r for r in sensitivity if r['stage'] == 'validation'], 'change_relative_to_signal'),
        production_probes=8192, calibration_probes=4096, response_withheld_probes=4096,
        coefficient_solves=408, transformed_geometry_probes=12, **{k: m[k] for k in counts},
        new_BZ_grids=0, energy_functions_fitted=0, symbolic_searches=0, neural_or_spline_models=0,
        exact_formula=False, scientific_test_seconds=seconds, task_limit_seconds=60,
        task_remaining_seconds=60-seconds, scientific_commands=3, project_cumulative_seconds=total,
        project_ceiling_seconds=900, project_remaining_seconds=900-total,
        maximum_recorded_worker_RSS_bytes=max(int(r['peak_memory_bytes']) for r in commands),
        T003_status_preserved='INCONCLUSIVE_INTEGRATED_SIGNAL', T004_status_preserved='UNDERDETERMINED_BASIS',
        T005_status_preserved='RESPONSE_SPAN_SUPPORTED', next_task_authorized=False, github_push_performed=False)
    exposure = dict(task_id=TASK, measured_ids=list(range(128)), future_function_training_ids=list(range(96)),
        future_function_development_ids=list(range(96, 128)), reserved_parameter_only_ids=list(range(128, 160)),
        reserved_responses=0, reserved_coefficients=0, reserved_response_dependent_diagnostics=0,
        geometry='First T004 64-probe bank: known, previously exposed geometry',
        calibration_local_indices=list(range(32)), response_withheld_local_indices=list(range(32, 64)),
        stability_subsets=[list(range(16)), list(range(16, 32))],
        validation_role_at_opening='Within-spectrum response-withheld controls; geometry previously exposed',
        current_role='All responses for measured IDs 0..127 now exposed; not fresh tests after future tuning',
        validation_opened_only_after_coefficient_freeze_and_transfer=True, coefficient_updates_after_freeze=0,
        new_geometry_family_final_tests=[], next_task_authorized=False)

    OUT.mkdir()
    changes = {}
    for key, value in [('active_task_id', TASK), ('scientific_status', m['status']),
        ('latest_return_path', f'workflow/outbox/{TASK}/report.md')]:
        if state.get(key) != value:
            changes[key] = dict(before=state.get(key), after=value)
        state[key] = value
    pointer = dict(utc=datetime.now(timezone.utc).isoformat(),
        reason='Complete T006 spectral coefficient table; preserve prior outcomes and stop for online review.', changes=changes)
    state['workflow_pointer_history'].append(pointer)
    state['state_version'] += 1
    state['per_task_consumption'][TASK].update(status=m['status'], remaining_seconds=60-seconds,
        tests_passed=6, repair_cycles_consumed=0, stopped_for_review=True,
        return_path=f'workflow/outbox/{TASK}/report.md', coefficient_solves=408, **{k: m[k] for k in counts})
    state['current_ulrich_spectral_table_task'].update(status=m['status'], completed_utc=pointer['utc'],
        scientific_seconds=seconds, scientific_commands=3, repair_cycles_used=0,
        return_path=f'workflow/outbox/{TASK}/report.md', packet_path=f'workflow/outbox/{TASK}_return.zip',
        design_sha256=adjustment['original_design_sha256'], measured_spectra=128,
        reserved_spectral_evaluations=0, energy_functions_fitted=False, summary=summary,
        next_task_authorized=False, push_authorized=False)
    state['ulrich_spectral_table_exposure_register'] = exposure
    save(ROOT / 'workflow/state.json', state)
    save(OUT / 'summary_metrics.json', summary)
    save(OUT / 'exposure_register.json', exposure)
    save(OUT / 'pointer_reconciliation_final.json', pointer)
    save(OUT / 'preservation_audit.json', dict(preserved_counts=preserved,
        old_scientific_source_and_output_hashes_match=True, old_per_task_records_unchanged=True,
        T003_T004_T005_current_fields_unchanged=True, original_source_snapshot_matches=True,
        separate_tail_driver_hash_matches=True, spectral_design_unchanged=True,
        all_128_coefficient_freezes_valid=True, all_128_completed_group_artifact_hashes_match=True,
        event_stage_order_verified_all_128=True, no_successful_raw_or_fit_repetition=True,
        reserved_parameter_only=True, ledger_prefix_preserved=True, ledger_prefix_bytes=len(old),
        ledger_prefix_sha256=hashlib.sha256(old).hexdigest(), all_STARTED_events_reconciled=True))
    write_csv(OUT / 'coefficient_table.csv', coefficient_table)
    write_csv(OUT / 'coefficient_sequence_physical.csv', coefficient_sequence)
    write_csv(OUT / 'calibration_metrics.csv', fit)
    write_csv(OUT / 'rank_conditioning.csv', [dict(r, singular_values=json.dumps(r['singular_values'])) for r in rank])
    for filename, records in [('transfer_errors.csv', transfer), ('validation_errors.csv', validation),
        ('derivative_sensitivity.csv', sensitivity), ('tensor_checks.csv', tensors), ('raw_eigenbasis_checks.csv', raw_checks)]:
        write_csv(OUT / filename, records)
    save(OUT / 'diagnostic_failures.json', dict(calibration=[r for r in diagnostic if not r['passed']],
        transfer=[r for r in transfer if r['passed'] == 'False'], validation=[r for r in validation if r['passed'] == 'False'],
        interpretation='Prescribed unextrapolated diagnostics only; never replace the frozen primary backend'))

    gate_table = table(['Check', 'Worst measured value', 'Required limit'], [
        ['Affine full-tensor relative Frobenius', f"{summary['affine_feature_max_relative_Frobenius']:.12g}", '<=1e-9 OR max absolute<=1e-10'],
        ['Calibration y;xx relative L2', f"{summary['primary_calibration_max_relative_L2']:.12g}", '<=1e-8'],
        ['Normalized-theta subset discrepancy', f"{summary['maximum_theta_subset_relative_discrepancy']:.12g}", '<=1e-6'],
        ['Scaling roundtrip relative', f"{summary['maximum_scaling_roundtrip_relative']:.12g}", '<=1e-12'],
        ['Common-calibration-scale condition', f"{summary['maximum_common_calibration_scaled_condition']:.12g}", '<=100'],
        ['Frozen calibration x;yy transfer relative L2', f"{summary['primary_transfer_max_relative_L2']:.12g}", '<=1e-8'],
        ['Response-withheld y;xx/x;yy relative L2', f"{summary['primary_validation_max_relative_L2']:.12g}", '<=1e-8'],
        ['Raw eigenbasis relative discrepancy', f"{summary['maximum_raw_eigenbasis_relative_L2']:.12g}", '<=1e-10 OR max absolute<=1e-12']])
    diagnostic_table = table(['Spectral ID', 'Backend', 'Calibration relative L2', 'Theta subset discrepancy', 'Pass'],
        [[r['point_id'], r['backend'], format(r['relative_L2'], '.12g'),
          format(r['theta_subset_relative_discrepancy'], '.12g'), r['passed']] for r in diagnostic])
    report = f'''# ULRICH_NLHE_T006 v1.0 — Spectral coefficient table

**Scientific outcome: COEFFICIENT_TABLE_READY.** All 128 permitted spectra pass
the prescribed primary calibration, rank, subset stability, frozen-vector x;yy
transfer and response-withheld y;xx/x;yy gates. Worst response-withheld relative
L2 error is **{summary['primary_validation_max_relative_L2']:.12g}**, below 1e-8.
The packet contains 96 future-function training and 32 development coefficient
rows. The additional 32 reserved spectral rows contain parameters only.
No coefficient function, symbolic formula, neural model or spline was fitted.

## Authorization, prior evidence and unchanged scientific scope

Wen supplied ULRICH_NLHE_T006_SPECTRAL_TABLE_HANDOFF.zip and requested
implementation. That request authorized this bounded T006 ticket. The supplied
T005 review is recorded as scoped response-span acceptance, not permission for
future tasks. Preflight found no prior T006 attempt, verified all 497 T005 return
payload entries and all required input/source identities, and reused its valid
geometry. No T004 or T005 calculation was rerun. No published geometric answer
or online coefficient expression was consulted.

The unchanged nonlinear DC raw evaluator includes both input orders and the
contact vertex. Six independent tensor components are calculated from H0,
first derivatives and Hessians, then passed through the existing generic Hall
projector. Calibration uses only y;xx. The physics remains T=0, mu=0, Gamma=.18,
q=0, e=hbar=kB=1 and the provisional S8 unit-integral normalization.
Unknown coefficients were never obtained by rescaling T005 beta values.

T003 remains INCONCLUSIVE_INTEGRATED_SIGNAL, T004 remains UNDERDETERMINED_BASIS,
and T005 remains RESPONSE_SPAN_SUPPORTED. Their old records and failures were
preserved, including the T005 temporary-directory test error and original STOP
in its existing immutable return. No duplicate historical archive is embedded.

## Prospective spectral design and geometry reuse

The immutable T006_SPECTRAL_DESIGN_FREEZE.json records SciPy {design['versions']['scipy']},
Sobol(d=2, scramble=True, seed=2026101906), exactly 256 generated points from
random_base2(m=8), and the first 160 parameter records in generated order.
Sampling is center=-2.5+5*u1 and gap=1.5+3*u2, with raw function inputs
xi_minus=center-gap/2 and xi_plus=center+gap/2. No sorting, rejection, rank
optimization or resampling occurred. IDs 0..95 are future_function_training,
96..127 future_function_development, and 128..159
reserved_spectral_final_UNEVALUATED. Reserved response arrays, coefficients,
features and response-dependent diagnostics were not constructed or read.

Only the first T004 64-probe bank, with energies (-2,1.5), is used. The generic
new core.affine helper applies H'=cI+lambda*(H-c0I), c0=-.25, lambda=gap/3.5,
with the same positive constant lambda on first derivatives and Hessians.
The canonical order is `{', '.join(names)}`. Full candidate tensors are scaled
by the structural degrees [0,0,1,1,1,1,0,1,1,2,2], before component selection.
The cached T005 Richardson primary and both original step arrays are preserved.
This structural transformation is not an assumption about unknown coefficients.

Before any new responses, the required 12 transformed probes were recomputed
at the center plus eight neighbors: indices [0,15,31,32,47,63] at each of
(center,gap)=(-2.5,1.5) and (2.5,4.5), with h=.001 and .0005. All 36 full-tensor
comparisons pass; maximum relative Frobenius discrepancy is
{summary['affine_feature_max_relative_Frobenius']:.12g}, maximum absolute is
{summary['affine_feature_max_absolute']:.12g}. Independent energy/velocity/Hessian
checks have maximum relative {summary['affine_energy_jet_max_relative_L2']:.12g}
and maximum absolute {summary['affine_energy_jet_max_absolute']:.12g}. All 108
sampled local gaps are positive. The original geometry quality remains finite-step.

## Per-spectrum measurement, freezes and actual primary errors

The 128 spectra were processed in 32 sequential batches of four. Each uses
local indices 0..31 for calibration, disjoint 0..15 and 16..31 stability halves,
and indices 32..63 for response-withheld controls. Each spectrum has its own
calibration-only column RMS d and target RMS b; no centering is applied.
The existing unregularized generic tomography function supplies the full and
two subset solves. All 11 coordinates are retained, with beta=b*theta/d.
No coefficient was constrained, rounded, snapped to zero, grouped or pruned.

{gate_table}

Every full/subset calibration design has rank 11. The smallest calibration
signal RMS is {summary['minimum_calibration_signal_RMS']:.12g}, above 1e-10.
All 384 primary transfer/validation blocks used the relative-nonzero branch;
the prescribed near-zero absolute-RMS branch was not needed. The maximum
validation absolute RMS error is {summary['primary_validation_max_absolute_RMS']:.12g};
the maximum individual absolute residual is {summary['primary_validation_max_absolute_residual']:.12g}.
All raw tensor/projection identities pass; largest normalized discrepancy is
{summary['maximum_tensor_normalized_error']:.12g}. The 72 eigenbasis sentinels use
spectral IDs [0,24,48,72], indices [0,15,31], and all six raw components;
maximum absolute disagreement is {summary['maximum_raw_eigenbasis_absolute']:.12g}.

Each groups/NNN/COEFFICIENT_FREEZE.json binds its spectrum, primary beta, d, b,
calibration hashes, design and source identities before x;yy agreement is
examined. Validation raw evaluation is blocked until the matching freeze and
transfer pass exist. Administrative event/hash review confirms this ordering
for all 128 groups and zero post-freeze coefficient updates. All 8192 measured
local responses are now exposed. The geometries were already known: these are
new-spectrum measurements with within-spectrum response-withheld controls,
not independent geometry-family final tests.

## Preserved diagnostic failures and derivative sensitivity

At the four prescribed sentinels only, both unextrapolated feature backends
were fitted with the same primary calibration scales and raw labels:

{diagnostic_table}

All eight diagnostic calibration fits miss the 1e-8 residual target; three
also miss the 1e-6 subset-discrepancy target. Their 16 transfer-component and
16 validation-component predictions also miss 1e-8. These are retained in
diagnostic_failures.json and the full per-spectrum records. They are predeclared
diagnostics, not alternative primary results selected by fit quality.

For every measured spectrum, the frozen primary beta was also applied to
fine-step features without refitting. Relative-to-signal changes of validation
predictions range from {summary['validation_derivative_sensitivity_min_relative']:.12g}
to {summary['validation_derivative_sensitivity_max_relative']:.12g}. These
sensitivities exceed the primary residuals and are not statistical confidence
intervals or certified continuum error bars. Full/subset beta and theta,
their differences, d and b are preserved in per-spectrum NPZ files; the
original/fine/Richardson physical coefficient sequence is also serialized as CSV.
Tiny coefficients remain full-precision numerical measurements, not exact zeros.

## Code, focused tests and execution

Added a benchmark-independent positive-affine jet/homogeneous-tensor helper,
the thin T006 adapter, task configuration, bounded runner entry, six focused
tests and an administrative packager. The tests cover affine polynomial jets,
structural scaling, reserved-ID blocking, validation freeze/transfer blocking,
calibration-only normalization/restoration and generic tomography/import reuse.
All six tests passed; 3180 primary/control pipeline records passed. No numerical
repair was needed. The raw evaluator, generic projector/tomography, T004 grammar
and every earlier qgeom source are unchanged.

After the first 64 groups, an additional execution driver was prospectively
hashed in EXECUTION_ADJUSTMENT.json. It calls the exact same measure_one gates
for IDs 64..127 and the same final resource checks, omitting only duplicate
combined-array serialization. No original scientific source, design, limits or
per-spectrum gate changed. The final command completed in 25.24438210000517
seconds under its 26.9-second limit. The coefficient CSV was subsequently
assembled by standard-library I/O from saved freeze values; raw arrays remain
in their complete per-spectrum files. No scientific calculation was moved into
unaccounted administrative time. No successful response or solve was repeated.

EXECUTED_COMMANDS.md lists the three actual accounted commands. Each execution
directory preserves command/environment, stdout/stderr, timing and RSS.
source/ contains the exact frozen scientific snapshot; its only extra execution
file is the separately hashed tail driver. changes.patch shows only this task's
changes against task-start snapshots, preserving earlier uncommitted work.

## Data layout and reproduction from saved measurements

coefficient_table.csv has exactly 128 rows and metadata plus 11 original-unit
beta columns, with no reserved targets. spectral_parameters.csv and the design
freeze contain all 160 parameter rows. groups/000 through groups/127 contain
raw/Hall/Ohmic arrays for calibration and validation, indices, coefficients,
scales, freezes, predictions, residuals, singular values, checks and immutable
completion hashes. Each raw stage has shape (32,2,2,2), tensor axes a,b,c and
x=0,y=1. No combined raw array is needed to reconstruct the full data.

base_features.npz contains three arrays of shape (64,11,2,2,2). For a measured
row, scale column j by lambda**degree[j], using feature_reconstruction.json;
contract its yxx or xyy component with that row's frozen beta. This reconstructs
every primary prediction without invoking a raw backend. Both step arrays and
all saved fine-feature sensitivity predictions are retained. array_metadata.json.gz
records exact saved shapes/dtypes. Source/input hashes and all 129 production
freezes are verified. Synthetic validation-gate fixture files under execution/
are labeled test fixtures, not physical spectra or production freezes.

## Accounting, preservation and limitations

Task scientific/test/control use: **{seconds:.12f}/60 seconds** across three
commands. Project cumulative use: **{total:.12f}/900 seconds**, remaining
**{900-total:.12f} seconds**. No prior ledger entry changed and all STARTED
events have terminal records. Counts: 49152 production scalar components,
72 eigenbasis controls, 384 primary plus 24 diagnostic solves, 12 transformed
geometry probes times nine locations, zero synthetic raw evaluations, zero
reserved responses, zero new BZ grids and zero function fits.

CPU only, two numerical thread limits, one worker. Maximum recorded worker RSS
is {summary['maximum_recorded_worker_RSS_bytes']} bytes; the 2 GiB target is advisory.
Python 3.13.1, NumPy {design['versions']['numpy']}, SciPy {design['versions']['scipy']}.
No install, subagent, source download, paid API, GPU, commit or push occurred.
AI usage is unavailable. Administrative serialization, hash verification and
packaging are distinct from the accounted scientific/test subprocess time.

All {preserved['protected_evidence.json']} protected prior output files and
{preserved['prior_source_hashes.json']} prior qgeom source files match their
preflight hashes. The {len(source)} original snapshot entries, the separate
execution-driver hash, all complete group artifacts, prior task state fields
and the entire ledger prefix are verified. Compact packaging is checked against
10 MiB, and retained task-local artifacts against 25 MiB, including work,
unpacked return and ZIP; byte counts are saved in the archive validation sidecar.

The unresolved pi^2 normalization convention and unvalidated finite-temperature
integration remain. This positive result supports a measured local coefficient
table only, at fixed Gamma=.18 and T=0 over the sampled domain. It is not a
continuous-domain accuracy certificate, symbolic identity, arbitrary-Gamma
formula, new-geometry generalization result or periodic integrated NLHE result.
No integration-by-parts rewrite or normalization correction was attempted.

## One proposed next step — not executed

After online review, separately authorize a bounded independent generic symbolic
search on the 96 training rows with selection on the 32 development rows.
Keep all 32 reserved spectral targets closed until a later candidate-function
freeze and separate authorization. No such search or reserved response
evaluation was started. Stop for review; unused budget is not authorization.
'''
    (OUT / 'report.md').write_text(report, encoding='utf-8')
    doc = f'''# Ulrich spectral coefficient table — T006

**ULRICH_NLHE_T006 v1.0: COEFFICIENT_TABLE_READY.** All 128 permitted spectra
passed primary calibration, subset stability, rank, frozen x;yy transfer and
response-withheld y;xx/x;yy gates. Worst withheld relative L2 error:
{summary['primary_validation_max_relative_L2']:.12g} (limit 1e-8).

The full 11-coordinate table has 96 future-function training and 32 development
rows. Another 32 spectral rows remain parameter-only and unevaluated. The
geometry bank is previously exposed. No energy function, symbolic expression,
neural model or spline has been fitted, and no exact identity is claimed.

The 12 prescribed affine controls and six focused tests passed. All eight
unextrapolated diagnostic calibration fits fail 1e-8 and are preserved. The
primary backend was fixed before responses. Finite-step derivative sensitivity,
normalization, finite-T and integrated-signal limitations remain.

Counts: 49152 raw scalar components, 72 eigenbasis checks, 408 solves and 108
transformed geometry locations. No repair; one prospective execution adjustment
omitted duplicate array packing without changing scientific gates. Task use
{seconds:.12f}/60 seconds; cumulative {total:.12f}/900.

See the [full return](../workflow/outbox/ULRICH_NLHE_T006_return.zip) and
[report](../workflow/outbox/ULRICH_NLHE_T006/report.md) for data, failures,
source/diff, commands, hashes and accounting. T003/T004/T005 outcomes remain
unchanged. Stop for review; no next task or push is authorized.
'''
    (ROOT / 'docs/ULRICH_NLHE_SPECTRAL_TABLE.md').write_text(doc, encoding='utf-8')
    p = ROOT / 'README.md'; text = p.read_text(encoding='utf-8')
    assert '## Getting started' in text and 'docs/ULRICH_NLHE_SPECTRAL_TABLE.md' not in text
    text = text.replace('## Getting started',
        'The [Ulrich spectral coefficient table](docs/ULRICH_NLHE_SPECTRAL_TABLE.md)\n'
        'is **COEFFICIENT_TABLE_READY**: 128 measured spectra pass the primary gates;\n'
        '32 reserved spectra remain unevaluated. Energy-function discovery has not\n'
        'been performed.\n\n## Getting started', 1)
    p.write_text(text, encoding='utf-8')
    p = ROOT / 'AGENTS.md'; text = p.read_text(encoding='utf-8')
    marker = 'new task-local data target <=25 MiB, preserve partial/failure data, then stop.\n'
    assert marker in text
    completion = f'''
T006 completed COEFFICIENT_TABLE_READY. The 128 spectra (96 future-function
training, 32 development) pass every primary gate; worst response-withheld
relative L2 {summary['primary_validation_max_relative_L2']:.12g}, below 1e-8. All 32 reserved spectra
remain parameter-only UNEVALUATED. Six tests and 3180 pipeline checks passed.
All eight unextrapolated diagnostic calibration failures are preserved.
Counts: 49152 raw scalar components, 72 eigenbasis controls, 408 solves and
108 geometry locations. No repair; one prospectively hashed execution driver
omitted duplicate array packing, preserving all per-spectrum gates and data.
Task {seconds:.12f}/60 seconds; cumulative {total:.12f}/900.
Read docs/ULRICH_NLHE_SPECTRAL_TABLE.md and current_ulrich_spectral_table_task.
No coefficient-function fitting, symbolic search or neural training occurred.
T003/T004/T005 results, normalization caveats and prior failures are unchanged.
Measured responses are now exposed; these are known-geometry controls, not new
geometry-family final tests. Stop for review. No next task or push authorized.
'''
    p.write_text(text.replace(marker, marker + completion, 1), encoding='utf-8')

    for p in WORK.iterdir():
        if p.is_file():
            copy(p, OUT / p.name)
    for directory in ('before', 'groups'):
        shutil.copytree(WORK / directory, OUT / directory)
    shutil.copytree(WORK / 'executed_source', OUT / 'source')
    copy(ROOT / 'scripts/run_ulrich_t006_tail.py', OUT / 'source/scripts/run_ulrich_t006_tail.py')
    for name in ('package_ulrich_t006.py', 'package_ulrich_t005.py', 'package_ulrich_t004.py'):
        copy(ROOT / 'scripts' / name, OUT / 'administration' / name)
    shutil.copytree(ROOT / 'workflow/inbox/ULRICH_NLHE_T006_SPECTRAL_TABLE_HANDOFF', OUT / 'handoff')
    copy(ROOT / 'workflow/outbox/ULRICH_NLHE_T005/T004_inputs/canonical_basis_mapping.json', OUT / 'canonical_basis_mapping.json')
    copy(ROOT / 'docs/ULRICH_NLHE_SOURCE_NORMALIZATION.md', OUT / 'source_context/ULRICH_NLHE_SOURCE_NORMALIZATION.md')
    for c in commands:
        shutil.copytree(WORK / c['attempt_id'], OUT / 'execution' / c['attempt_id'])
    save(OUT / 'executed_commands.json', commands)
    exe = read(WORK / 'versions.json')['executable'].replace('\\', '/')
    text = ['# Actually executed reproduction commands', '', f'Working directory: `{ROOT}`.', '',
        'All three commands below actually ran, in order, under the cumulative runner.',
        'The source snapshot preceded preparation; the first command froze the spectral',
        'design before any response labels, as recorded in events.jsonl.',
        'The final driver was separately frozen before its execution; no scientific',
        'settings or per-point gates changed. The live task is now closed.',
        'A future replay requires separate authorization and an isolated preserved',
        'snapshot. Never reset or bypass the cumulative ledger.', '', '```powershell']
    for c in commands:
        info = read(WORK / c['attempt_id'] / 'command.json')
        text.append(f"& '{exe}' -B scripts/run_framework_checks.py --task {TASK} --timeout {info['timeout_seconds']:g} {c['attempt_id']} " + ' '.join(info['command'][2:]))
    text += ['```', '', 'execution/ preserves each command, environment, output, timing and RSS.',
        'source/ preserves the exact frozen code. EXECUTION_ADJUSTMENT.json binds',
        'the additional tail driver; source_manifest.json binds the original files.',
        'The final command used the unchanged per-point method for IDs 64..127.',
        'administration/package_ulrich_t006.py assembled saved records without numerical code.',
        'execution/table-prepare-01/validation_gate_fixture is a synthetic access-control test fixture.']
    (OUT / 'EXECUTED_COMMANDS.md').write_text('\n'.join(text) + '\n', encoding='utf-8')
    save(OUT / 'cache_and_source_provenance.json', dict(task_id=TASK,
        input_hashes=plan['input_hashes'], source_hashes=source,
        extra_driver_sha256=adjustment['driver_sha256'], design_sha256=adjustment['original_design_sha256'],
        coefficient_freeze_hashes=freeze_hashes, prior_protected_file_counts=preserved,
        handoff_sha256=read(WORK / 'PREFLIGHT.json')['handoff_sha256']))
    save(OUT / 'array_metadata.json', dict(files={p.relative_to(OUT).as_posix(): npz_headers(p) for p in sorted(OUT.rglob('*.npz'))},
        canonical_order=names, tensor_axes='a,b,c with x=0,y=1',
        base_features_shape='64 local probes,11 canonical channels,a,b,c',
        raw_stage_shape='32 stage-local probes,a,b,c', calibration_local_indices=list(range(32)),
        validation_local_indices=list(range(32, 64)), subset_order=['0..15', '16..31'],
        primary_backend=PRIMARY, physical_coefficients='beta=b*theta/d, no centering',
        feature_reconstruction_file='feature_reconstruction.json', reserved_target_arrays_absent=True))
    edited = ['AGENTS.md', 'README.md', 'scripts/run_framework_checks.py', 'workflow/state.json', 'workflow/budget_ledger.csv']
    added = ['configs/ULRICH_NLHE_T006.json', 'src/qgeom/core/affine.py',
        'src/qgeom/benchmarks/ulrich_nlhe/spectral_table_run.py', 'tests/test_ulrich_spectral_table.py',
        'scripts/run_ulrich_t006_tail.py', 'scripts/package_ulrich_t006.py', 'docs/ULRICH_NLHE_SPECTRAL_TABLE.md']
    diff = []
    for path in edited + added:
        previous = (WORK / 'before' / path).read_text(encoding='utf-8').splitlines(True) if path in edited else []
        current = (ROOT / path).read_text(encoding='utf-8').splitlines(True)
        diff.extend(difflib.unified_diff(previous, current, fromfile='a/' + path if previous else '/dev/null', tofile='b/' + path))
    (OUT / 'changes.patch').write_text(''.join(diff), encoding='utf-8')
    save(OUT / 'changed_files.json', dict(modified=edited, added=added,
        baseline='Task-start snapshots; previous uncommitted changes preserved'))
    for path in ['AGENTS.md', 'README.md', 'workflow/state.json', 'workflow/budget_ledger.csv', 'docs/ULRICH_NLHE_SPECTRAL_TABLE.md']:
        copy(ROOT / path, OUT / 'live' / path)
    whitespace = subprocess.run(['git', 'diff', '--check', '--', *edited], cwd=ROOT, capture_output=True, text=True)
    save(OUT / 'static_diff_check.json', dict(returncode=whitespace.returncode, stdout=whitespace.stdout, stderr=whitespace.stderr))
    assert whitespace.returncode == 0, whitespace.stdout
    save(OUT / 'git_after.json', dict(head=git('rev-parse', 'HEAD'), branch=git('branch', '--show-current'),
        status=git('status', '--short'), no_commit_or_push=True))
    finalize_return(added)


def finalize_return(added):
    """Archive saved evidence; also used after an administrative storage adjustment."""
    archive = OUT.parent / (TASK + '_return.zip')
    temporary = OUT.parent / (TASK + '_return.packaging.zip')
    assert not temporary.exists()
    if archive.exists():
        validation = archive.with_suffix('.validation.json')
        expected = read(validation)['sha256'] if validation.exists() else read(OUT / 'PACKAGING_ADJUSTMENT.json')['initial_archive_sha256']
        assert sha(archive) == expected
    compact_metadata()
    manifest = {p.relative_to(OUT).as_posix(): sha(p) for p in sorted(OUT.rglob('*'))
        if p.is_file() and p != OUT / 'MANIFEST_SHA256.json'}
    save(OUT / 'MANIFEST_SHA256.json', manifest)
    with zipfile.ZipFile(temporary, 'x', compression=zipfile.ZIP_DEFLATED, compresslevel=6) as z:
        for p in sorted(OUT.rglob('*')):
            if p.is_file():
                z.write(p, p.relative_to(OUT).as_posix())
    assert temporary.stat().st_size <= 10 * 1024**2
    with zipfile.ZipFile(temporary) as z:
        assert z.testzip() is None
        assert all(hashlib.sha256(z.read(p)).hexdigest() == h for p, h in manifest.items())
        assert z.read('live/workflow/state.json') == (ROOT / 'workflow/state.json').read_bytes()
        assert z.read('live/workflow/budget_ledger.csv') == (ROOT / 'workflow/budget_ledger.csv').read_bytes()
        assert gzip.decompress(z.read('protected_evidence.json.gz')) == (WORK / 'protected_evidence.json').read_bytes()
        json.loads(gzip.decompress(z.read('array_metadata.json.gz')))
        count = len(z.namelist())
    size = lambda directory: sum(p.stat().st_size for p in directory.rglob('*') if p.is_file())
    work_bytes = size(WORK); out_bytes = size(OUT)
    # Count duplicated work/return evidence conservatively, even cached input copies.
    retained = work_bytes + out_bytes + temporary.stat().st_size + sum((ROOT / p).stat().st_size for p in added)
    retained += size(ROOT / 'workflow/inbox/ULRICH_NLHE_T006_SPECTRAL_TABLE_HANDOFF')
    assert retained + 8192 <= 25 * 1024**2, retained
    temporary.replace(archive)  # Replace only the hash-verified, incomplete task-owned archive.
    summary = read(OUT / 'summary_metrics.json')
    result = dict(task_id=TASK, status=summary['status'], archive=str(archive), sha256=sha(archive),
        bytes=archive.stat().st_size, entries=count, CRC_passed=True, manifest_verified=True,
        state_and_ledger_match_live=True, work_bytes=work_bytes, unpacked_return_bytes=out_bytes,
        retained_bytes_including_work_return_archive_new_source_and_handoff=retained,
        return_under_10_MiB=True, retained_data_under_25_MiB=True, previous_evidence_preserved=True,
        reserved_spectra_unevaluated=True, scientific_seconds=summary['scientific_test_seconds'],
        project_cumulative_seconds=summary['project_cumulative_seconds'],
        metadata_compression='array_metadata.json.gz and protected_evidence.json.gz; lossless JSON',
        next_task_started=False)
    save(archive.with_suffix('.validation.json'), result)
    print(json.dumps(result, indent=2))


def resume_packaging():
    """Resume only the completed data's packaging, never main's science/state audit."""
    archive = OUT.parent / (TASK + '_return.zip')
    assert OUT.exists() and archive.exists() and not archive.with_suffix('.validation.json').exists()
    adjustment = dict(task_id=TASK, utc=datetime.now(timezone.utc).isoformat(),
        kind='administrative_storage_adjustment', scientific_repair=False, numerical_recomputation=False,
        failed_command='python -B scripts/package_ulrich_t006.py',
        original_failure='AssertionError: 27567842; retained bytes exceeded 25 MiB (26214400 bytes)',
        failed_after='Scientific preservation, stage ordering, archive CRC and payload hashes passed',
        initial_archive_sha256=sha(archive), initial_archive_bytes=archive.stat().st_size,
        remedy='Lossless gzip serialization of two large JSON metadata files; preserve all contents and arrays',
        budget_ledger_unchanged=True, state_unchanged=True)
    save(WORK / 'PACKAGING_ADJUSTMENT.json', adjustment)
    save(OUT / 'PACKAGING_ADJUSTMENT.json', adjustment)
    (OUT / 'packaging_failure.txt').write_text(
        'Administrative package attempt 1, exit 1:\n'
        'Traceback: scripts/package_ulrich_t006.py, main, retained-data size assertion.\n'
        'AssertionError: 27567842\n'
        'The original limit was 25 * 1024**2 = 26214400 bytes.\n'
        'No scientific command, test, fit or raw response was rerun.\n', encoding='utf-8')
    p = OUT / 'report.md'
    text = p.read_text(encoding='utf-8').replace('array_metadata.json\n', 'array_metadata.json.gz\n')
    marker = '## One proposed next step — not executed\n'
    note = '''## Administrative packaging adjustment

The first archive passed CRC and payload hashes, but the combined retained
work, unpacked return, archive, new source and handoff totaled 27,567,842 bytes,
above the unchanged 26,214,400-byte (25 MiB) target. The size-check failure is
preserved in packaging_failure.txt and PACKAGING_ADJUSTMENT.json. Two large
JSON metadata files are now stored as lossless gzip: array_metadata.json.gz
and protected_evidence.json.gz. Their full contents are retained; all scientific
arrays, gates, source identities, state and budgets are unchanged. No numerical
work or scientific test was repeated. The compact archive is verified again,
and final exact sizes are in ULRICH_NLHE_T006_return.validation.json beside it.

'''
    assert marker in text and '## Administrative packaging adjustment' not in text
    p.write_text(text.replace(marker, note + marker, 1), encoding='utf-8')
    copy(ROOT / 'scripts/package_ulrich_t006.py', OUT / 'administration/package_ulrich_t006.py')
    changes = read(OUT / 'changed_files.json')
    diff = []
    for path in changes['modified'] + changes['added']:
        previous = (WORK / 'before' / path).read_text(encoding='utf-8').splitlines(True) if path in changes['modified'] else []
        current = (ROOT / path).read_text(encoding='utf-8').splitlines(True)
        diff.extend(difflib.unified_diff(previous, current, fromfile='a/' + path if previous else '/dev/null', tofile='b/' + path))
    (OUT / 'changes.patch').write_text(''.join(diff), encoding='utf-8')
    finalize_return(changes['added'])


if __name__ == '__main__':
    if sys.argv[1:] == ['--resume-packaging']:
        resume_packaging()
    else:
        assert not sys.argv[1:]
        main()
