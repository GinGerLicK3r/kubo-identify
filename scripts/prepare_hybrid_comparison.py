"""Freeze a small comparison and register accounting; no numerical imports."""
import hashlib
import itertools
import json
from pathlib import Path
import shutil
import subprocess

ROOT = Path(__file__).resolve().parents[1]
TASK = 'QGEOM_HYBRID_Q1_PILOT_20261022'

def save(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=2, allow_nan=False)+'\n', encoding='utf-8')

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def main():
    state_path = ROOT/'workflow/state.json'
    state = json.loads(state_path.read_text(encoding='utf-8'))
    if TASK in state['per_task_consumption']:
        raise SystemExit('Task already registered; inspect/reuse existing results')
    if state['unreconciled_runs'] or state['remaining_project_seconds'] < 60:
        raise SystemExit('Reconciliation or budget prevents this frozen pilot')
    before = ROOT/'workflow/work'/TASK/'before'
    before.mkdir(parents=True, exist_ok=False)
    for name in ('workflow/state.json', 'workflow/budget_ledger.csv'):
        target = before/name
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(ROOT/name, target)
    text = (ROOT/'configs/Q1_2B_ID001.json').read_text(encoding='utf-8')
    old = json.loads(text)
    rows = lambda delta, values: [list(row) for row in itertools.product(delta, values, values)]
    config = dict(
        task_id=TASK, version='1.0',
        information_regime='known Q1 benchmark; raw labels independent; no blind-discovery claim',
        colleague_commit='82601666d111b70e87805df7a5553cbe5b177708',
        geometry_ids_train=[f'I{i:02}' for i in range(1, 9)],
        geometry_ids_transfer=[f'I{i:02}' for i in range(9, 13)],
        textures=old['textures'][:12], anchor=[0., 0.],
        geometry_exposure='All twelve reused ID001 textures were already exposed. Transfer is a control, not fresh Hamiltonian evidence.',
        spectral_names=['Delta', 'Sx', 'Sy'],
        geometry_names=['gxy', 'gxx', 'dx_gxy', 'dy_gxx'],
        domain=[[1.5, 4.5], [-.6, .6], [-.6, .6]],
        spectra=dict(
            train=rows([1.5+.375*i for i in range(9)], [-.6, -.2, .2, .6]),
            validation=rows([1.5+.375*(i+.5) for i in range(8)], [-.4, 0., .4]),
            test=rows([1.5+.375*(i+.25) for i in range(8)], [-.5, .1, .5])),
        model='H=(Sx*sin(kx)+Sy*sin(ky))/2 I + Delta/2 n(k).sigma; positive constant gap, periodic angular textures',
        tomography=dict(subsets=[list(range(4)), list(range(4,8))],
                        max_condition=1e5, max_subset_condition=1e6,
                        max_residual=1e-10, max_subset_discrepancy=1e-9,
                        imaginary_tolerance=1e-10),
        sparse=dict(lasso_points=31, lasso_decades=5,
                    lasso=dict(kkt_normalized_tolerance=1e-9, max_sweeps=200000, polish_every=5),
                    ridge=dict(relative_penalties=[1e-8, 1e-6, 1e-4, 1e-2, 1.]),
                    selection=dict(response_relative_limit=1e-8, tie_tolerance=1e-12)),
        smooth=dict(degree=3, n_basis=[7,4,4], coordinate_warp='identity',
                    energy_scale=1., lambda_path=[0.,1e-8,1e-5],
                    all_raw_coordinates_for_all_four_outputs=True,
                    inverse_gap_or_target_formula_input=False),
        limits=dict(task_seconds=60, command_seconds=25, threads=2, workers=1,
                    project_seconds=1200),
        gates=dict(geometry_absolute=1e-11, spectral_absolute=1e-11,
                   sparse_response_relative=1e-8, smooth_response_relative=.01,
                   smooth_nonzero_coefficient_relative=.01,
                   constant_zero_absolute=1e-9, serialization_absolute=1e-13),
        finite_q_check=dict(geometry_id='I01', coordinate=[3.,.2,-.3],
                            steps=[.002,.001], relative_limit=1e-4),
        final_diagnostics='Reference coefficient law evaluated only after predictor freeze; no coefficient diagnostic target enters training or selection.',
    )
    config_path = ROOT/'configs'/f'{TASK}.json'
    save(config_path, config)
    tracked = subprocess.check_output(['git','ls-files','-z','src/qgeom','configs/Q1_2B_ID001.json'], cwd=ROOT).decode().rstrip('\0').split('\0')
    save(before/'protected_sha256.json', {name:sha(ROOT/name) for name in tracked})
    save(ROOT/'workflow/work'/TASK/'PLAN_FREEZE.json', dict(
        task_id=TASK, config_sha256=sha(config_path), parent_commit=subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT).decode().strip(),
        starting_cumulative_seconds=state['cumulative_numerical_subprocess_seconds'],
        reused_prior_results=['QGEOM_PHU_REPRO_20261022','QGEOM_EXAMPLES_PUBLICATION_20261021'],
        prior_task_statuses_preserved=True, labels_computed=False,
        study_config_frozen_before_computation=True))
    state['state_version'] += 1
    state['authorized_task_ids'].append(TASK)
    state['per_task_consumption'][TASK] = dict(status='IMPLEMENTING', numerical_subprocess_seconds=0.,
        task_limit_seconds=60, command_limit_seconds=25, repair_cycles_consumed=0, test_commands=0)
    state['current_hybrid_comparison_task'] = dict(task_id=TASK, status='IMPLEMENTING',
        user_request='can you combine his method with ours, and compare which one could be more general in future',
        branch='feature/hybrid-geometry-learning-2026-10-22',
        config_sha256=sha(config_path), task_limit_seconds=60, command_limit_seconds=25,
        previous_active_task=state['active_task_id'], scientific_acceptance_changed=False,
        starting_cumulative_seconds=state['cumulative_numerical_subprocess_seconds'],
        existing_exposure_preserved=True)
    save(state_path, state)
    print('Registered', TASK, 'within existing cumulative ceiling; no numerical execution.')

if __name__ == '__main__':
    main()
