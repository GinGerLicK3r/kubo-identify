"""Bounded maintenance tests; append to the existing scientific budget ledger."""
import argparse
import csv
import json
import os
from pathlib import Path
import subprocess
import sys
import time
import uuid
from run_support import ROOT, STATE, THREAD_ENV, WindowsJob, peak_memory, append_event, save_json, utc_now

TASK = 'QGEOM_FRAMEWORK_REORG'
PHU_REPRO_TASK = 'QGEOM_PHU_REPRO_20261022'
HYBRID_TASK = 'QGEOM_HYBRID_Q1_PILOT_20261022'
HARMONIC_TASK = 'QGEOM_EFIELD35_PILOT_20261022'
FLAT_TASK = 'QGEOM_FLAT_E5_DISCOVERY_20261023'
ALGEBRA_TASK = 'QGEOM_FLAT_E5_ALGEBRA_20261024'
SELECTION_TASK = 'Q1_2B_SELECTION001'


def run():
    parser = argparse.ArgumentParser()
    parser.add_argument('--task',default=TASK,choices=('Q1_SLIDE5_DISTILL','Q2_GEOMETRY_NN_VERIFY','Q2_GEOMETRY_NN_FULL','Q2_GEOMETRY_NN','Q1_GEOMETRY_NN_REFINE','Q1_GEOMETRY_NN_TUNE','GEOMETRIC_ML_VARIANTS','GEOMETRIC_EXPORT','GEOMETRIC_COMPLETE','GEOMETRIC_SIMPLIFY','PSE_SYMQ_REPORT','PSE_ENV_CHECK','PSE_Q2_COMPARE','Q2_SAMPLING_REPORT','ADAPTIVE_Q2_L1','Q2_SAMPLING_L1_DIAGNOSTIC','ADAPTIVE_Q2_SAMPLING','ADAPTIVE_KUBO_PLOT','ADAPTIVE_KUBO_ONLINE','ADAPTIVE_KUBO_SAMPLING','PHYSO_TIME_PILOT','GENERAL_ENERGY_CHALLENGE','GENERAL_ENERGY_AUDIT','GENERAL_ENERGY_BENCH_V2','GENERAL_ENERGY_BENCH','Q2_PHYSO_SEPARATE','Q2_PHYSO_INVARIANT','Q2_PHYSO_VALIDATE','Q2_PHYSO_PILOT','Q2_RATIONAL_TRAIN','Q2_PERIODIC_47','Q2_NAMED_SEARCH','Q2_NAMED_HELDOUT','Q2_FULL_DISCOVERY','Q2_REFERENCE_COMPARE','Q2_NAMED_FULL','Q2_RAW_AUDIT','Q2_RAW_COMPONENT','Q1_GAP_PRUNE','Q1_STAGED_AUDIT','Q1_STAGED_ENERGY','Q1_RAW_ENERGY','DC_CHART_CURVED','DC_CHART_CHECK','DC_QPAIR_BZ','DC_KUBO_QPAIR','DC_QPAIR_AV','Q1_SYMBOLIC_COMPARE','Q1_RATIONAL',SELECTION_TASK,ALGEBRA_TASK,FLAT_TASK,TASK,'XIANG_FF_T001','OPTICAL_T001','OPTICAL_T002','OPTICAL_T002R','OPTICAL_T003_METHOD_DEV','OPTICAL_SYMBOLIC_T001','ULRICH_NLHE_KUBO_T001','ULRICH_NLHE_T002','ULRICH_NLHE_T003','ULRICH_NLHE_T004','ULRICH_NLHE_T005','ULRICH_NLHE_T006','ULRICH_NLHE_T007','ULRICH_NLHE_T007R_SOLVER_AUDIT','QGEOM_CODE_CLEANUP','ULRICH_NLHE_T007S_STRUCTURED_SPECTRAL','ULRICH_NLHE_T007S_CACHE_REPAIR','ULRICH_NLHE_T008','ULRICH_NLHE_T009','QGEOM_BASELINE_NLOM_T001','QGEOM_NLOM_T001R','QGEOM_EXAMPLES_PUBLICATION_20261021',PHU_REPRO_TASK,HYBRID_TASK,HARMONIC_TASK))
    parser.add_argument('--phase',choices=('A','B'))
    parser.add_argument('--timeout',type=float)
    parser.add_argument('label')
    parser.add_argument('command', nargs=argparse.REMAINDER)
    args = parser.parse_args()
    command = [sys.executable, '-B'] + args.command
    state = json.loads(STATE.read_text())
    task_id=args.task
    task = state['per_task_consumption'][task_id]
    with (ROOT/'workflow/budget_ledger.csv').open(newline='',encoding='utf-8') as stream:
        rows=list(csv.DictReader(stream))
    started={r['command_id'] for r in rows if r['status']=='STARTED'}
    finished={r['command_id'] for r in rows if r['status']!='STARTED'}
    if started-finished: raise RuntimeError('Unmatched ledger STARTED event requires reconciliation')
    state['cumulative_numerical_subprocess_seconds']=max(state['cumulative_numerical_subprocess_seconds'],
        sum(float(r['elapsed_seconds']) for r in rows if r['status']!='STARTED'))
    if state.get('unreconciled_runs'):
        raise RuntimeError('Reconcile prior run before proceeding')
    task_rows=[r for r in rows if r['task_id']==task_id and r['status']!='STARTED']
    task['numerical_subprocess_seconds']=max(task['numerical_subprocess_seconds'],sum(float(r['elapsed_seconds']) for r in task_rows))
    ceiling=600.
    if task_id in ('Q1_SLIDE5_DISTILL','Q2_GEOMETRY_NN_VERIFY','Q2_GEOMETRY_NN_FULL','Q2_GEOMETRY_NN','Q1_GEOMETRY_NN_REFINE','Q1_GEOMETRY_NN_TUNE','GEOMETRIC_ML_VARIANTS','GEOMETRIC_EXPORT','GEOMETRIC_COMPLETE','GEOMETRIC_SIMPLIFY','PSE_SYMQ_REPORT','PSE_ENV_CHECK','PSE_Q2_COMPARE','Q2_SAMPLING_REPORT','ADAPTIVE_Q2_L1','Q2_SAMPLING_L1_DIAGNOSTIC','ADAPTIVE_Q2_SAMPLING','ADAPTIVE_KUBO_PLOT','ADAPTIVE_KUBO_ONLINE','ADAPTIVE_KUBO_SAMPLING','PHYSO_TIME_PILOT','GENERAL_ENERGY_CHALLENGE','GENERAL_ENERGY_AUDIT','GENERAL_ENERGY_BENCH_V2','GENERAL_ENERGY_BENCH','Q2_PHYSO_SEPARATE','Q2_PHYSO_INVARIANT','Q2_PHYSO_VALIDATE','Q2_PHYSO_PILOT','Q2_RATIONAL_TRAIN','Q2_PERIODIC_47','Q2_NAMED_SEARCH','Q2_NAMED_HELDOUT','Q2_FULL_DISCOVERY','Q2_REFERENCE_COMPARE','Q2_NAMED_FULL','Q2_RAW_AUDIT','Q2_RAW_COMPONENT','Q1_GAP_PRUNE','Q1_STAGED_AUDIT','Q1_STAGED_ENERGY','Q1_RAW_ENERGY',SELECTION_TASK, 'Q1_RATIONAL','Q1_SYMBOLIC_COMPARE','DC_QPAIR_AV','DC_KUBO_QPAIR','DC_QPAIR_BZ','DC_CHART_CHECK','DC_CHART_CURVED'):
        ceiling = float(state['project_numerical_ceiling_seconds'])
        if task['status'] != 'IMPLEMENTING' or args.command != [dict(Q1_SLIDE5_DISTILL='scripts/distill_slide5_network.py',Q2_GEOMETRY_NN_VERIFY='scripts/verify_q2_geometry_network.py',Q2_GEOMETRY_NN_FULL='scripts/run_q2_geometry_network_full.py',Q2_GEOMETRY_NN='scripts/run_q2_geometry_network.py',Q1_GEOMETRY_NN_REFINE='scripts/refine_geometry_network.py',Q1_GEOMETRY_NN_TUNE='scripts/tune_geometry_network.py',GEOMETRIC_ML_VARIANTS='scripts/compare_geometric_ml_variants.py',GEOMETRIC_EXPORT='scripts/export_geometric_simplification.py',GEOMETRIC_COMPLETE='scripts/complete_geometric_simplification.py',GEOMETRIC_SIMPLIFY='scripts/run_geometric_simplification.py',PSE_SYMQ_REPORT='scripts/report_pse_symq.py',PSE_ENV_CHECK='scripts/pse_environment_check.py',PSE_Q2_COMPARE='scripts/pse_q2_compare.py',Q2_SAMPLING_REPORT='scripts/report_q2_sampling.py',ADAPTIVE_Q2_L1='scripts/adaptive_q2_l1.py',Q2_SAMPLING_L1_DIAGNOSTIC='scripts/refit_q2_sampling_l1.py',ADAPTIVE_Q2_SAMPLING='scripts/adaptive_q2_sampling.py',ADAPTIVE_KUBO_PLOT='scripts/plot_adaptive_sampling.py',ADAPTIVE_KUBO_ONLINE='scripts/audit_adaptive_online.py',ADAPTIVE_KUBO_SAMPLING='scripts/adaptive_kubo_sampling.py',PHYSO_TIME_PILOT='scripts/pilot_physo_time_response.py',GENERAL_ENERGY_CHALLENGE='scripts/challenge_general_energy.py',GENERAL_ENERGY_AUDIT='scripts/audit_general_energy.py',GENERAL_ENERGY_BENCH_V2='scripts/benchmark_general_energy.py',GENERAL_ENERGY_BENCH='scripts/benchmark_general_energy.py',Q2_PHYSO_SEPARATE='scripts/prepare_physo_separated.py',Q2_PHYSO_INVARIANT='scripts/train_physo_invariant.py',Q2_PHYSO_VALIDATE='scripts/validate_physo_invariant.py',Q2_PHYSO_PILOT='scripts/run_physo_pilot.py',Q2_RATIONAL_TRAIN='scripts/run_q2_rational_train.py',Q2_PERIODIC_47='scripts/check_q2_periodic.py',Q2_NAMED_SEARCH='scripts/run_q2_named_energy_search.py',Q2_NAMED_HELDOUT='scripts/check_q2_named_heldout.py',Q2_FULL_DISCOVERY='scripts/run_q2_full_discovery.py',Q2_REFERENCE_COMPARE='scripts/q2_reference_compare.py',Q2_NAMED_FULL='scripts/run_q2_named_full.py',Q2_RAW_AUDIT='scripts/check_q2_raw_component.py',Q2_RAW_COMPONENT='scripts/run_q2_raw_component.py',Q1_GAP_PRUNE='scripts/run_gap_prune.py',Q1_STAGED_AUDIT='scripts/check_staged_energy.py',Q1_STAGED_ENERGY='scripts/run_staged_energy.py',Q1_RAW_ENERGY='scripts/run_raw_energy.py',DC_CHART_CURVED='scripts/check_dc_chart_reduction.py',DC_CHART_CHECK='scripts/check_dc_chart_reduction.py',DC_QPAIR_BZ='scripts/check_dc_qpair_bz.py',DC_KUBO_QPAIR='scripts/run_dc_kubo_qpair.py',DC_QPAIR_AV='scripts/run_dc_qpair_av.py',Q1_SYMBOLIC_COMPARE='scripts/run_q1_symbolic_compare.py',Q1_RATIONAL='scripts/run_q1_rational.py').get(task_id, 'scripts/run_q1_selection.py')]:
            raise RuntimeError('Selection study requires its registered experiment driver')
        if any(row['status'] == 'PASSED' for row in task_rows):
            raise RuntimeError('The selection study has already produced a completed run')
        remaining = min(task['task_limit_seconds'] - task['numerical_subprocess_seconds'],
                        ceiling - state['cumulative_numerical_subprocess_seconds'])
        timeout = args.timeout if args.timeout is not None else remaining - 0.5
        if not 0 < timeout <= remaining - 0.05:
            raise RuntimeError('Selection study exceeds remaining computation budget')
    elif task_id==ALGEBRA_TASK:
        ceiling=float(state['project_numerical_ceiling_seconds'])
        authorization=state['current_flat_algebra_task']
        if ceiling!=1200 or authorization['task_id']!=task_id or task['status']!='IMPLEMENTING':
            raise RuntimeError('Algebra task missing/closed; reuse saved proof')
        if args.command!=['scripts/prove_flat_optical.py']:
            raise RuntimeError('Only frozen exact algebraic proof is allowed')
        failures=[r for r in task_rows if r['status']!='PASSED']
        if failures:
            repair=ROOT/'workflow/work'/task_id/'REPAIR_01.json'
            if len(failures)>1 or not repair.exists() or failures[0]['command_id'] not in repair.read_text(encoding='utf-8'):
                raise RuntimeError('Preserve failure; diagnosed implementation repair required')
        remaining=min(30.-task['numerical_subprocess_seconds'],ceiling-state['cumulative_numerical_subprocess_seconds'])
        requested=args.timeout if args.timeout is not None else min(19.,remaining-.3)
        if requested<=0 or requested>20 or requested+.05>remaining:
            raise RuntimeError('BUDGET_STOP: algebra proof exceeds remaining allowance')
        timeout=requested
    elif task_id==FLAT_TASK:
        ceiling=float(state['project_numerical_ceiling_seconds'])
        authorization=state['current_flat_optical_task']
        if ceiling!=1200 or authorization['task_id']!=task_id or task['status']!='IMPLEMENTING':
            raise RuntimeError('Flat optical task missing/closed; reuse saved results')
        if args.command not in (['scripts/check_flat_optical.py'], ['scripts/run_flat_optical.py']):
            raise RuntimeError('Only frozen flat optical checks and pilot are allowed')
        failures=[r for r in task_rows if r['status']!='PASSED']
        if failures:
            repair=ROOT/'workflow/work'/task_id/'REPAIR_01.json'
            if len(failures)>1 or not repair.exists() or failures[0]['command_id'] not in repair.read_text(encoding='utf-8'):
                raise RuntimeError('Preserve failure; one diagnosed implementation repair required')
        remaining=min(50.-task['numerical_subprocess_seconds'],ceiling-state['cumulative_numerical_subprocess_seconds'])
        requested=args.timeout if args.timeout is not None else min(24.,remaining-.3)
        if requested<=0 or requested>25 or requested+.05>remaining:
            raise RuntimeError('BUDGET_STOP: flat optical task exceeds remaining allowance')
        timeout=requested
    elif task_id==HARMONIC_TASK:
        ceiling=float(state['project_numerical_ceiling_seconds'])
        authorization=state['current_harmonic_task']
        if ceiling!=1200 or authorization['task_id']!=task_id or task['status']!='IMPLEMENTING':
            raise RuntimeError('Harmonic pilot missing/closed; reuse saved results')
        if args.command not in (['scripts/check_harmonic_current.py'], ['scripts/run_harmonic_pilot.py']):
            raise RuntimeError('Only frozen harmonic checks and pilot are allowed')
        failures=[r for r in task_rows if r['status']!='PASSED']
        if failures:
            repair=ROOT/'workflow/work'/task_id/'REPAIR_01.json'
            if len(failures)>1 or not repair.exists() or failures[0]['command_id'] not in repair.read_text(encoding='utf-8'):
                raise RuntimeError('Preserve failure; one diagnosed implementation repair required')
        remaining=min(task['task_limit_seconds']-task['numerical_subprocess_seconds'],ceiling-state['cumulative_numerical_subprocess_seconds'])
        requested=args.timeout if args.timeout is not None else min(24.,remaining-.3)
        if requested<=0 or requested>25 or requested+.05>remaining:
            raise RuntimeError('BUDGET_STOP: harmonic pilot exceeds remaining allowance')
        timeout=requested
    elif task_id==HYBRID_TASK:
        ceiling=float(state['project_numerical_ceiling_seconds'])
        authorization=state['current_hybrid_comparison_task']
        if ceiling!=1200 or authorization['task_id']!=task_id or task['status']!='IMPLEMENTING':
            raise RuntimeError('Hybrid task missing/closed; reuse saved results')
        if args.command not in (['scripts/check_hybrid_methods.py'], ['scripts/run_hybrid_comparison.py']):
            raise RuntimeError('Only the frozen hybrid checks or comparison are allowed')
        failures=[r for r in task_rows if r['status']!='PASSED']
        if failures:
            repair=ROOT/'workflow/work'/task_id/'REPAIR_01.json'
            if len(failures)>1 or not repair.exists() or failures[0]['command_id'] not in repair.read_text(encoding='utf-8'):
                raise RuntimeError('Preserve failure; one diagnosed implementation repair required')
        remaining=min(60.-task['numerical_subprocess_seconds'],ceiling-state['cumulative_numerical_subprocess_seconds'])
        requested=args.timeout if args.timeout is not None else min(24.,remaining-.3)
        if requested<=0 or requested>25 or requested+.05>remaining:
            raise RuntimeError('BUDGET_STOP: hybrid task exceeds remaining allowance')
        timeout=requested
    elif task_id==PHU_REPRO_TASK:
        ceiling=float(state['project_numerical_ceiling_seconds'])
        authorization=state['current_phu_reproduction_task']
        if ceiling!=1200 or authorization['task_id']!=task_id or task['status']!='IMPLEMENTING':
            raise RuntimeError('Missing active colleague-reproduction authorization')
        if not args.command or args.command[0]!='scripts/check_phu_branch.py':
            raise RuntimeError('Only the frozen colleague-reproduction driver is permitted')
        remaining=min(task['task_limit_seconds']-task['numerical_subprocess_seconds'],
                      ceiling-state['cumulative_numerical_subprocess_seconds'])
        requested=args.timeout if args.timeout is not None else min(44.,remaining-.3)
        if requested<=0 or requested>45 or requested+.05>remaining:
            raise RuntimeError('BUDGET_STOP: colleague reproduction exceeds remaining allowance')
        timeout=requested
    elif task_id=='QGEOM_EXAMPLES_PUBLICATION_20261021':
        ceiling=float(state['project_numerical_ceiling_seconds'])
        authorization=state['current_examples_publication_task']
        if ceiling!=1200 or authorization['task_id']!=task_id:
            raise RuntimeError('Missing examples-publication authorization')
        if task['status']!='IMPLEMENTING':
            raise RuntimeError('Publication checks closed; reuse saved output')
        if args.command[:2]!=['scripts/check_published_examples.py','--root'] or len(args.command)!=3:
            raise RuntimeError('This maintenance task permits only the published-example check')
        remaining=min(30.-task['numerical_subprocess_seconds'],ceiling-state['cumulative_numerical_subprocess_seconds'])
        requested=args.timeout if args.timeout is not None else min(15.,remaining-.2)
        if requested<=0 or requested>15 or requested+.05>remaining:
            raise RuntimeError('BUDGET_STOP: publication check exceeds remaining allowance')
        timeout=requested
    elif task_id=='QGEOM_NLOM_T001R':
        ceiling=float(state['project_numerical_ceiling_seconds'])
        if ceiling!=1200 or state['current_nlom_revision_task']['task_id']!=task_id:
            raise RuntimeError('Missing T001R authorization')
        task_work=ROOT/'workflow/work'/task_id
        if task['status']!='IMPLEMENTING' or (task_work/'STOP.json').exists():
            raise RuntimeError('T001R closed/stopped; preserve and reuse evidence')
        repair=task.get('repair_cycles_consumed',0)
        if repair>1:raise RuntimeError('T001R repair allowance exhausted')
        failures=[r for r in task_rows if r['status']!='PASSED']
        if failures:
            record=task_work/'REPAIR_01_FREEZE.json'
            if repair!=1 or not record.exists() or failures[-1]['command_id'] not in record.read_text(encoding='utf-8'):
                raise RuntimeError('Failed T001R run needs a diagnosed prospective implementation repair')
        remaining=min(150.-task['numerical_subprocess_seconds'],ceiling-state['cumulative_numerical_subprocess_seconds'])
        requested=args.timeout if args.timeout is not None else min(44.,remaining-.3)
        if requested<=0 or requested>45 or requested+.05>remaining:
            raise RuntimeError('BUDGET_STOP: T001R command exceeds task/project allowance')
        timeout=requested
    elif task_id=='QGEOM_BASELINE_NLOM_T001':
        ceiling=float(state['project_numerical_ceiling_seconds'])
        authorization=state['current_nlom_task']
        task_work=ROOT/'workflow/work'/task_id
        if ceiling!=1200 or authorization['task_id']!=task_id or args.phase!=authorization['phase']:
            raise RuntimeError('Missing NLOM phase authorization')
        failures=[r for r in task_rows if r['status']!='PASSED']
        repair=task.get('repair_cycles_consumed',0)
        if task['status']!='IMPLEMENTING' or repair>2:
            raise RuntimeError('NLOM task closed or repair limit exhausted')
        if failures:
            record=task_work/f'REPAIR_{repair:02d}_FREEZE.json'
            if not record.exists() or failures[-1]['command_id'] not in record.read_text(encoding='utf-8'):
                raise RuntimeError('Failed NLOM run needs diagnosed prospective repair freeze')
        if (task_work/'STOP.json').exists():
            raise RuntimeError('NLOM scientific STOP; no continuation')
        phase_used=sum(float(r['elapsed_seconds']) for r in task_rows if r['attempt_id'].startswith(args.phase+'-'))
        task['phase_seconds'][args.phase]=max(task['phase_seconds'][args.phase],phase_used)
        if not args.label.startswith(args.phase+'-'):raise ValueError('Label must start with phase prefix')
        remaining=min(200.-task['numerical_subprocess_seconds'],
                      task['phase_limits'][args.phase]-task['phase_seconds'][args.phase],
                      ceiling-state['cumulative_numerical_subprocess_seconds'])
        requested=args.timeout if args.timeout is not None else min(44.,remaining-.3)
        if requested<=0 or requested>45 or requested+.05>remaining:
            raise RuntimeError('BUDGET_STOP: NLOM command exceeds remaining task/phase/project allowance')
        timeout=requested
    elif task_id=='ULRICH_NLHE_T009':
        ceiling=float(state['project_numerical_ceiling_seconds'])
        if ceiling!=1200 or state['current_ulrich_geometry_task']['task_id']!=task_id:
            raise RuntimeError('Missing amended T009 authorization')
        task_work=ROOT/'workflow/work'/task_id
        allowed_repair=(task.get('repair_cycles_consumed')==1 and (task_work/'REPAIR_01_FREEZE.json').exists()
                        and not (task_work/'STOP_AFTER_REPAIR.json').exists())
        if task['status']!='IMPLEMENTING' or ((task_work/'STOP.json').exists() and not allowed_repair):
            raise RuntimeError('T009 closed/stopped; preserve and reuse evidence')
        repairs=max(sum(r['status']!='PASSED' for r in task_rows),task.get('repair_cycles_consumed',0))
        if repairs>1:raise RuntimeError('T009 implementation repair allowance exhausted')
        remaining=min(180.-task['numerical_subprocess_seconds'],ceiling-state['cumulative_numerical_subprocess_seconds'])
        requested=args.timeout if args.timeout is not None else min(40.,remaining-.3)
        if requested<=0 or requested>45 or requested+.05>remaining:
            raise RuntimeError('BUDGET_STOP: T009 command exceeds remaining allowance')
        task['repair_cycles_consumed']=repairs;timeout=requested
    elif task_id=='ULRICH_NLHE_T008':
        ceiling=float(state['project_numerical_ceiling_seconds'])
        if ceiling!=900 or state['current_ulrich_reserved_task']['task_id']!=task_id:
            raise RuntimeError('Missing reserved-spectra authorization')
        if task['status']!='IMPLEMENTING' or (ROOT/'workflow/work'/task_id/'STOP.json').exists():
            raise RuntimeError('T008 closed/stopped; reuse saved evidence')
        repairs=max(sum(r['status']!='PASSED' for r in task_rows),task.get('repair_cycles_consumed',0))
        if repairs>1:raise RuntimeError('T008 repair allowance exhausted')
        remaining=min(15.-task['numerical_subprocess_seconds'],ceiling-state['cumulative_numerical_subprocess_seconds'])
        requested=args.timeout if args.timeout is not None else min(7.,remaining-.3)
        if requested<=0 or requested>8 or requested+.05>remaining:
            raise RuntimeError('BUDGET_STOP: T008 command exceeds remaining allowance')
        task['repair_cycles_consumed']=repairs;timeout=requested
    elif task_id=='ULRICH_NLHE_T007S_CACHE_REPAIR':
        ceiling=float(state['project_numerical_ceiling_seconds'])
        if ceiling!=900 or state['current_ulrich_cache_repair_task']['task_id']!=task_id:
            raise RuntimeError('Missing cache-repair authorization')
        if task['status']!='IMPLEMENTING' or (ROOT/'workflow/work'/task_id/'STOP.json').exists():
            raise RuntimeError('Cache repair closed/stopped; reuse evidence')
        repairs=max(sum(r['status']!='PASSED' for r in task_rows),task.get('repair_cycles_consumed',0))
        if repairs>1:raise RuntimeError('Cache-repair allowance exhausted')
        remaining=min(12.-task['numerical_subprocess_seconds'],ceiling-state['cumulative_numerical_subprocess_seconds'])
        requested=args.timeout if args.timeout is not None else min(7.,remaining-.3)
        if requested<=0 or requested>8 or requested+.05>remaining:
            raise RuntimeError('BUDGET_STOP: cache-repair command exceeds remaining allowance')
        task['repair_cycles_consumed']=repairs;timeout=requested
    elif task_id=='ULRICH_NLHE_T007S_STRUCTURED_SPECTRAL':
        ceiling=float(state['project_numerical_ceiling_seconds'])
        if ceiling!=900 or state['current_ulrich_structured_task']['task_id']!=task_id:
            raise RuntimeError('Missing structured-spectral authorization')
        if task['status']!='IMPLEMENTING' or (ROOT/'workflow/work'/task_id/'STOP.json').exists():
            raise RuntimeError('Task closed/stopped; reuse evidence')
        repairs=max(sum(r['status']!='PASSED' for r in task_rows),task.get('repair_cycles_consumed',0))
        if repairs>1:raise RuntimeError('Structured-spectral repair allowance exhausted')
        remaining=min(30.-task['numerical_subprocess_seconds'],ceiling-state['cumulative_numerical_subprocess_seconds'])
        requested=args.timeout if args.timeout is not None else min(9.,remaining-.3)
        if requested<=0 or requested>10 or requested+.05>remaining:
            raise RuntimeError('BUDGET_STOP: structured-spectral timeout exceeds remaining budget')
        task['repair_cycles_consumed']=repairs;timeout=requested
    elif task_id=='QGEOM_CODE_CLEANUP':
        ceiling=float(state['project_numerical_ceiling_seconds'])
        if ceiling!=900 or state['current_code_cleanup_task']['task_id']!=task_id:
            raise RuntimeError('Missing code-cleanup authorization')
        if task['status']!='IMPLEMENTING':
            raise RuntimeError('Cleanup closed; reuse saved checks')
        remaining=min(30.-task['numerical_subprocess_seconds'],ceiling-state['cumulative_numerical_subprocess_seconds'])
        requested=args.timeout if args.timeout is not None else min(15.,remaining-.2)
        if requested<=0 or requested>15 or requested+.05>remaining:
            raise RuntimeError('BUDGET_STOP: cleanup command exceeds remaining budget')
        timeout=requested
    elif task_id=='ULRICH_NLHE_T007R_SOLVER_AUDIT':
        ceiling=float(state['project_numerical_ceiling_seconds'])
        if ceiling!=900 or state['current_ulrich_solver_audit_task']['task_id']!=task_id:
            raise RuntimeError('Missing separate solver-audit authorization')
        if task['status']!='IMPLEMENTING' or (ROOT/'workflow/work'/task_id/'STOP.json').exists():
            raise RuntimeError('Task closed/stopped; reuse existing evidence')
        repairs=max(sum(r['status']!='PASSED' for r in task_rows),task.get('repair_cycles_consumed',0))
        if repairs>1:raise RuntimeError('Solver-audit repair allowance exhausted')
        remaining=min(30.-task['numerical_subprocess_seconds'],ceiling-state['cumulative_numerical_subprocess_seconds'])
        requested=args.timeout if args.timeout is not None else min(14.,remaining-.2)
        if requested<=0 or requested>15 or requested+.05>remaining:
            raise RuntimeError('BUDGET_STOP: solver-audit command exceeds remaining budget')
        task['repair_cycles_consumed']=repairs;timeout=requested
    elif task_id=='ULRICH_NLHE_T007':
        ceiling=float(state['project_numerical_ceiling_seconds'])
        if ceiling!=900 or state['current_ulrich_symbolic_task']['task_id']!=task_id:
            raise RuntimeError('Missing separate data-only symbolic authorization')
        if task['status']!='IMPLEMENTING' or (ROOT/'workflow/work'/task_id/'STOP.json').exists():
            raise RuntimeError('Task closed/stopped; reuse existing evidence')
        repairs=max(sum(r['status']!='PASSED' for r in task_rows),task.get('repair_cycles_consumed',0))
        if repairs>1:raise RuntimeError('Symbolic task repair allowance exhausted')
        remaining=min(45.-task['numerical_subprocess_seconds'],ceiling-state['cumulative_numerical_subprocess_seconds'])
        requested=args.timeout if args.timeout is not None else min(19.,remaining-.2)
        if requested<=0 or requested>20 or requested+.05>remaining:
            raise RuntimeError('BUDGET_STOP: symbolic command exceeds remaining budget')
        task['repair_cycles_consumed']=repairs;timeout=requested
    elif task_id=='ULRICH_NLHE_T006':
        ceiling=float(state['project_numerical_ceiling_seconds'])
        if ceiling!=900 or state['current_ulrich_spectral_table_task']['task_id']!=task_id:
            raise RuntimeError('Missing separate spectral-table authorization')
        if task['status']!='IMPLEMENTING' or (ROOT/'workflow/work'/task_id/'STOP.json').exists():
            raise RuntimeError('Task closed/stopped; reuse existing evidence')
        repairs=max(sum(r['status']!='PASSED' for r in task_rows),task.get('repair_cycles_consumed',0))
        if repairs>1:raise RuntimeError('Spectral-table repair allowance exhausted')
        remaining=min(60.-task['numerical_subprocess_seconds'],ceiling-state['cumulative_numerical_subprocess_seconds'])
        requested=args.timeout if args.timeout is not None else min(29.,remaining-.2)
        if requested<=0 or requested>30 or requested+.05>remaining:
            raise RuntimeError('BUDGET_STOP: spectral-table command exceeds remaining budget')
        task['repair_cycles_consumed']=repairs;timeout=requested
    elif task_id=='ULRICH_NLHE_T005':
        ceiling=float(state['project_numerical_ceiling_seconds'])
        if ceiling!=900 or state['current_ulrich_response_span_task']['task_id']!=task_id:
            raise RuntimeError('Missing separate response-span authorization')
        if task['status']!='IMPLEMENTING':raise RuntimeError('Task closed; reuse existing evidence')
        scientific_stop=ROOT/'workflow/work'/task_id/'STOP.json'
        if scientific_stop.exists():raise RuntimeError('Scientific STOP preserved; no automatic continuation')
        failed=sum(r['status']!='PASSED' for r in task_rows)
        repairs=max(failed,task.get('repair_cycles_consumed',0))
        if repairs>1:raise RuntimeError('Response-span repair allowance exhausted')
        remaining=min(60.-task['numerical_subprocess_seconds'],ceiling-state['cumulative_numerical_subprocess_seconds'])
        requested=args.timeout if args.timeout is not None else min(29.,remaining-.2)
        if requested<=0 or requested>30 or requested+.05>remaining:
            raise RuntimeError('BUDGET_STOP: response-span command exceeds remaining budget')
        task['repair_cycles_consumed']=repairs;timeout=requested
    elif task_id=='ULRICH_NLHE_T004':
        ceiling=float(state['project_numerical_ceiling_seconds'])
        if ceiling!=900 or state['current_ulrich_identifiability_task']['task_id']!=task_id:
            raise RuntimeError('Missing separate structural-audit authorization')
        if task['status']!='IMPLEMENTING':raise RuntimeError('Task closed; reuse existing evidence')
        failed=sum(r['status']!='PASSED' for r in task_rows)
        repairs=max(failed,task.get('repair_cycles_consumed',0))
        if repairs>2:raise RuntimeError('Structural-audit repair allowance exhausted')
        remaining=min(70.-task['numerical_subprocess_seconds'],ceiling-state['cumulative_numerical_subprocess_seconds'])
        requested=args.timeout if args.timeout is not None else min(24.,remaining-.2)
        if requested<=0 or requested>25 or requested+.05>remaining:
            raise RuntimeError('BUDGET_STOP: structural-audit command exceeds remaining budget')
        task['repair_cycles_consumed']=repairs;timeout=requested
    elif task_id=='ULRICH_NLHE_T003':
        ceiling=float(state['project_numerical_ceiling_seconds'])
        if ceiling!=900 or state['current_ulrich_bz_task']['task_id']!=task_id:
            raise RuntimeError('Missing separate BZ-convergence authorization')
        if task['status'] in ('READY_FOR_REVIEW','FAILED','BUDGET_STOP','BLOCKED','INCONCLUSIVE_GRID','INCONCLUSIVE_INTEGRATED_SIGNAL'):
            raise RuntimeError('Task closed; reuse existing evidence')
        failed=sum(r['status']!='PASSED' for r in task_rows)
        repairs=max(failed,task.get('repair_cycles_consumed',0))
        if repairs>2: raise RuntimeError('BZ-convergence repair allowance exhausted')
        remaining=min(125.-task['numerical_subprocess_seconds'],ceiling-state['cumulative_numerical_subprocess_seconds'])
        requested=args.timeout if args.timeout is not None else min(34.,remaining-.2)
        if requested<=0 or requested>35 or requested+.05>remaining:
            raise RuntimeError('BUDGET_STOP: BZ-convergence command exceeds remaining budget')
        task['repair_cycles_consumed']=repairs;timeout=requested
    elif task_id=='ULRICH_NLHE_T002':
        ceiling=float(state['project_numerical_ceiling_seconds'])
        if ceiling!=900 or state['current_ulrich_hall_task']['task_id']!=task_id:
            raise RuntimeError('Missing separate Hall-projection authorization')
        if task['status'] in ('READY_FOR_REVIEW','FAILED','BUDGET_STOP','BLOCKED','INCONCLUSIVE_SIGNAL'):
            raise RuntimeError('Task closed; reuse existing evidence')
        failed=sum(r['status']!='PASSED' for r in task_rows)
        repairs=max(failed,task.get('repair_cycles_consumed',0))
        if repairs>2: raise RuntimeError('Hall-projection repair allowance exhausted')
        remaining=min(100.-task['numerical_subprocess_seconds'],ceiling-state['cumulative_numerical_subprocess_seconds'])
        requested=args.timeout if args.timeout is not None else min(29.,remaining-.2)
        if requested<=0 or requested>30 or requested+.05>remaining:
            raise RuntimeError('BUDGET_STOP: Hall-projection command exceeds remaining budget')
        task['repair_cycles_consumed']=repairs;timeout=requested
    elif task_id=='ULRICH_NLHE_KUBO_T001':
        ceiling=float(state['project_numerical_ceiling_seconds'])
        authorization=state['current_ulrich_nlhe_task']
        if ceiling!=900 or authorization['task_id']!=task_id or authorization['source_gate']['status']!='PASS_PROVISIONAL_UNIT_INTEGRAL':
            raise RuntimeError('Missing nonlinear-DC task/source authorization')
        if task['status'] in ('READY_FOR_REVIEW','FAILED','BUDGET_STOP','BLOCKED'):
            raise RuntimeError('Task closed; preserve existing evidence')
        failed=sum(r['status']!='PASSED' for r in task_rows)
        if failed>2: raise RuntimeError('Nonlinear-DC repair allowance exhausted')
        remaining=min(60.-task['numerical_subprocess_seconds'],ceiling-state['cumulative_numerical_subprocess_seconds'])
        requested=args.timeout if args.timeout is not None else min(19.,remaining-.2)
        if requested<=0 or requested>20 or requested+.05>remaining:
            raise RuntimeError('BUDGET_STOP: nonlinear-DC command exceeds remaining budget')
        task['repair_cycles_consumed']=failed;timeout=requested
    elif task_id=='OPTICAL_SYMBOLIC_T001':
        ceiling=float(state['project_numerical_ceiling_seconds'])
        if ceiling!=900 or state['current_optical_symbolic_task']['task_id']!=task_id:
            raise RuntimeError('Missing independent symbolic-task authorization')
        if task['status'] in ('READY_FOR_REVIEW','FAILED_NOT_IDENTIFIED','FAILED','BUDGET_STOP','BLOCKED'):
            raise RuntimeError('Task closed; reuse existing evidence')
        failed=sum(r['status']!='PASSED' for r in task_rows)
        if failed>1: raise RuntimeError('Symbolic repair allowance exhausted')
        remaining=min(110.-task['numerical_subprocess_seconds'],ceiling-state['cumulative_numerical_subprocess_seconds'])
        requested=args.timeout if args.timeout is not None else min(29.,remaining-.2)
        if requested<=0 or requested>30 or requested+.05>remaining:
            raise RuntimeError('BUDGET_STOP: symbolic timeout exceeds remaining budget')
        task['repair_cycles_consumed']=failed;timeout=requested
    elif task_id=='OPTICAL_T003_METHOD_DEV':
        ceiling=float(state['project_numerical_ceiling_seconds'])
        if ceiling!=900 or state['current_optical_method_task']['task_id']!=task_id:
            raise RuntimeError('Missing separate method-development authorization')
        if task['status'] in ('READY_FOR_REVIEW','FAILED','BUDGET_STOP','BLOCKED'):
            raise RuntimeError('Task closed; reuse existing evidence')
        failed=sum(r['status']!='PASSED' for r in task_rows)
        if failed>2: raise RuntimeError('Method-development repair allowance exhausted')
        remaining=min(75.-task['numerical_subprocess_seconds'],ceiling-state['cumulative_numerical_subprocess_seconds'])
        requested=args.timeout if args.timeout is not None else min(29.,remaining-.2)
        if requested<=0 or requested>30 or requested+.05>remaining:
            raise RuntimeError('BUDGET_STOP: method-development timeout exceeds remaining budget')
        task['repair_cycles_consumed']=failed;timeout=requested
    elif task_id=='OPTICAL_T002R':
        ceiling=float(state['project_numerical_ceiling_seconds'])
        if ceiling!=900 or state['current_optical_robust_task']['task_id']!=task_id:
            raise RuntimeError('Missing separate T002R authorization')
        if task['status'] in ('READY_FOR_REVIEW','FAILED','BUDGET_STOP','BLOCKED'):
            raise RuntimeError('Task closed; reuse existing evidence')
        failed=sum(r['status']!='PASSED' for r in task_rows)
        if failed>1: raise RuntimeError('T002R repair allowance exhausted')
        remaining=min(120.-task['numerical_subprocess_seconds'],ceiling-state['cumulative_numerical_subprocess_seconds'])
        requested=args.timeout if args.timeout is not None else min(34.,remaining-.2)
        if requested<=0 or requested>35 or requested+.05>remaining:
            raise RuntimeError('BUDGET_STOP: T002R timeout exceeds remaining budget')
        task['repair_cycles_consumed']=failed;timeout=requested
    elif task_id=='OPTICAL_T002':
        ceiling=float(state['project_numerical_ceiling_seconds'])
        authorization=state['current_optical_function_task']['budget_authorization']
        if ceiling!=authorization['new_ceiling_seconds'] or ceiling!=900:
            raise RuntimeError('Missing explicit T002 budget authorization')
        failed=sum(r['status']!='PASSED' for r in task_rows)
        if failed>1: raise RuntimeError('T002 repair allowance exhausted')
        if task['status'] in ('READY_FOR_REVIEW','FAILED','BUDGET_STOP','BLOCKED'):
            raise RuntimeError('Task closed; reuse existing evidence')
        remaining=min(75.-task['numerical_subprocess_seconds'],ceiling-state['cumulative_numerical_subprocess_seconds'])
        requested=args.timeout if args.timeout is not None else min(24.,remaining-.2)
        if requested<=0 or requested>25 or requested+.05>remaining:
            raise RuntimeError('BUDGET_STOP: T002 timeout exceeds remaining budget')
        task['repair_cycles_consumed']=failed;timeout=requested
    elif task_id in ('XIANG_FF_T001','OPTICAL_T001'):
        limits=({'task':16.,'command':10.,'repairs':1} if task_id=='XIANG_FF_T001'
                else {'task':10.,'command':8.,'repairs':1})
        if any(r['status']=='PASSED' for r in task_rows): raise RuntimeError('Reuse completed task results; no further calculation authorized')
        if len(task_rows)>limits['repairs']: raise RuntimeError('Task repair/rerun allowance exhausted')
        remaining=min(limits['task']-task['numerical_subprocess_seconds'],600-state['cumulative_numerical_subprocess_seconds'])
        requested=args.timeout if args.timeout is not None else min(limits['command'],remaining-.1)
        if requested<=0 or requested>limits['command'] or requested+.05>remaining:
            raise RuntimeError('BUDGET_STOP: planned timeout exceeds live remaining allowance')
        # Reserve overhead for job shutdown/accounting rather than exceed a hard cap.
        timeout=requested
        task['repair_cycles_consumed']=len(task_rows)
    else:
        timeout = min(15., 600 - state['cumulative_numerical_subprocess_seconds'])
    if timeout < 1:
        raise RuntimeError('Cumulative budget exhausted')
    output = ROOT / 'workflow/work' / task_id / args.label
    output.mkdir(parents=True, exist_ok=False)
    identifier = uuid.uuid4().hex
    env = dict(os.environ, **THREAD_ENV, PYTHONPATH=str(ROOT/'src'), CUDA_VISIBLE_DEVICES='')
    env['QGEOM_REORG_OUTPUT'] = str(output)
    env['QGEOM_TASK_ID']=task_id
    env['QGEOM_OUTPUT_DIR']=str(output)
    env['QGEOM_ACCOUNTED_RUN']=identifier
    start = utc_now()
    row = dict(task_id=task_id, attempt_id=args.label, command_id=identifier,
               command=subprocess.list2cmdline(command), start_utc=start, end_utc='',
               elapsed_seconds=0, status='STARTED', repair_cycle=task.get('repair_cycles_consumed',0), threads=2, workers=1,
               peak_memory_bytes='', task_cumulative_seconds=task['numerical_subprocess_seconds'],
               project_cumulative_seconds=state['cumulative_numerical_subprocess_seconds'],
               ai_usage_value='', ai_usage_unit='', notes=json.dumps({'timeout_seconds':timeout}))
    append_event(row)
    state['unreconciled_runs'] = [identifier]
    save_json(STATE, state)
    save_json(output/'command.json', dict(command=command,cwd=str(ROOT),timeout_seconds=timeout,
                                       task_id=task_id,task_limit_seconds=task.get('task_limit_seconds'),project_limit_seconds=ceiling,
                                       environment={k:env[k] for k in (*THREAD_ENV,'PYTHONPATH','CUDA_VISIBLE_DEVICES','QGEOM_TASK_ID','QGEOM_ACCOUNTED_RUN')}))
    clock = time.perf_counter()
    error = None
    code = -1
    memory = None
    process = None
    job = None
    try:
        job = WindowsJob()
        with (output/'test_output.txt').open('w', encoding='utf-8') as log:
            process = subprocess.Popen(command,cwd=ROOT,env=env,stdout=log,stderr=subprocess.STDOUT)
            job.assign(process)
            code = process.wait(timeout=timeout)
            memory = peak_memory(process)
    except Exception as exc:
        error = repr(exc)
        if process is not None:
            process.kill()
            process.wait()
    finally:
        if job is not None:
            job.close()
    elapsed = time.perf_counter()-clock
    task['numerical_subprocess_seconds'] += elapsed
    if task_id=='QGEOM_BASELINE_NLOM_T001':
        task['phase_seconds'][args.phase] += elapsed
    task['test_commands'] = task.get('test_commands',0)+1
    state['cumulative_numerical_subprocess_seconds'] += elapsed
    state['remaining_project_seconds'] = state['project_numerical_ceiling_seconds']-state['cumulative_numerical_subprocess_seconds']
    # Preserve legacy field spelling used by the project runner.
    state['remaining_numerical_subprocess_seconds'] = state['remaining_project_seconds']
    state['unreconciled_runs'] = []
    row.update(end_utc=utc_now(),elapsed_seconds=elapsed,status='PASSED' if code==0 and error is None else 'FAILED',
               peak_memory_bytes=memory,task_cumulative_seconds=task['numerical_subprocess_seconds'],
               project_cumulative_seconds=state['cumulative_numerical_subprocess_seconds'],
               notes=json.dumps(dict(error=error,returncode=code,timeout_seconds=timeout,memory_limit='advisory')))
    append_event(row)
    save_json(STATE,state)
    save_json(output/'result.json',row)
    print((output/'test_output.txt').read_text(encoding='utf-8') if (output/'test_output.txt').exists() else error)
    print(json.dumps(row,indent=2))
    return 0 if row['status']=='PASSED' else 1


def main():
    lock=ROOT/'workflow/work/runner.lock'
    descriptor=os.open(lock,os.O_CREAT|os.O_EXCL|os.O_WRONLY)
    os.close(descriptor)
    try:
        if list((ROOT/'workflow/work').glob('*/runner.lock')):
            raise RuntimeError('Another historical task worker holds a lock')
        return run()
    finally:
        lock.unlink()


if __name__ == '__main__':
    raise SystemExit(main())
