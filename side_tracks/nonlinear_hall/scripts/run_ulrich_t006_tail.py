"""Execute unchanged remaining per-point gates; leave duplicate-array packing to I/O."""
import json
import sys
import traceback
from qgeom.benchmarks.ulrich_nlhe.spectral_table_run import SpectralAudit, ScientificStop, WORK, write, sha


def main():
    adjustment=json.loads((WORK/'EXECUTION_ADJUSTMENT.json').read_text(encoding='utf-8'))
    if sha(__file__)!=adjustment['driver_sha256']:
        raise PermissionError('Tail driver differs from prospective execution adjustment')
    audit=SpectralAudit()
    try:
        for first in range(64,128,4):
            audit.event('batch_started',point_ids=list(range(first,first+4)),maximum_batch_spectra=4)
            for point_id in range(first,first+4):audit.measure_one(point_id)
            print(json.dumps(dict(batch=first//4,completed=len(audit.m['completed_ids']))),flush=True)
        audit.gate('all_128_groups_complete',sorted(audit.m['completed_ids'])==list(range(128)))
        audit.gate('final_production_counts',audit.m['raw_component_evaluations']==49152
            and audit.m['eigenbasis_component_checks']==72 and audit.m['primary_solves']==384
            and audit.m['sentinel_solves']==24 and audit.m['transformed_geometry_locations']==108
            and audit.m['reserved_response_evaluations']==0)
        audit.m['status']='COEFFICIENT_TABLE_READY';audit.flush()
        write(WORK/'CHECKPOINT_DECISION.json',dict(task_id='ULRICH_NLHE_T006',status='COEFFICIENT_TABLE_READY',
            measured_spectra=128,training_spectra=96,development_spectra=32,reserved_parameters=32,
            reserved_responses=0,energy_functions_fitted=False,exact_formula=False,next_task_authorized=False,
            aggregate_serialization='Administrative assembly from saved per-point records; no duplicate combined raw NPZ'))
        audit.event('scientific_outcome',status=audit.m['status'])
    except ScientificStop as exc:
        audit.m['status']=exc.status;audit.flush()
        decision=dict(task_id='ULRICH_NLHE_T006',status=exc.status,reason=str(exc),completed_ids=audit.m['completed_ids'],next_task_authorized=False)
        write(WORK/'STOP.json',decision);write(WORK/'CHECKPOINT_DECISION.json',decision);audit.event('scientific_stop',**decision)
        print(json.dumps(decision));return 0
    except Exception:
        traceback.print_exc();audit.flush();audit.event('execution_exception',traceback=traceback.format_exc());return 1
    print(json.dumps(dict(status=audit.m['status'],completed=len(audit.m['completed_ids']))));return 0


if __name__=='__main__':sys.exit(main())
