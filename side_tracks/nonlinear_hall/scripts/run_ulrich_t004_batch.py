"""Prospectively recorded grouping of unchanged T004 stages, one worker."""
import hashlib
import json
import os
from pathlib import Path
import sys
import qgeom.observables.nonlinear_dc as raw

ROOT=Path(__file__).resolve().parents[1]
WORK=ROOT/'workflow/work/ULRICH_NLHE_T004'


def main():
    if os.environ.get('QGEOM_TASK_ID')!='ULRICH_NLHE_T004' or not os.environ.get('QGEOM_ACCOUNTED_RUN'):
        raise PermissionError('Use the accounted framework runner')
    record=json.loads((WORK/'EXECUTION_BATCH_FREEZE.json').read_text(encoding='utf-8'))
    if hashlib.sha256(Path(__file__).read_bytes()).hexdigest()!=record['driver_sha256']:
        raise PermissionError('Execution driver changed')
    stages=record['batches'][sys.argv[1]]
    attempts=[]
    def forbidden(*args,**kwargs):
        attempts.append('raw_nonlinear_Kubo_call');raise PermissionError('T004 forbids new microscopic labels')
    raw.NonlinearDCGreenFunction.evaluate_pointwise=forbidden
    raw.NonlinearDCGreenFunction.evaluate=forbidden
    raw.quadratic_dc_at_energy=forbidden
    raw.retarded_green=forbidden
    try:
        from qgeom.benchmarks.ulrich_nlhe.identifiability_run import Audit
        audit=Audit()  # Validates all original frozen scientific code and inputs once.
        for stage in stages:
            code=audit.run(stage)
            if code:return code
        return 0
    finally:
        output=Path(os.environ['QGEOM_OUTPUT_DIR'])/'raw_call_guard.json'
        output.write_text(json.dumps(dict(task_id='ULRICH_NLHE_T004',guard_installed=True,attempts=attempts,
                                          new_Kubo_evaluations=0,stages=stages),indent=2)+'\n',encoding='utf-8')


if __name__=='__main__':raise SystemExit(main())
