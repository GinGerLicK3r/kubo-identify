"""Accounted T004 entry point with runtime guards against new raw Kubo calls."""
import json
import os
from pathlib import Path
import sys
import qgeom.observables.nonlinear_dc as raw


def main():
    if os.environ.get('QGEOM_TASK_ID')!='ULRICH_NLHE_T004' or not os.environ.get('QGEOM_ACCOUNTED_RUN'):
        raise PermissionError('Use the accounted framework runner')
    attempts=[]
    def forbidden(*args,**kwargs):
        attempts.append('raw_nonlinear_Kubo_call');raise PermissionError('T004 forbids new microscopic labels')
    raw.NonlinearDCGreenFunction.evaluate_pointwise=forbidden
    raw.NonlinearDCGreenFunction.evaluate=forbidden
    raw.quadratic_dc_at_energy=forbidden
    raw.retarded_green=forbidden
    try:
        from qgeom.benchmarks.ulrich_nlhe.identifiability_run import Audit
        return Audit().run(sys.argv[1:])
    finally:
        output=Path(os.environ['QGEOM_OUTPUT_DIR'])/'raw_call_guard.json'
        output.write_text(json.dumps(dict(task_id='ULRICH_NLHE_T004',guard_installed=True,attempts=attempts,new_Kubo_evaluations=0),indent=2)+'\n',encoding='utf-8')


if __name__=='__main__':raise SystemExit(main())
