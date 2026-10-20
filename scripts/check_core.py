"""Portable bounded core suite. Locally invoke through the accounted runner.

Only these explicit software test classes run; historical ticket tests are not
discovered. CI and a separate checkout may invoke this file directly.
"""
import json
import os
from pathlib import Path
import platform
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'tests'))
sys.path.insert(0, str(ROOT/'src'))


def main():
    from test_framework import Framework
    from test_evidence import FrozenEvidence
    from test_public_api import PublicExamples, InputContracts
    import numpy
    import scipy

    suite = unittest.TestSuite(unittest.defaultTestLoader.loadTestsFromTestCase(cls)
                               for cls in (Framework, FrozenEvidence, PublicExamples, InputContracts))
    result = unittest.TextTestRunner(verbosity=2).run(suite)
    record = dict(status='PASS' if result.wasSuccessful() else 'FAIL', tests=result.testsRun,
                  failures=[{'test':str(t), 'traceback':e} for t,e in result.failures],
                  errors=[{'test':str(t), 'traceback':e} for t,e in result.errors],
                  examples=getattr(PublicExamples, 'results', {}),
                  versions=dict(python=sys.version, numpy=numpy.__version__, scipy=scipy.__version__, platform=platform.platform()),
                  historical_experiment_tests_run=0, experimental_stabilized_fits=0)
    output = os.environ.get('QGEOM_OUTPUT_DIR')
    if output:
        (Path(output)/'core_checks.json').write_text(json.dumps(record, indent=2)+'\n', encoding='utf-8')
    print(json.dumps(record, indent=2))
    return 0 if result.wasSuccessful() else 1


if __name__ == '__main__':
    raise SystemExit(main())
