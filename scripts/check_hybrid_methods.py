"""Focused integration checks, executed only inside the accounted worker."""
import json
import os
from pathlib import Path
import sys
import unittest

assert os.environ.get('QGEOM_TASK_ID') == 'QGEOM_HYBRID_Q1_PILOT_20261022'
assert os.environ.get('QGEOM_ACCOUNTED_RUN')
root = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(root/'tests'))
suite = unittest.defaultTestLoader.loadTestsFromNames([
    'test_hybrid_geometry', 'test_hybrid_library', 'test_hybrid_bridge',
])
result = unittest.TextTestRunner(verbosity=2).run(suite)
Path(os.environ['QGEOM_OUTPUT_DIR'], 'metrics.json').write_text(json.dumps(dict(
    tests=result.testsRun, failures=len(result.failures), errors=len(result.errors),
    passed=result.wasSuccessful()), indent=2)+'\n', encoding='utf-8')
raise SystemExit(not result.wasSuccessful())
