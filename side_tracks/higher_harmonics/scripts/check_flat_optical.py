"""Accounted checks of new flat-band texture implementation only."""
import json
import os
from pathlib import Path
import sys
import unittest

assert os.environ.get('QGEOM_TASK_ID')=='QGEOM_FLAT_E5_DISCOVERY_20261023'
assert os.environ.get('QGEOM_ACCOUNTED_RUN')
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'tests'))
result=unittest.TextTestRunner(verbosity=2).run(unittest.defaultTestLoader.loadTestsFromName('test_flat_optical'))
Path(os.environ['QGEOM_OUTPUT_DIR'],'metrics.json').write_text(json.dumps(dict(
    tests=result.testsRun,failures=len(result.failures),errors=len(result.errors),passed=result.wasSuccessful()),indent=2)+'\n',encoding='utf-8')
raise SystemExit(not result.wasSuccessful())
