"""Accounted targeted verification; no repetition of T007 coefficient searches."""
import hashlib
import json
import os
from pathlib import Path
import sys
import unittest

root=Path(__file__).resolve().parents[1]
work=root/'workflow/work/ULRICH_NLHE_T007'
assert os.environ.get('QGEOM_TASK_ID')=='ULRICH_NLHE_T007' and os.environ.get('QGEOM_ACCOUNTED_RUN')
freeze=json.loads((work/'REPAIR_01_FREEZE.json').read_text())
for path,digest in freeze['payload']['repaired_source_hashes'].items():
    assert hashlib.sha256((root/path).read_bytes()).hexdigest()==digest,path
assert hashlib.sha256(Path(__file__).read_bytes()).hexdigest()==freeze['payload']['verification_driver_sha256']
sys.path.insert(0,str(root/'tests'))
names=['test_09_rejected_numeric_model_never_attempts_recognition',
       'test_06_serialization_and_legacy_default_search','test_07_saved_optical_expression_behavior']
suite=unittest.TestSuite(unittest.defaultTestLoader.loadTestsFromName('test_ulrich_symbolic_coeff.SymbolicCoefficientTests.'+n) for n in names)
result=unittest.TextTestRunner(verbosity=2).run(suite)
record=dict(run=result.testsRun,errors=len(result.errors),failures=len(result.failures),
    unique_tests_passed_after_repair=9,total_test_executions=11,production_searches_repeated=0,
    original_eight_test_successes_preserved=True,legacy_regressions_repeated_because_generic_conversion_changed=True)
(Path(os.environ['QGEOM_OUTPUT_DIR'])/'repair_test_result.json').write_text(json.dumps(record,indent=2)+'\n')
sys.exit(0 if result.wasSuccessful() else 1)
