"""One isolated test-quality repair; no physical pilot or new fixture."""
import hashlib
import json
import os
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
WORK = ROOT / 'workflow/work/ULRICH_NLHE_T002'


def main():
    if os.environ.get('QGEOM_TASK_ID') != 'ULRICH_NLHE_T002' or not os.environ.get('QGEOM_ACCOUNTED_RUN'):
        raise PermissionError('Use the accounted T002 runner')
    out = Path(os.environ['QGEOM_OUTPUT_DIR'])
    repair = json.loads((WORK / 'REPAIR_01_FREEZE.json').read_text(encoding='utf-8'))
    expected = {**repair['unchanged_source_hashes'], **repair['revised_source_hashes']}
    for relative, digest in expected.items():
        if hashlib.sha256((ROOT / relative).read_bytes()).hexdigest() != digest:
            raise PermissionError('Repair source changed: ' + relative)
    for relative, digest in repair['preserved_evidence_hashes'].items():
        if hashlib.sha256((ROOT / relative).read_bytes()).hexdigest() != digest:
            raise PermissionError('Pre-repair evidence changed: ' + relative)
    sys.path.insert(0, str(ROOT / 'tests'))
    suite = unittest.defaultTestLoader.loadTestsFromName(
        'test_ulrich_hall_projection.MixedSourceTests.test_frozen_xxy_fixture_and_all_three_vertex_mutations')
    result = unittest.TextTestRunner(verbosity=2, failfast=True).run(suite)
    record = dict(task_id='ULRICH_NLHE_T002', repair_cycle=1, tests_run=result.testsRun,
                  failures=len(result.failures), errors=len(result.errors), passed=result.wasSuccessful(),
                  new_fixture=False, physical_response_recomputed=False,
                  repair_freeze_sha256=hashlib.sha256((WORK / 'REPAIR_01_FREEZE.json').read_bytes()).hexdigest())
    (out / 'repair_result.json').write_text(json.dumps(record, indent=2) + '\n', encoding='utf-8')
    return 0 if result.wasSuccessful() else 1


if __name__ == '__main__':
    raise SystemExit(main())
