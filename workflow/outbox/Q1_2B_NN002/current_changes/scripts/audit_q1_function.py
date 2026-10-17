"""Accounted stdlib-only audit of saved NN002 evidence; no numerical imports.

The initial textual no-teacher test matched source_coefficients_used=False.
This audit checks executable AST calls/imports and immutable artifacts instead.
It neither trains, evaluates predictions, modifies outcomes nor reopens tests.
"""
import ast
import hashlib
import json
import os
from pathlib import Path
import unittest

ROOT=Path(__file__).resolve().parents[1];WORK=ROOT/'workflow/work/Q1_2B_NN002'
OUT=Path(os.environ['QGEOM_OUTPUT_DIR'])
RUN=WORK/'science-01-1c1d8925'
def read(p):return json.loads(p.read_text(encoding='utf-8'))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

class SavedSourceAudit(unittest.TestCase):
    def test_01_no_teacher_calls_or_imports(self):
        path=RUN/'executed_source/src/qgeom/q1_function.py';tree=ast.parse(path.read_text(encoding='utf-8'))
        cls=next(n for n in tree.body if isinstance(n,ast.ClassDef) and n.name=='Evaluation')
        for method in ('train','train_seed','score'):
            fn=next(n for n in cls.body if isinstance(n,ast.FunctionDef) and n.name==method)
            for n in ast.walk(fn):
                if isinstance(n,ast.Call):
                    name=n.func.id if isinstance(n.func,ast.Name) else n.func.attr if isinstance(n.func,ast.Attribute) else ''
                    self.assertNotIn(name,('source_coefficients','analytic_geometry'))
                if isinstance(n,ast.ImportFrom):self.assertNotIn(n.module,('q1_function_post','q1_neural_post'))
        for module in ('q1_function_model.py','q1_function_data.py'):
            t=ast.parse((RUN/'executed_source/src/qgeom'/module).read_text(encoding='utf-8'))
            for n in ast.walk(t):
                if isinstance(n,ast.ImportFrom):self.assertNotIn(n.module,('q1_function_post','q1_neural_post'))
        freeze=read(RUN/'MODEL_FREEZE.json');self.assertFalse(freeze['source_coefficients_used'])
        self.assertEqual(freeze['raw_inputs'],['Delta','Sx','Sy'])

    def test_02_exact_executed_source_and_frozen_weights(self):
        source=read(RUN/'source_manifest.json')
        for rel,h in source.items():
            self.assertEqual(sha(RUN/'executed_source'/rel),h,rel)
            if rel not in ('tests/test_q1_function.py','scripts/run_task.py'):self.assertEqual(sha(ROOT/rel),h,rel)
        for name,r in read(RUN/'MODEL_FREEZE.json')['weights'].items():self.assertEqual(sha(RUN/r['path']),r['sha256'],name)
        for rel,h in read(WORK/'prepared_plan.json')['protected_sha256'].items():self.assertEqual(sha(ROOT/rel),h,rel)

    def test_03_reused_data_matches_original_NN001_return(self):
        original=read(ROOT/'workflow/outbox/Q1_2B_NN001/cache_manifest.json')
        expected={c['case_id']:c for c in original['datasets']}
        for c in read(WORK/'prepared_plan.json')['config']['reused_cases']:
            record=expected[c['case_id']]
            self.assertEqual(sha(ROOT/record['path']),record['sha256'])
            self.assertEqual(sha(ROOT/record['metadata_path']),record['metadata_sha256'])

    def test_04_original_failure_preserved_and_chronology_valid(self):
        log=(RUN/'test_output.txt').read_text(encoding='utf-8')
        self.assertIn('FAILED (failures=1)',log);self.assertEqual(log.count(' ... ok'),7)
        self.assertIn("source_coefficients_used=False",log)
        self.assertIn('test_02_no_known_formula_in_training',log)
        m=read(RUN/'metrics.json');self.assertTrue(m['complete']);self.assertFalse(m['required_failures'])
        events=[json.loads(l) for l in (WORK/'events.jsonl').read_text().splitlines()]
        freeze=next(i for i,e in enumerate(events) if e['event']=='ALL_MODELS_FROZEN')
        for i,e in enumerate(events):
            if e['event'] in ('FRESH_TEST_EXPOSURE_START','SOURCE_DIAGNOSTICS_ENABLED_AFTER_FREEZE'):self.assertGreater(i,freeze)
        self.assertEqual(sha(WORK/'MODEL_FREEZE.json'),m['model_freeze_sha256'])

if __name__=='__main__':
    assert os.environ.get('QGEOM_TASK_ID')=='Q1_2B_NN002' and os.environ.get('QGEOM_ACCOUNTED_RUN')
    suite=unittest.defaultTestLoader.loadTestsFromTestCase(SavedSourceAudit)
    result=unittest.TextTestRunner(verbosity=2).run(suite)
    audit=dict(task_id='Q1_2B_NN002',passed=result.wasSuccessful(),tests_run=result.testsRun,
        tests_failed=len(result.failures),tests_errored=len(result.errors),numerical_computation=False,
        diagnosis='False positive: text substring source_coefficients matched metadata source_coefficients_used=False.',
        correction='AST audit of actual calls/imports; no teacher calls found. Initial failure retained. No scientific source or outcomes changed.',
        original_science_status='FAILED (one static test; seven passed)',original_test_output_sha256=sha(RUN/'test_output.txt'),
        original_source_manifest_sha256=sha(RUN/'source_manifest.json'),current_static_test_sha256=sha(ROOT/'tests/test_q1_function.py'),
        scientific_reruns=0,training_repeats=0,prediction_recomputations=0)
    (OUT/'audit.json').write_text(json.dumps(audit,indent=2)+'\n',encoding='utf-8')
    raise SystemExit(0 if result.wasSuccessful() else 1)
