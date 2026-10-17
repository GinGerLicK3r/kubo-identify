"""One accounted experiment; tests inspect independent evidence and chronology."""
import json
import ast
import os
from pathlib import Path
import unittest
from unittest.mock import patch
import numpy as np
from qgeom import q1_function as run
from qgeom import q1_function_model as model

class FunctionComparison(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.output=Path(os.environ['QGEOM_OUTPUT_DIR'])
        with patch.object(np.linalg,'eigh',wraps=np.linalg.eigh) as solve:
            cls.m=run.evaluate(cls.output);cls.solves=solve.call_count

    def test_01_complete_numerical_quality_and_case_counts(self):
        self.assertTrue(self.m['complete'],self.m.get('traceback'))
        self.assertFalse(self.m['required_failures'])
        self.assertEqual(self.solves,9);self.assertEqual(self.m['eigensolves'],9)
        self.assertEqual(self.m['kubo_case_evaluations'],77);self.assertEqual(self.m['cache_reuses'],6)
        self.assertEqual(self.m['geometry_cache_reuses'],5);self.assertEqual(self.m['gauge_diagnostics'],2)
        self.assertEqual(len(self.m['cases']),83)

    def test_02_no_known_formula_in_training(self):
        self.assertFalse(self.m['formula_used_in_loss']);self.assertFalse(self.m['coefficient_targets_used'])
        freeze=run.read(self.output/'MODEL_FREEZE.json')
        self.assertEqual(freeze['raw_inputs'],['Delta','Sx','Sy'])
        self.assertEqual(len(freeze['geometry_basis']),4)
        import inspect
        self.assertNotIn('q1_function_post',inspect.getsource(model))
        # Check executable calls/imports, not metadata keywords or comments.
        import textwrap
        tree=ast.parse(textwrap.dedent(inspect.getsource(run.Evaluation.train)))
        calls=[n.func.id if isinstance(n.func,ast.Name) else n.func.attr if isinstance(n.func,ast.Attribute) else ''
               for n in ast.walk(tree) if isinstance(n,ast.Call)]
        self.assertNotIn('source_coefficients',calls)
        self.assertFalse(freeze['source_coefficients_used'])

    def test_03_frozen_before_fresh_test_and_source_diagnostics(self):
        events=[json.loads(l) for l in (run.WORK/'events.jsonl').read_text().splitlines()]
        self.assertEqual(events[0]['event'],'PLAN_FROZEN_BEFORE_DATA')
        freeze=next(i for i,e in enumerate(events) if e['event']=='ALL_MODELS_FROZEN')
        for i,e in enumerate(events):
            if e['event'] in ('FRESH_TEST_EXPOSURE_START','SOURCE_DIAGNOSTICS_ENABLED_AFTER_FREEZE'):self.assertGreater(i,freeze)
        self.assertEqual({e['family_id'] for e in events if e['event']=='FRESH_TEST_EXPOSURE_START'},{'F7','F8'})
        self.assertEqual(run.sha(self.output/'MODEL_FREEZE.json'),self.m['model_freeze_sha256'])

    def test_04_model_reload_and_saved_predictions(self):
        freeze=run.read(self.output/'MODEL_FREEZE.json');scales=freeze['scales']
        c=next(c for c in run.read(run.WORK/'prepared_plan.json')['config']['cases'] if c['case_id']=='F7_s0_mp')
        with np.load(run.WORK/'cache/F7_s0_mp_samples.npz',allow_pickle=False) as f:a={k:f[k] for k in f.files}
        for name,rec in freeze['weights'].items():
            path=self.output/rec['path'];self.assertEqual(run.sha(path),rec['sha256'])
            if name=='spline':
                with np.load(path,allow_pickle=False) as f:net=f['weights'];kind='spline'
            else:net=model.load_network(path);kind='multkan'
            pred=np.sum(model.coefficients(net,kind,a['raw'],scales)*a['geometry'],axis=1)
            with np.load(self.output/'F7_s0_mp_predictions.npz',allow_pickle=False) as f:expected=f[name][a['indices']]
            np.testing.assert_allclose(pred,expected,rtol=1e-9,atol=1e-12)

    def test_05_full_test_errors_and_preserved_negative_flags(self):
        fresh=[(cid,r) for cid,r in self.m['cases'].items() if r['role']=='fresh_test']
        self.assertEqual(len(fresh),14)
        for cid,r in fresh:
            self.assertEqual(r['evaluation_rows'],65536)
            with np.load(run.WORK/'cache'/(cid+'_label.npz'),allow_pickle=False) as f:y=f['label']
            with np.load(self.output/(cid+'_predictions.npz'),allow_pickle=False) as f:
                for name in f.files:self.assertAlmostEqual(run.error(f[name],y)['relative_l2'],r['models'][name]['response']['relative_l2'],places=12)
        for name,rec in self.m['fresh_test_summary'].items():
            self.assertEqual(rec['response_goal_met'],all(r['models'][name]['response']['relative_l2']<.01 for _,r in fresh))

    def test_06_selection_seeds_and_train_only_scales(self):
        runs=self.m['neural_runs'];self.assertEqual([r['seed'] for r in runs],[1103,2207,3301])
        self.assertEqual(self.m['selected_neural_model'],min(runs,key=lambda r:r['best_validation_score'])['name'])
        for r in runs:
            self.assertGreater(r['adam_steps'],0);self.assertLessEqual(r['adam_steps'],5000)
            history=self.m['histories'][r['name']]
            self.assertEqual(r['best_validation_score'],min(h['validation_score'] for h in history))
        cfg=run.read(run.WORK/'prepared_plan.json')['config'];cases=[c for c in cfg['reused_cases']+cfg['cases'] if c['role']=='training']
        samples={}
        for c in cases:
            with np.load(run.WORK/'cache'/(c['case_id']+'_samples.npz'),allow_pickle=False) as f:samples[c['case_id']]={k:f[k] for k in f.files}
        expected=model.fit_scales(samples,cases,512);self.assertEqual(expected,run.read(self.output/'training_scales.json'))

    def test_07_paired_loss_diagnostics_and_stationarity(self):
        self.assertEqual(self.m['training_design']['cases'],60)
        self.assertEqual(self.m['training_design']['paired_groups'],24)
        self.assertEqual(len(self.m['paired_response_diagnostics']),9)
        for c in self.m['spline_candidates']:self.assertLess(c['stationarity'],1e-7)
        self.assertIn('neural_seed_stability',self.m)

    def test_08_preserved_evidence_resources_and_outputs(self):
        plan=run.read(run.WORK/'prepared_plan.json')
        for rel,h in plan['protected_sha256'].items():self.assertEqual(run.sha(run.ROOT/rel),h,rel)
        self.assertEqual(self.m['limits']['task_seconds'],300);self.assertEqual(self.m['limits']['project_seconds'],600)
        for name in ('response_comparison.png','coefficient_comparison.png','training_history.png','coefficient_samples.csv'):
            self.assertTrue((self.output/name).is_file(),name)

if __name__=='__main__':unittest.main()
