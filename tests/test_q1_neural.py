"""One accounted neural batch; tests inspect its saved outputs and contracts."""
import ast
import json
import os
from pathlib import Path
import unittest
from unittest.mock import patch
import numpy as np
import torch
from qgeom import q1_neural
from qgeom.q1_neural_model import load_weights,original_coefficients,training_scales


class NeuralPilot(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.output=Path(os.environ['QGEOM_OUTPUT_DIR'])
        with patch.object(np.linalg,'eigh',wraps=np.linalg.eigh) as eigensolver:
            cls.metrics=q1_neural.evaluate(cls.output)
            cls.solves=eigensolver.call_count

    def test_01_complete_and_numerically_valid(self):
        m=self.metrics
        self.assertTrue(m['complete'],m.get('traceback'))
        self.assertFalse(m['required_failures'])
        self.assertIsNone(m['stop_reason'])
        self.assertEqual(self.solves,m['solver_calls'])
        self.assertEqual(m['solver_calls']+m['cache_reuses'],8)
        self.assertEqual(len(m['datasets']),8)
        self.assertTrue(all(d['rows']==65536 for d in m['datasets']))

    def test_02_network_has_raw_inputs_and_no_formula_training_import(self):
        model=q1_neural.ROOT/'src/qgeom/q1_neural_model.py'
        source=model.read_text(encoding='utf-8');tree=ast.parse(source)
        imports=[n.module for n in ast.walk(tree) if isinstance(n,ast.ImportFrom)]
        self.assertNotIn('q1_neural_post',imports)
        self.assertNotIn('q1_discovery_fit',imports)
        freeze=q1_neural.read(q1_neural.WORK/'MODEL_FREEZE.json')
        self.assertEqual(freeze['architecture']['inputs'],['Delta','Sx','Sy'])
        self.assertEqual(freeze['architecture']['widths'],[3,32,32,4])
        self.assertFalse(self.metrics['formula_used_in_loss'])
        self.assertFalse(self.metrics['coefficient_targets_used'])
        self.assertEqual(self.metrics['network_initializations_for_training'],1)
        self.assertGreater(self.metrics['adam_updates'],0)
        self.assertLessEqual(self.metrics['adam_updates'],4000)

    def test_03_train_only_scaling(self):
        raw=[];basis=[];labels=[]
        for cid in ('H1','H2','H3','H4'):
            with np.load(q1_neural.WORK/'cache'/cid/'arrays.npz',allow_pickle=False) as f:
                raw.append(f['raw']);basis.append(f['geometry']);labels.append(f['label'].real)
        expected=training_scales(np.concatenate(raw),np.concatenate(basis),np.concatenate(labels))
        saved=q1_neural.read(self.output/'training_scales.json')
        self.assertEqual(saved['fitted_cases'],['H1','H2','H3','H4'])
        self.assertEqual(saved['rows'],262144)
        for key,value in expected.items():np.testing.assert_allclose(saved[key],value,rtol=1e-12,atol=0)

    def test_04_checkpoint_and_response_reload(self):
        freeze=q1_neural.read(q1_neural.WORK/'MODEL_FREEZE.json')
        path=self.output/'neural_weights.npz'
        self.assertEqual(q1_neural.sha(path),freeze['weights_sha256'])
        network=load_weights(path)
        for cid in ('H5','H6','NN_H9','NN_H10'):
            with np.load(q1_neural.WORK/'cache'/cid/'arrays.npz',allow_pickle=False) as f:
                raw=f['raw'][::1024];basis=f['geometry'][::1024]
            prediction=np.sum(original_coefficients(network,raw,freeze['scales'])*basis,axis=1)
            with np.load(self.output/f'predictions_{cid}.npz',allow_pickle=False) as f:
                np.testing.assert_allclose(prediction,f['neural'][::1024],rtol=1e-11,atol=1e-14)

    def test_05_selection_and_exposure_order(self):
        events=[json.loads(line) for line in (q1_neural.WORK/'events.jsonl').read_text(encoding='utf-8').splitlines()]
        self.assertEqual(events[0]['event'],'PLAN_FROZEN_BEFORE_DATA')
        index=lambda event:next(i for i,e in enumerate(events) if e['event']==event)
        model=index('NEURAL_MODEL_FROZEN');symbolic=index('SYMBOLIC_CHOICES_FROZEN')
        self.assertLess(model,index('SYMBOLIC_DISTILLATION_AFTER_NEURAL_FREEZE'))
        self.assertLess(model,symbolic)
        self.assertLess(symbolic,index('SOURCE_DIAGNOSTICS_BEGIN_AFTER_FREEZES'))
        first={}
        for i,e in enumerate(events):
            if e['event']=='IMMINENT_DATA_ACCESS':
                first.setdefault(e['case_id'],i)
                if e['case_id'] in ('NN_H9','NN_H10'):
                    self.assertLess(symbolic,i);self.assertFalse(e['historically_exposed'])
            if e['event']=='DATA_ACCESS_COMPLETED':self.assertLess(first[e['case_id']],i)
        self.assertEqual(set(first),{'H1','H2','H3','H4','H5','H6','NN_H9','NN_H10'})
        freeze=q1_neural.read(q1_neural.WORK/'MODEL_FREEZE.json')
        best=min(freeze['history'],key=lambda h:h['validation_score'])
        self.assertEqual(best['validation_score'],freeze['validation_score'])
        self.assertEqual(best['stage'],freeze['best_stage'])

    def test_06_frozen_errors_include_all_cases_and_negative_findings(self):
        for cid,rec in self.metrics['cases'].items():
            with np.load(q1_neural.WORK/'cache'/cid/'arrays.npz',allow_pickle=False) as f:label=f['label']
            with np.load(self.output/f'predictions_{cid}.npz',allow_pickle=False) as f:
                for name in ('neural','distilled','source_FD'):
                    error=float(np.linalg.norm(f[name]-label)/np.linalg.norm(label))
                    self.assertAlmostEqual(error,rec[name]['relative_l2'],places=13)
        self.assertEqual(self.metrics['fresh_test_goal_met'],all(self.metrics['cases'][c]['neural']['relative_l2']<0.01 for c in ('NN_H9','NN_H10')))
        self.assertEqual(len(self.metrics['cases']),8)

    def test_07_symbolic_grammar_is_posthoc_and_complete(self):
        d=q1_neural.read(q1_neural.WORK/'SYMBOLIC_FREEZE.json')
        self.assertEqual(d['candidate_count'],184)
        for channel,chosen in enumerate(d['chosen']):
            records=[r for r in d['candidates'] if r['channel']==channel]
            self.assertEqual(len(records),46)
            self.assertEqual(chosen,min(records,key=lambda r:(r['score'],r['complexity'])))
        self.assertEqual(q1_neural.sha(q1_neural.WORK/'SYMBOLIC_FREEZE.json'),self.metrics['symbolic_freeze_sha256'])

    def test_08_thread_caps_cache_and_prior_evidence_immutable(self):
        self.assertEqual(torch.get_num_threads(),2);self.assertEqual(torch.get_num_interop_threads(),1)
        plan=q1_neural.read(q1_neural.WORK/'prepared_plan.json')
        for path,h in plan['protected_sha256'].items():self.assertEqual(q1_neural.sha(q1_neural.ROOT/path),h,path)
        for d in self.metrics['datasets']:
            self.assertEqual(q1_neural.sha(q1_neural.ROOT/d['cache_path']),d['sha256'])
        self.assertTrue((self.output/'neural_response.png').is_file())
        self.assertTrue((self.output/'neural_coefficients.png').is_file())


if __name__=='__main__':unittest.main()
