"""Accounted stage tests; no final source coefficient or expected support."""
import json
import os
from pathlib import Path
import unittest
from unittest.mock import patch
import numpy as np
from qgeom import mits_dc_run as run,kubo

class MitscherlingDC(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.stage=os.environ['QGEOM_STAGE'];cls.output=Path(os.environ['QGEOM_OUTPUT_DIR'])
        cls.m=run.Experiment(cls.output,cls.stage).run()

    def test_01_stage_complete_and_numerical_quality(self):
        self.assertIn(self.stage,self.m['completed_stages'],self.m.get('traceback'))
        self.assertFalse(self.m['required_failures'])
        self.assertNotIn('stop_reason',self.m)

    def test_02_source_boundaries_and_raw_matrix_backend(self):
        self.assertFalse(self.m['source_final_formula_inspected'])
        self.assertFalse(self.m['source_answer_comparison_performed'])
        if self.stage=='preflight':
            h=np.array([[[.2,.1-.3j],[.1+.3j,-.7]]])
            v=np.array([[[.1,.2],[.2,-.4]]])
            nodes,weights=run.EnergyQuadrature(64).nodes_weights()
            with (patch.object(np.linalg,'eigh',side_effect=AssertionError('Label must not diagonalize')),
                  patch.object(np.linalg,'eigvalsh',side_effect=AssertionError('Label must not diagonalize'))):
                y,qa=kubo.symmetric_dc_integrand(h,v,nodes,weights,.15,0.,.18)
            self.assertTrue(np.isfinite(y).all());self.assertGreaterEqual(y.real.min(),-1e-11)
            self.assertLess(qa['inverse_residual_max'],1e-10)
        self.assertEqual(len([c for c in self.m['checks'] if c['name'].startswith('dependency_direction_')]),
            3*len(self.m['completed_stages']))

    def test_03_quadrature_and_gap_protocol(self):
        frozen=run.read(run.WORK/'QUADRATURE_FREEZE.json');selected=frozen['selected_order']
        self.assertEqual(selected,min(int(k) for k,v in frozen['all_pair_pass'].items() if v))
        rows=[r for r in self.m['quadrature_rows'] if r['low_order']==selected]
        self.assertEqual(len(rows),48);self.assertTrue(all(r['passed'] for r in rows))
        self.assertEqual(set(self.m['gaps']),{'M1','M2','M3','M4','M5','M6'})
        self.assertTrue(all(v['minimum_direct_gap']>=1 for v in self.m['gaps'].values()))

    def test_04_roles_and_freeze_chronology(self):
        events=[json.loads(l) for l in (run.WORK/'events.jsonl').read_text().splitlines()]
        if self.stage in ('preflight','data'):
            self.assertFalse(any(e['event']=='FINAL_TEST_EXPOSURE_START' for e in events))
            self.assertFalse(any(r['model'] in ('M5','M6') for r in self.m['blocks'].values()))
        else:
            freeze=next(i for i,e in enumerate(events) if e['event']=='SELECTION_FROZEN')
            self.assertEqual(run.sha(run.WORK/'SELECTION_FREEZE.json'),self.m['selection_freeze_sha256'])
            for i,e in enumerate(events):
                if e['event']=='FINAL_TEST_EXPOSURE_START':self.assertGreater(i,freeze)
            if self.stage=='final':
                self.assertEqual([e['model'] for e in events if e['event']=='FINAL_TEST_EXPOSURE_START'],['M5','M6'])
                self.assertEqual(len(self.m['final_test_errors']),12)
                self.assertEqual(len(self.m['refinement']),4)
                self.assertFalse(any(r['N']==96 and r['model'] in ('M5','M6') for r in self.m['blocks'].values()))

    def test_05_frozen_fitting_and_saved_prediction_reproduction(self):
        if self.stage in ('fit','final'):
            selected=self.m['regression']['selected']
            self.assertEqual(len(selected['validation_errors']),6)
            self.assertTrue(all(r['relative_l2']<.01 for r in selected['validation_errors'].values()))
            self.assertEqual(len(self.m['regression']['lasso']),31)
            self.assertTrue(all(r['converged'] for r in self.m['regression']['lasso']))
            accepted=[r for r in self.m['regression']['refits'] if r['acceptable']]
            self.assertEqual(len(selected['support']),min(len(r['support']) for r in accepted))
            self.assertFalse(self.m['regression']['centering']);self.assertFalse(self.m['regression']['intercept'])
            if self.stage=='fit':
                arrays=[]
                for mid in ('M1','M2','M3'):
                    for c in run.read(run.WORK/'prepared_plan.json')['config']['conditions']:
                        with np.load(run.WORK/'cache'/f"{mid}_{c['id']}_N64.npz",allow_pickle=False) as f:arrays.append(f['X'])
                np.testing.assert_allclose(np.sqrt(np.mean(np.concatenate(arrays)**2,axis=0)),self.m['regression']['scales'],rtol=1e-13)
            else:
                beta=np.array(selected['beta'])
                for cid,er in self.m['final_test_errors'].items():
                    with np.load(run.WORK/'cache'/(cid+'_N64.npz'),allow_pickle=False) as f:
                        pred=f['X']@beta;expected=run.response_error(pred,f['y'])
                    with np.load(run.WORK/'cache'/(cid+'_prediction.npz'),allow_pickle=False) as f:
                        np.testing.assert_allclose(pred,f['prediction'],atol=1e-12,rtol=1e-12)
                    self.assertAlmostEqual(expected['relative_l2'],er['relative_l2'],places=12)
        else:
            self.assertNotIn('regression',self.m)

    def test_06_preserved_evidence_and_resources(self):
        plan=run.read(run.WORK/'prepared_plan.json')
        for rel,h in plan['protected_sha256'].items():self.assertEqual(run.sha(run.ROOT/rel),h,rel)
        self.assertTrue((run.ROOT/'workflow/budget_ledger.csv').read_bytes().startswith((run.WORK/'before/workflow/budget_ledger.csv').read_bytes()))
        self.assertLess(sum(p.stat().st_size for p in run.WORK.rglob('*') if p.is_file()),150*1024**2)
        command=run.read(self.output/'command.json')
        self.assertLessEqual(command['timeout_seconds'],45.)
        self.assertEqual(command['task_limit_seconds'],150)
        self.assertEqual(command['project_limit_seconds'],600)

if __name__=='__main__':unittest.main()
