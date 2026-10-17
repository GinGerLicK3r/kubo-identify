"""Inspect one saved fit batch; prohibit physics and all extra fit calls."""
from contextlib import ExitStack
import importlib.abc
import json
import os
from pathlib import Path
import sys
import unittest
from unittest.mock import patch

import numpy as np
from qgeom import q1_fit_evaluate as q2


class NoPhysicsImports(importlib.abc.MetaPathFinder):
    blocked={'qgeom.physics','qgeom.geometry','qgeom.diagnostics','qgeom.response',
             'qgeom.q1_kernel','qgeom.q1_geometry','qgeom.q1_diagnostic','qgeom.q1_evaluate'}
    attempted=[]

    def find_spec(self,fullname,path=None,target=None):
        if fullname in self.blocked:
            self.attempted.append(fullname)
            raise AssertionError('No physics modules permitted: '+fullname)
        return None


class Q1FitTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.stack=ExitStack();cls.fit_calls=[];cls.svd_calls=[];cls.forbidden_calls=[]
        cls.guard=NoPhysicsImports();sys.meta_path.insert(0,cls.guard)
        real_lstsq,real_svd=np.linalg.lstsq,np.linalg.svd
        def fit(x,y,rcond=None):
            cls.fit_calls.append(dict(shape=list(x.shape),label_shape=list(y.shape),rcond=rcond))
            return real_lstsq(x,y,rcond=rcond)
        def svd(x,*args,**kwargs):
            cls.svd_calls.append(dict(shape=list(x.shape),compute_uv=kwargs.get('compute_uv',True)))
            return real_svd(x,*args,**kwargs)
        def forbidden(*args,**kwargs):
            cls.forbidden_calls.append('called')
            raise AssertionError('Eigensolve/inversion forbidden in this saved-data task')
        cls.stack.enter_context(patch.object(np.linalg,'lstsq',new=fit))
        cls.stack.enter_context(patch.object(np.linalg,'svd',new=svd))
        for name in ('eigh','eig','eigvalsh','eigvals','inv','pinv','solve'):
            cls.stack.enter_context(patch.object(np.linalg,name,new=forbidden))
        cls.output=Path(os.environ['QGEOM_OUTPUT_DIR'])
        cls.m=q2.evaluate(cls.output)
        q2.write(cls.output/'call_audit.json',dict(lstsq_calls=cls.fit_calls,unscaled_svd_calls=cls.svd_calls,
            forbidden_calls=cls.forbidden_calls,physics_import_attempts=cls.guard.attempted,
            guarded_entry_points=['eigh','eig','eigvalsh','eigvals','inv','pinv','solve']))
        cls.arrays={}
        for item in q2.read(q2.ROOT/'workflow/inbox/Q1_2B_review_fit_proposal/INPUTS.json')['arrays']:
            with np.load(q2.ROOT/item['live_path_at_return'],allow_pickle=False) as a:
                cls.arrays[(item['N'],item['case_id'])]={k:a[k].copy() for k in ('Phi_FD','Phi_diag','Y_K')}
        cls.pred={}
        if cls.m.get('predictions'):
            with np.load(q2.ROOT/cls.m['predictions']['path'],allow_pickle=False) as a:
                cls.pred={k:a[k].copy() for k in a.files}

    @classmethod
    def tearDownClass(cls):
        cls.stack.close();sys.meta_path.remove(cls.guard)

    def stacked(self,n,field):
        return np.concatenate([self.arrays[(n,c)][field].reshape(-1,3) if field!='Y_K'
                               else self.arrays[(n,c)][field].reshape(-1)
                               for c in ('C0','CX','CY')])

    def test_01_complete_and_algebra_gates(self):
        self.assertTrue(self.m['complete'],json.dumps({k:self.m.get(k) for k in ('failure','stop_reason','traceback')}))
        self.assertEqual(self.m['required_failures'],[])
        for c in self.m['checks']:self.assertEqual(c['status'],'PASS',str(c))
        # Scientific success is reported, never required to make code pass.
        self.assertIsInstance(self.m['matches_source'],bool)

    def test_02_exact_call_counts_order_and_no_physics(self):
        expected=['FULL_N128','FULL_N64','FULL_N32','DROP_PHI1_N128','DROP_PHI2_N128','DROP_PHI3_N128']
        self.assertEqual(self.m['completed_fit_ids'],expected)
        self.assertEqual(len(self.fit_calls),self.m['actual_fit_calls'])
        self.assertEqual(len(self.fit_calls)+self.m['reused_fits'],6)
        self.assertEqual(len(self.svd_calls)+self.m['reused_svd_records'],3)
        self.assertEqual([x['shape'] for x in self.fit_calls],[[49152,3],[12288,3],[3072,3],[49152,2],[49152,2],[49152,2]])
        self.assertTrue(all(x['rcond']==1e-12 for x in self.fit_calls))
        self.assertEqual([x['shape'] for x in self.svd_calls],[[49152,3],[12288,3],[3072,3]])
        self.assertTrue(all(not x['compute_uv'] for x in self.svd_calls))
        self.assertEqual(self.forbidden_calls,[]);self.assertEqual(self.guard.attempted,[])
        self.assertTrue(NoPhysicsImports.blocked.isdisjoint(sys.modules))

    def test_03_scaling_restoration_and_stationarity(self):
        for f in self.m['fits']:
            x=self.stacked(f['N'],'Phi_FD');y=self.stacked(f['N'],'Y_K').real
            d=np.sqrt(np.mean(x*x,axis=0));cols=f['columns']
            np.testing.assert_array_equal(d,f['scales'])
            z=(x/d)[:,cols];b=np.array(f['scaled_coefficients']);beta=np.array(f['beta'])
            self.assertEqual(f['rank'],len(cols));self.assertGreater(min(f['scaled_singular_values']),0)
            np.testing.assert_array_equal(b/d[cols],beta[cols])
            self.assertLessEqual(float(np.linalg.norm(x@beta-z@b)/max(np.linalg.norm(y),1e-30)),1e-10)
            stationarity=float(np.linalg.norm(z.T@(z@b-y))/(np.linalg.norm(z,'fro')*(np.linalg.norm(z@b)+np.linalg.norm(y))))
            self.assertAlmostEqual(stationarity,f['stationarity'],places=14)
            for j in set(range(3))-set(cols):self.assertEqual(beta[j],0.0)
        full=self.m['fits'][0]
        for f in self.m['fits'][3:]:self.assertEqual(f['scales'],full['scales'])

    def test_04_predictions_reconstruct_in_original_units(self):
        self.assertEqual(len(self.pred),17)
        for key,index in self.m['predictions']['arrays'].items():
            x=self.stacked(index['N'],index['feature_field'])
            beta=[1,-1,-1] if index['fit_id']=='SOURCE' else next(f['beta'] for f in self.m['fits'] if f['fit_id']==index['fit_id'])
            expected=x@np.asarray(beta,dtype=np.float64)
            np.testing.assert_array_equal(self.pred[key],expected)
            self.assertEqual(q2.ahash(self.pred[key]),index['sha256'])
            self.assertEqual(str(self.pred[key].dtype),'float64')

    def test_05_per_case_pooled_and_cross_resolution_errors(self):
        self.assertEqual(len(self.m['evaluations']),57)
        counts={name:sum(r['category']==name for r in self.m['evaluations']) for name in
                ('own_grid_calibration','cross_resolution_calibration','fixed_fit_analytic_diagnostic','unfitted_source_numeric','unfitted_source_analytic')}
        self.assertEqual(list(counts.values()),[24,6,9,9,9])
        for r in self.m['evaluations']:
            pred=self.pred[r['prediction_key']][r['start']:r['stop']]
            label=self.stacked(r['N'],'Y_K')[r['start']:r['stop']]
            delta=pred-label
            self.assertAlmostEqual(float(np.linalg.norm(delta)/np.linalg.norm(label)),r['relative_l2'],places=14)
            self.assertAlmostEqual(float(np.sqrt(np.mean(np.abs(delta)**2))),r['absolute_rms'],places=14)
            self.assertAlmostEqual(float(np.max(np.abs(delta))),r['maximum_absolute'],places=14)
            self.assertAlmostEqual(float(np.mean(np.abs(delta)**2)),r['mse'],places=14)
            if r['case_id']!='POOLED':self.assertEqual(r['stop']-r['start'],r['N']**2)

    def test_06_immutable_freeze_precedes_diagnostics(self):
        freeze=q2.read(q2.WORK/'FIT_FREEZE.json')
        self.assertEqual(freeze['primary_fit_id'],'FULL_N128')
        self.assertTrue(freeze['primary_role_immutable'])
        self.assertFalse(freeze['coefficients_compared_to_source'])
        self.assertEqual(q2.digest(q2.WORK/'FIT_FREEZE.json'),self.m['freeze_sha256'])
        events=[json.loads(line) for line in (q2.WORK/'fit_events.jsonl').read_text().splitlines()]
        completed=[i for i,e in enumerate(events) if e['event']=='FIT_COMPLETED']
        frozen=next(i for i,e in enumerate(events) if e['event']=='FIT_FREEZE_CREATED')
        diagnostic=next(i for i,e in enumerate(events) if e['event']=='POST_FREEZE_DIAGNOSTICS_STARTED')
        self.assertEqual(len(completed),6);self.assertLess(max(completed),frozen);self.assertLess(frozen,diagnostic)
        for f in freeze['fits']:
            later=next(x for x in self.m['fits'] if x['fit_id']==f['fit_id'])
            self.assertEqual(f['beta'],later['beta']);self.assertEqual(f['scaled_coefficients'],later['scaled_coefficients'])
            self.assertNotIn('signed_source_coefficient_error',f)

    def test_07_ablation_nesting_and_descriptive_target_logic(self):
        self.assertEqual(len(self.m['ablations']),3)
        for r in self.m['ablations']:
            self.assertAlmostEqual(r['mse_increase'],r['ablation_pooled_mse']-r['full_pooled_mse'],places=15)
            self.assertGreaterEqual(r['mse_increase'],-r['rounding_tolerance'])
        targets=self.m['descriptive_targets']
        self.assertEqual(self.m['matches_source'],targets['coefficient_target_passed'] and targets['each_case_error_target_passed'])
        self.assertEqual(self.m['primary_fit_id'],'FULL_N128')

    def test_08_inputs_old_code_and_plan_unchanged(self):
        plan=q2.read(q2.WORK/'fit_plan.json')
        self.assertEqual(q2.digest(q2.WORK/'fit_plan.json'),self.m['plan_sha256'])
        for path,h in {**plan['input_sha256'],**plan['code_sha256']}.items():self.assertEqual(q2.digest(q2.ROOT/path),h,path)
        old=q2.read(q2.WORK/'old_file_manifest.json')
        for path,item in old.items():
            if path not in plan['mutable_old_paths']:self.assertEqual(q2.digest(q2.ROOT/path),item['sha256'],path)
        ledger=(q2.ROOT/'workflow/budget_ledger.csv').read_bytes()
        self.assertTrue(ledger.startswith((q2.WORK/'before/workflow/budget_ledger.csv').read_bytes()))
        self.assertEqual(sum(x['fields_verified'] for x in self.m['input_verification']),189)


if __name__=='__main__':unittest.main()
