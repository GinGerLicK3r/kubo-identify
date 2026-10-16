"""Exactly one authorized two-case solve; tests reuse persisted evidence."""
from contextlib import ExitStack
import json
import os
from pathlib import Path
import sys
import unittest
from unittest.mock import patch
assert os.environ.get('QGEOM_TASK_ID')=='Q1_2B_T006' and os.environ.get('QGEOM_ACCOUNTED_RUN'),'Use accounted runner'
for name in ('OMP_NUM_THREADS','OMP_THREAD_LIMIT','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS','NUMEXPR_NUM_THREADS','BLIS_NUM_THREADS'):
    assert os.environ[name]=='2','Thread caps must precede NumPy import'
import numpy as np
from qgeom import q1_finaltest as q


class FinalTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.output=Path(os.environ['QGEOM_OUTPUT_DIR']);calls=[];access=[]
        original=np.linalg.eigh;matrix=q.model.matrices;analytic=q.expanded.analytic;features=q.expanded.features
        cfg=q.read(q.WORK/'evaluation_plan.json')['config'];expected={p['case_id']:p for p in cfg['models']}
        def eigh(a,*args,**kwargs):
            assert a.shape==(256,256,2,2) and len(calls)<2
            calls.append(dict(name='eigh',shape=list(a.shape)));return original(a,*args,**kwargs)
        def model_guard(x,y,p):
            assert p['case_id'] in expected and p==expected[p['case_id']] and x.shape==y.shape==(256,256)
            assert not any(a['path']=='matrices' and a['case_id']==p['case_id'] for a in access)
            events=[json.loads(s) for s in (q.WORK/'exposure_events.jsonl').read_text(encoding='utf-8').splitlines()]
            assert any(e['event']=='FINAL_TEST_EXPOSURE_START' and e['case_ids']==list(q.CASES) for e in events)
            access.append(dict(path='matrices',case_id=p['case_id']));return matrix(x,y,p)
        def analytic_guard(x,y,p):
            assert p==expected[p['case_id']] and all((q.OUT/f'PRIMARY_{cid}.json').exists() for cid in q.CASES)
            access.append(dict(path='analytic_geometry',case_id=p['case_id']));return analytic(x,y,p)
        def features_guard(g,gap,sx,sy,cid):
            assert cid in expected and gap.shape==(256,256)
            access.append(dict(path='features',case_id=cid));return features(g,gap,sx,sy,cid)
        def forbidden(*args,**kwargs):raise AssertionError('Fitting/decomposition outside the two authorized eigensolves is forbidden')
        try:
            with ExitStack() as stack:
                stack.enter_context(patch.object(np.linalg,'eigh',eigh))
                for k in ('lstsq','solve','svd','eig','eigvals','eigvalsh','inv','pinv'):
                    stack.enter_context(patch.object(np.linalg,k,forbidden))
                stack.enter_context(patch.object(q.model,'matrices',model_guard))
                stack.enter_context(patch.object(q.expanded,'analytic',analytic_guard))
                stack.enter_context(patch.object(q.expanded,'features',features_guard))
                cls.m=q.Evaluation(cls.output).run()
        finally:
            q.write(cls.output/'call_audit.json',dict(calls=calls,numerical_case_access=access,
                eigh_calls=len(calls),model_evaluations=sum(a['path']=='matrices' for a in access),
                matrix_samples=sum(c['shape'][0]*c['shape'][1] for c in calls),
                fits=0,svds=0,optimizations=0,shifted_solves=0,forbidden_calls_raise=True,
                fitter_module_loaded='qgeom.q1_discovery_fit' in sys.modules))
        cls.calls=calls;cls.access=access

    def test_01_complete_numerical_quality(self):
        self.assertTrue(self.m['complete']);self.assertTrue(self.m['numerical_quality'])
        self.assertFalse(self.m['required_failures']);self.assertTrue(all(c['status']=='PASS' for c in self.m['checks']))

    def test_02_exact_scope_and_restored_authorization(self):
        self.assertEqual(len(self.calls),2);self.assertEqual(self.m['matrix_samples'],131072)
        self.assertEqual([a['case_id'] for a in self.access if a['path']=='matrices'],list(q.CASES))
        self.assertEqual(self.m['exposed_cases'],list(q.CASES));self.assertEqual(self.m['fits'],0)
        self.assertEqual(q.model.ALLOWED,q.expanded.ALLOWED)
        self.assertEqual(q.model.ALLOWED,('H1','H2','H3','H4','H5','H6'))
        self.assertNotIn('qgeom.q1_discovery_fit',sys.modules)

    def test_03_exact_frozen_coefficients(self):
        c=q.read(q.OUT/'FROZEN_COEFFICIENTS.json');plan=q.read(q.WORK/'evaluation_plan.json')
        frozen=q.read(q.ROOT/plan['config']['freeze_path'])
        self.assertEqual(c['predictors']['primary'],frozen['selected']['beta'])
        self.assertEqual(c['predictors']['full_OLS'],frozen['full_OLS']['beta'])
        self.assertEqual(c['predictors']['selected_Ridge'],frozen['ridge_path'][frozen['selected_ridge_index']]['beta'])
        self.assertEqual(c['fields'],q.metadata({k:np.asarray(b,dtype=np.float64) for k,b in c['predictors'].items()}))
        self.assertEqual(q.sha(q.ROOT/plan['config']['freeze_path']),self.m['selection_sha256'])
        self.assertEqual(q.sha(q.ROOT/plan['config']['reserved_path']),self.m['reserved_sha256'])

    def test_04_primary_persistence_precedes_diagnostics(self):
        events=[json.loads(s) for s in (q.WORK/'exposure_events.jsonl').read_text(encoding='utf-8').splitlines()]
        names=[e['event'] for e in events]
        self.assertEqual(names[0],'PLAN_AND_INPUTS_VERIFIED')
        self.assertLess(names.index('FINAL_TEST_EXPOSURE_START'),names.index('MODEL_EVALUATION_START'))
        persisted=[i for i,n in enumerate(names) if n=='PRIMARY_PREDICTION_PERSISTED']
        self.assertEqual(len(persisted),2)
        self.assertLess(max(persisted),names.index('ANALYTIC_GEOMETRY_START_AFTER_PRIMARY_PERSISTENCE'))
        if self.m['frozen_prediction_success']:
            self.assertLess(names.index('PRIMARY_DECISION_PERSISTED'),names.index('SOURCE_DIAGNOSTICS_START_AFTER_PRIMARY_DECISION'))
        for r in self.m['primary_records']:self.assertEqual(q.sha(q.ROOT/r['path']),r['sha256'])
        self.assertEqual(q.sha(q.OUT/'PRIMARY_TEST_RESULT.json'),self.m['primary_test_result_sha256'])

    def test_05_sufficient_statistics_reconstruct_errors(self):
        stats=q.read(q.OUT/'sufficient_statistics.json')['per_model']
        coef=q.read(q.OUT/'FROZEN_COEFFICIENTS.json')['predictors']
        for cid,s in stats.items():
            self.assertEqual(s['rows'],65536)
            records={'primary':next(r['error'] for r in self.m['primary_records'] if r['case_id']==cid)}
            if self.m['source_diagnostics']:
                diagnostic=next(r for r in self.m['source_diagnostics'] if r['case_id']==cid)
                records.update({k:diagnostic[k] for k in ('full_OLS','selected_Ridge')})
            for k,err in records.items():
                b=np.asarray(coef[k]);rss=s['t']-2*b@np.asarray(s['v'])+b@np.asarray(s['G'])@b+s['imaginary_label_energy']
                self.assertLessEqual(abs(rss-err['mse']*s['rows']),5e-11*max(1,s['t']))
                residual_mean=b@np.asarray(s['feature_means'])-complex(*s['label_mean'])
                self.assertLessEqual(abs(residual_mean-complex(*err['mean_residual'])),1e-12)

    def test_06_witnesses(self):
        self.assertEqual(len(self.m['witnesses']),2)
        b=np.asarray(q.read(q.OUT/'FROZEN_COEFFICIENTS.json')['predictors']['primary'])
        support=q.read(q.OUT/'FROZEN_COEFFICIENTS.json')['primary_support']
        for w in self.m['witnesses']:
            self.assertEqual(q.sha(q.ROOT/w['path']),w['sha256'])
            with np.load(q.ROOT/w['path'],allow_pickle=False) as z:a={k:z[k] for k in z.files}
            self.assertEqual(q.metadata(a),w['fields']);self.assertEqual(a['X_FD'].shape,(4,12))
            np.testing.assert_array_equal(a['selected_features'],a['X_FD'][:,support])
            np.testing.assert_allclose(a['X_FD']@b,a['prediction'],rtol=1e-14,atol=1e-16)
            np.testing.assert_array_equal(a['k'],-np.pi+2*np.pi*a['grid_indices']/256)
        self.assertEqual(len(list(q.OUT.rglob('*.npz'))),2)

    def test_07_fixed_primary_rule(self):
        rec=q.read(q.OUT/'PRIMARY_TEST_RESULT.json');errors=[r['error']['relative_l2'] for r in rec['cases']]
        self.assertEqual(rec['frozen_prediction_success'],all(r<.01 for r in errors))
        self.assertEqual(rec['aggregate_relative_l2'],float(np.sqrt(np.mean(np.square(errors)))))
        self.assertEqual(rec['frozen_prediction_success'],self.m['frozen_prediction_success'])
        if not rec['frozen_prediction_success']:
            self.assertEqual(self.m['stop_reason'],'REQUIRED_SCIENTIFIC_CRITERION_FAILED')
            self.assertFalse(self.m['source_diagnostics'])

    def test_08_prior_evidence_immutable(self):
        plan=q.read(q.WORK/'evaluation_plan.json');old=q.read(q.WORK/'old_file_manifest.json')
        for rel,meta in old['files'].items():
            if rel not in plan['mutable_old_paths']:self.assertEqual(q.sha(q.ROOT/rel),meta['sha256'],rel)
        for rel,h in plan['code_sha256'].items():self.assertEqual(q.sha(q.ROOT/rel),h,rel)

if __name__=='__main__':unittest.main()
