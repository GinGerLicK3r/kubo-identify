"""Single authorized science batch; audits reuse its sufficient statistics."""
from contextlib import ExitStack
import json
import os
from pathlib import Path
import unittest
from unittest.mock import patch
assert os.environ.get('QGEOM_TASK_ID')=='Q1_2B_T005' and os.environ.get('QGEOM_ACCOUNTED_RUN'),'Use accounted runner'
import numpy as np
from qgeom import q1_discovery as q,q1_discovery_fit as fit


class DiscoveryTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.output=Path(os.environ['QGEOM_OUTPUT_DIR']);calls=[];cases=[]
        orig={k:getattr(np.linalg,k) for k in ('eigh','lstsq','solve')};matrix=q.model.matrices;analytic=q.expanded.analytic;features=q.expanded.features
        def wrap(name):
            def call(a,*args,**kw):
                if name=='eigh':assert a.shape==(256,256,2,2) and sum(c['name']=='eigh' for c in calls)<6
                if name=='lstsq':assert a.shape[0]==262144 and 1<=a.shape[1]<=12
                calls.append(dict(name=name,shape=list(a.shape)));return orig[name](a,*args,**kw)
            return call
        def model_guard(x,y,p):
            assert p['case_id'] in ('H1','H2','H3','H4','H5','H6');cases.append(dict(path='matrices',case_id=p['case_id']));return matrix(x,y,p)
        def diag_guard(x,y,p):
            assert p['case_id'] in q.model.ALLOWED;cases.append(dict(path='analytic_geometry',case_id=p['case_id']));return analytic(x,y,p)
        def feature_guard(g,gap,sx,sy,cid):
            assert cid in q.model.ALLOWED;cases.append(dict(path='features',case_id=cid));return features(g,gap,sx,sy,cid)
        def forbidden(*a,**kw):raise AssertionError('Unprescribed decomposition')
        try:
            with ExitStack() as stack:
                for k in orig:stack.enter_context(patch.object(np.linalg,k,wrap(k)))
                for k in ('eig','eigvals','eigvalsh','inv','pinv','svd'):stack.enter_context(patch.object(np.linalg,k,forbidden))
                stack.enter_context(patch.object(q.model,'matrices',model_guard));stack.enter_context(patch.object(q.expanded,'analytic',diag_guard));stack.enter_context(patch.object(q.expanded,'features',feature_guard))
                cls.m=q.Evaluation(cls.output).run()
        finally:q.write(cls.output/'call_audit.json',dict(calls=calls,numerical_case_access=cases,counts={k:sum(c['name']==k for c in calls) for k in orig},reserved_evaluations=0))
        cls.calls=calls

    def test_01_complete_numerical_QA(self):
        self.assertTrue(self.m['complete']);self.assertTrue(self.m['numerical_quality']);self.assertFalse(self.m['required_failures'])
        self.assertTrue(all(c['status']=='PASS' for c in self.m['checks']))

    def test_02_scope_calls_and_reserved_integrity(self):
        self.assertEqual(sum(c['name']=='eigh' for c in self.calls),6)
        self.assertEqual(sum(c['name']=='lstsq' for c in self.calls),1+self.m['support_ols_calls'])
        self.assertEqual(self.m['ridge_calls'],11);self.assertEqual(self.m['lasso_problems'],31)
        self.assertEqual(self.m['exposed_ids'],list(q.model.ALLOWED))
        self.assertEqual(q.sha(q.WORK/'reserved_test_manifest.json'),self.m['reserved_manifest_sha256'])

    def test_03_lasso_KKT_and_objectives(self):
        st=q.read(q.OUT/'sufficient_statistics.json')['scaled_training'];g=np.asarray(st['G_over_M']);v=np.asarray(st['v_over_M']);t=st['t_over_M']
        for i,rec in enumerate(self.m['lasso']):
            b=np.asarray(rec['scaled_coefficients']);lam=rec['lambda_value']
            self.assertEqual(lam,self.m['lambda_max']*10**(-5*i/30))
            self.assertLessEqual(fit.kkt(g,v,b,lam)/rec['kkt_denominator'],1e-9)
            self.assertAlmostEqual(0.5*(t-2*v@b+b@g@b)+lam*np.abs(b).sum(),rec['objective'],places=15)
            self.assertEqual(np.flatnonzero(b!=0).tolist(),rec['support'])

    def test_04_statistics_reconstruct_every_model_L2(self):
        st=q.read(q.OUT/'sufficient_statistics.json');records=[self.m['full_ols']]+self.m['ridge']+self.m['refits']
        for rec in records:
            beta=np.asarray(rec['beta'])
            for cid,s in st['per_model'].items():
                rss=s['t']-2*beta@np.asarray(s['v'])+beta@np.asarray(s['G'])@beta+s['imaginary_label_energy']
                measured=rec['errors'][cid]['mse']*s['rows']
                self.assertLessEqual(abs(rss-measured),5e-11*max(1,s['t']))
        g=np.asarray(st['scaled_training']['G_over_M']);v=np.asarray(st['scaled_training']['v_over_M'])
        for rec in [self.m['full_ols']]+self.m['refits']:
            b=np.asarray(rec['scaled_coefficients']);ids=rec['support']
            self.assertLessEqual(float(np.max(np.abs((g@b-v)[ids]))),1e-10)
        for rec in self.m['ridge']:
            b=np.asarray(rec['scaled_coefficients'])
            self.assertLessEqual(float(np.max(np.abs((g+rec['lambda_value']*np.eye(12))@b-v))),1e-10)

    def test_05_selection_and_deduplication(self):
        supports=[tuple(r['support']) for r in self.m['refits']];self.assertEqual(len(supports),len(set(supports)))
        reached=set(tuple(r['support']) for r in self.m['lasso'] if r['support']);self.assertEqual(reached,set(supports))
        self.assertEqual(fit.select(self.m['refits'],1e-12),self.m['selected'])
        self.assertEqual(self.m['selected_ridge_index'],min(range(11),key=lambda i:self.m['ridge'][i]['validation_aggregate']))

    def test_06_source_follows_selection_freeze(self):
        events=[json.loads(s) for s in (q.WORK/'evaluation_events.jsonl').read_text().splitlines()];types=[e['event'] for e in events]
        self.assertLess(types.index('SELECTION_FROZEN'),types.index('SOURCE_COMPARISON_START_AFTER_FREEZE'))
        self.assertEqual(types[0],'PLAN_AND_RESERVED_MANIFEST_FROZEN')
        self.assertEqual(q.sha(q.OUT/'SELECTION_FREEZE.json'),self.m['selection_freeze_sha256'])

    def test_07_witnesses_and_no_full_persistent_arrays(self):
        self.assertEqual(len(self.m['witnesses']),6)
        for w in self.m['witnesses']:
            self.assertEqual(q.sha(q.ROOT/w['path']),w['sha256'])
            with np.load(q.ROOT/w['path'],allow_pickle=False) as z:a={k:z[k] for k in z.files}
            self.assertEqual(q.metadata(a),w['fields']);self.assertEqual(a['X_FD'].shape,(4,12))
        self.assertEqual(len(list(q.OUT.rglob('*.npz'))),6)

    def test_08_preserve_prior_evidence(self):
        plan=q.read(q.WORK/'evaluation_plan.json');old=q.read(q.WORK/'old_file_manifest.json')
        for rel,info in old['files'].items():
            if rel not in plan['mutable_old_paths']:self.assertEqual(q.sha(q.ROOT/rel),info['sha256'],rel)
        for rel,h in plan['code_sha256'].items():self.assertEqual(q.sha(q.ROOT/rel),h,rel)


if __name__=='__main__':unittest.main()
