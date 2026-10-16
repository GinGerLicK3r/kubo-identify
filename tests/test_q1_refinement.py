"""One N256 batch; independent checks use compact saved statistics only."""
from contextlib import ExitStack
import json
import os
from pathlib import Path
import unittest
from unittest.mock import patch

assert os.environ.get('QGEOM_TASK_ID')=='Q1_2B_T004' and os.environ.get('QGEOM_ACCOUNTED_RUN'),'Use accounted runner'
import numpy as np
from qgeom.q1_refinement import Evaluation,ROOT,WORK,OUT,read,sha,write,metadata


class RefinementTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.output=Path(os.environ['QGEOM_OUTPUT_DIR']);cls.calls=[]
        original={name:getattr(np.linalg,name) for name in ('eigh','lstsq','svd')}
        def wrapped(name):
            def call(a,*args,**kw):
                count=sum(c['function']==name for c in cls.calls)
                assert count<({'eigh':6,'lstsq':1,'svd':1}[name]),'Extra numerical call'
                assert a.shape==((256,256,2,2) if name=='eigh' else (196608,3)),(name,a.shape)
                cls.calls.append(dict(function=name,shape=list(a.shape),kwargs=kw))
                return original[name](a,*args,**kw)
            return call
        def forbidden(*a,**kw):raise AssertionError('Unprescribed numerical solver')
        try:
            with ExitStack() as stack:
                for name in original:stack.enter_context(patch.object(np.linalg,name,wrapped(name)))
                for name in ('eig','eigvalsh','eigvals','inv','pinv','solve'):stack.enter_context(patch.object(np.linalg,name,forbidden))
                cls.m=Evaluation(cls.output).run()
        finally:write(cls.output/'call_audit.json',dict(calls=cls.calls,counts={k:sum(c['function']==k for c in cls.calls) for k in original},old_suites_run=False,shifted_solves=0))

    def test_01_completion_and_quality(self):
        self.assertTrue(self.m['complete']);self.assertTrue(self.m['numerical_quality']);self.assertFalse(self.m['required_failures'])
        self.assertEqual(len(self.m['blocks']),6);self.assertTrue(all(c['status']=='PASS' for c in self.m['checks']))

    def test_02_call_counts_and_order(self):
        self.assertEqual([c['function'] for c in self.calls],['eigh']*3+['lstsq','svd']+['eigh']*3)
        self.assertEqual(self.m['matrix_samples'],393216)

    def test_03_freezes_precede_comparisons_and_transfer(self):
        events=[json.loads(s) for s in (WORK/'evaluation_events.jsonl').read_text().splitlines()]
        types=[e['event'] for e in events];fit=types.index('FIT_FROZEN');rich=types.index('RICHARDSON_FROZEN')
        self.assertLess(fit,rich);self.assertLess(rich,types.index('SOURCE_COEFFICIENT_COMPARISON_AFTER_BOTH_FREEZES'))
        self.assertTrue(all(i>rich for i,e in enumerate(events) if e.get('case_id') in ('Tmix','Tani','Tcoupled')))
        self.assertTrue(all(i>rich for i,e in enumerate(events) if e['event']=='POST_FREEZE_PREDICTIONS'))
        self.assertEqual(sha(OUT/'FIT_FREEZE_N256.json'),self.m['fit_freeze_sha256'])
        self.assertEqual(sha(OUT/'RICHARDSON_FREEZE.json'),self.m['richardson_freeze_sha256'])

    def test_04_stats_identify_OLS_without_another_fit(self):
        stats=read(OUT/'fit_sufficient_stats.json');g=stats['global'];beta=np.asarray(self.m['fit']['beta'])
        gram=np.asarray(g['XtX']);xy=np.asarray(g['Xty'])
        self.assertEqual(g['rows'],196608);self.assertEqual(sum(s['rows'] for s in stats['calibration'].values()),g['rows'])
        self.assertLessEqual(float(np.linalg.norm(gram@beta-xy)/max(1,np.linalg.norm(xy))),1e-10)
        self.assertEqual(self.m['fit']['rank'],3);self.assertEqual(self.m['fit']['raw_rank'],3)
        reconstructed=float(g['yty']-2*beta@xy+beta@gram@beta+g['label_imaginary_energy'])
        measured=sum(b['predictions']['beta256_FD']['mse']*65536 for b in self.m['blocks'] if b['calibration'])
        self.assertLessEqual(abs(reconstructed-measured),5e-12*max(1,g['yty']))
        np.testing.assert_allclose(gram,sum(np.asarray(s['XtX']) for s in stats['calibration'].values()),rtol=1e-12,atol=1e-12)

    def test_05_all_predictor_MSEs_from_compact_statistics(self):
        stats=read(OUT/'diagnostic_sufficient_stats.json');beta=self.m['fit']['beta'];beta128=[r['beta128'] for r in self.m['coefficient_convergence']]
        for b in self.m['blocks']:
            for role,field,v in [('beta256_FD','Phi_FD',beta),('beta128_FD','Phi_FD',beta128),('source_FD','Phi_FD',[1,-1,-1]),('beta256_diag','Phi_diag',beta),('source_diag','Phi_diag',[1,-1,-1])]:
                v=np.asarray(v);s=stats[b['case_id']][field]
                rss=s['yty']-2*v@np.asarray(s['Xty'])+v@np.asarray(s['XtX'])@v+s['label_imaginary_energy']
                self.assertLessEqual(abs(rss-b['predictions'][role]['mse']*s['rows']),5e-12*max(1,s['yty']))
                mean=[float(v@np.asarray(s['sum_X'])/s['rows']-s['sum_y'][0]/s['rows']),-s['sum_y'][1]/s['rows']]
                np.testing.assert_allclose(mean,b['predictions'][role]['mean_residual'],rtol=1e-9,atol=1e-14)

    def test_06_witnesses_and_transient_storage(self):
        self.assertEqual(len(self.m['witnesses']),6)
        for w in self.m['witnesses']:
            self.assertEqual(sha(ROOT/w['path']),w['sha256'])
            with np.load(ROOT/w['path'],allow_pickle=False) as f:a={k:f[k] for k in f.files}
            self.assertEqual(metadata(a),w['fields']);self.assertEqual(a['Y_K'].shape,(4,));self.assertEqual(a['Phi_FD'].shape,(4,3))
        self.assertEqual(len(list(OUT.rglob('*.npz'))),6)
        self.assertTrue(all(r['storage']=='transient RAM only; no persistent path' for r in self.m['arrays']))

    def test_07_preserve_historical_evidence(self):
        plan=read(WORK/'evaluation_plan.json');old=read(WORK/'old_file_manifest.json')
        for rel,meta in old['files'].items():
            if rel not in plan['mutable_old_paths']:self.assertEqual(sha(ROOT/rel),meta['sha256'],rel)
        for rel,h in plan['code_sha256'].items():self.assertEqual(sha(ROOT/rel),h,rel)

    def test_08_report_scientific_criteria_without_selection(self):
        c=self.m['coefficient_source_comparison'];b=self.m['blocks']
        self.assertEqual(self.m['refinement_quality_success'],all(x['source_fd_improves'] for x in b))
        self.assertEqual(self.m['recovery_success'],c['each_improves_over_N128'] and c['maximum_below_0_003'] and all(x['descriptive_prediction_success'] for x in b if x['calibration']))
        self.assertEqual(self.m['exposed_transfer_success'],all(x['descriptive_prediction_success'] for x in b if not x['calibration']))


if __name__=='__main__':unittest.main()
