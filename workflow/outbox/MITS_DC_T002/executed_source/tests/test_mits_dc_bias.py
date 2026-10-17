"""Only run through the accounted MITS_DC_T002 stage runner."""
import ast
import inspect
import os
from pathlib import Path
import unittest
from unittest.mock import patch
import numpy as np
from qgeom import geometry, dc_features, kubo, mits_dc_bias_run as run

class SpectralBackendTask(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.stage=os.environ['QGEOM_STAGE'];cls.output=Path(os.environ['QGEOM_OUTPUT_DIR'])
        cls.experiment=run.Experiment(cls.output,cls.stage)
        # Any attempted regeneration is a failure, including diagnostic labels.
        with patch.object(kubo,'symmetric_dc_integrand',side_effect=AssertionError('Raw-label regeneration forbidden')) as raw:
            cls.m=cls.experiment.run()
            cls.raw_calls=raw.call_count

    def test_01_stage_and_cached_labels(self):
        self.assertIn(self.stage,self.m['completed_stages'],self.m.get('traceback'))
        self.assertFalse(self.m['required_failures'])
        self.assertNotIn('stop_reason',self.m)
        self.assertEqual(self.raw_calls,0)
        self.assertEqual(self.m['raw_label_evaluations'],0)
        for rec in self.m['blocks'].values():
            self.assertTrue(rec['label_reused']);self.assertEqual(rec['N'],64)
            self.assertEqual(rec['parent']['sha256'],run.sha(run.ROOT/rec['parent']['path']))

    def test_02_general_finite_dimensional_derivatives(self):
        if self.stage!='preflight':self.skipTest('Algebraic API fixture already verified in preflight')
        # Synthetic algebraic fixture, not an added physical model or response case.
        rng=np.random.default_rng(6042)
        a=rng.normal(size=(2,4,4))+1j*rng.normal(size=(2,4,4))
        q,_=np.linalg.qr(a)
        e=np.broadcast_to(np.array([-2.,-.3,1.1,3.]),(2,4))
        H=(q*e[...,None,:])@q.conj().swapaxes(-1,-2)
        k=rng.normal(size=(2,2,4,4))+1j*rng.normal(size=(2,2,4,4))
        k=(k+k.conj().swapaxes(-1,-2))/2
        phases=np.exp(1j*rng.uniform(-np.pi,np.pi,e.shape))
        for n in range(4):
            dp=[geometry.spectral_projector_derivative(e,q,t,n) for t in k]
            eps=1e-5
            for t,derivative in zip(k,dp):
                _,plus=np.linalg.eigh(H+eps*t);_,minus=np.linalg.eigh(H-eps*t)
                projector=lambda v:v[..., :,n,None]*v[...,None,:,n].conj()
                finite=(projector(plus)-projector(minus))/(2*eps)
                np.testing.assert_allclose(derivative,finite,atol=2e-8,rtol=2e-8)
                np.testing.assert_allclose(derivative,derivative.conj().swapaxes(-1,-2),atol=1e-13)
                np.testing.assert_allclose(np.trace(derivative,axis1=-2,axis2=-1),0,atol=1e-12)
                rephased=geometry.spectral_projector_derivative(e,q*phases[...,None,:],t,n)
                np.testing.assert_allclose(rephased,derivative,atol=1e-12,rtol=1e-12)
            for i,j in ((0,0),(1,1),(0,1)):
                a=geometry.quantum_metric_from_projector_derivatives(dp[i],dp[j])
                b=geometry.quantum_metric_from_interband_matrix_elements(e,q,k[i],k[j],n)
                np.testing.assert_allclose(a,b,atol=1e-12,rtol=1e-12)
        bad=e.copy();bad[:,1]=bad[:,0]
        for func,args in [(geometry.spectral_projector_derivative,(bad,q,k[0],0)),
                          (geometry.quantum_metric_from_interband_matrix_elements,(bad,q,k[0],k[1],0))]:
            with self.assertRaisesRegex(ValueError,'Degenerate'):func(*args)
        with self.assertRaisesRegex(ValueError,'Hermitian'):
            geometry.spectral_projector_derivative(e,q,k[0]+1j*np.eye(4),0)
        single=geometry.spectral_projector_derivative(e[0],q[0],k[0,0],2)
        np.testing.assert_allclose(single,geometry.spectral_projector_derivative(e,q,k[0],2)[0],atol=1e-13)

    def test_03_dependency_separation(self):
        for module,forbidden in [(kubo,{'geometry','dc_features','basis','discovery'}),
                (geometry,{'kubo','discovery','basis','mits_dc_model'}),
                (dc_features,{'kubo','discovery','mits_dc_model'})]:
            tree=ast.parse(inspect.getsource(module))
            imports=[n.module for n in ast.walk(tree) if isinstance(n,ast.ImportFrom)]
            imports += [a.name for n in ast.walk(tree) if isinstance(n,ast.Import) for a in n.names]
            self.assertFalse(forbidden.intersection(imports))
        for rel in ('src/qgeom/kubo.py','src/qgeom/discovery.py','src/qgeom/q1_discovery_fit.py','src/qgeom/spectral.py'):
            self.assertEqual(run.sha(run.ROOT/rel),self.experiment.plan['protected_sha256'][rel])

    def test_04_metric_gauge_analytic_and_backend_switch(self):
        if self.stage=='preflight':self.skipTest('Fixed-grid checks belong to data stage')
        rows=self.m['metric_checks']
        models={'M1','M2','M3','M4'} if self.stage!='final' else {'M1','M2','M3','M4','M5','M6'}
        self.assertEqual({r['model'] for r in rows},models)
        self.assertEqual(len(rows),len(models)*3*6)
        self.assertTrue(all(r['passed'] for r in rows if r['limit'] is not None))
        self.assertTrue(all(r['passed'] for r in self.m['checks'] if r['name']=='FD_fallback_reproduces_parent_X'))
        with self.assertRaisesRegex(ValueError,'Unknown metric backend'):
            dc_features.band_geometry(np.diag([-1.,1.]),np.eye(2),np.eye(2),metric_backend='bad')
        with self.assertRaisesRegex(ValueError,'spacing'):
            dc_features.band_geometry(np.diag([-1.,1.]),np.eye(2),np.eye(2),metric_backend='projector_fd')

    def test_05_nonmetric_column_invariance(self):
        if self.stage=='preflight':self.skipTest('No new design columns in preflight')
        self.assertEqual(len(self.m['nonmetric_checks']),len(self.m['blocks'])*6)
        self.assertTrue(all(r['passed'] for r in self.m['nonmetric_checks']))

    def test_06_selection_and_exposure_chronology(self):
        events=self.m['events']
        if self.stage in ('preflight','data'):
            self.assertNotIn('regression',self.m)
            self.assertFalse(any(e['event']=='PREVIOUSLY_EXPOSED_DIAGNOSTIC_START' for e in events))
        else:
            reg=self.m['regression'];selected=reg['selected']
            self.assertEqual(len(reg['lasso']),31);self.assertEqual(len(reg['ridge']),11)
            self.assertTrue(all(r['converged'] for r in reg['lasso']))
            self.assertEqual(len(selected['support']),min(len(r['support']) for r in reg['refits'] if r['acceptable']))
            self.assertTrue(all(r['relative_l2']<.01 for r in selected['validation_errors'].values()))
            frozen=next(i for i,e in enumerate(events) if e['event']=='SELECTION_FROZEN')
            forced=next(i for i,e in enumerate(events) if e['event']=='FORCED_OLD_SUPPORT_DIAGNOSTIC_COMPLETED')
            self.assertGreater(forced,frozen)
            self.assertEqual(run.sha(run.WORK/'SELECTION_FREEZE_T002.json'),self.m['selection_freeze_sha256'])
            for i,e in enumerate(events):
                if e['event']=='PREVIOUSLY_EXPOSED_DIAGNOSTIC_START':self.assertGreater(i,frozen)
            if self.stage=='final':
                self.assertEqual([e['model'] for e in events if e['event']=='PREVIOUSLY_EXPOSED_DIAGNOSTIC_START'],['M5','M6'])
                self.assertEqual(self.m['previously_exposed_summary']['blocks'],12)
                self.assertTrue(all(r['role']=='previously_exposed_diagnostic' for r in self.m['response_errors'] if r['block'].startswith(('M5_','M6_'))))

    def test_07_deterministic_fit_reproduction_from_cached_labels(self):
        if self.stage!='fit':self.skipTest('One accounted deterministic fit reproduction in fit stage')
        training=self.experiment.blocks('train');validation=self.experiment.blocks('validation')
        with patch.object(kubo,'symmetric_dc_integrand',side_effect=AssertionError('No label regeneration')):
            reproduced=run.discover_formula(training,validation,self.experiment.library,self.experiment.cfg)
        expected=self.m['regression']
        self.assertEqual(reproduced,expected)
        run.write(self.output/'deterministic_fit_reproduction.json',dict(passed=True,
            comparison='Exact JSON equality of full OLS, 11 Ridge, 31 LASSO, all support refits, scales, selection and errors',
            cached_training_blocks=18,cached_validation_blocks=6,raw_label_evaluations=0))

    def test_08_preservation_and_limits(self):
        plan=self.experiment.plan
        for rel,h in plan['protected_sha256'].items():self.assertEqual(run.sha(run.ROOT/rel),h,rel)
        self.assertTrue((run.ROOT/'workflow/budget_ledger.csv').read_bytes().startswith((run.WORK/'before/workflow/budget_ledger.csv').read_bytes()))
        command=run.read(self.output/'command.json')
        self.assertLessEqual(command['timeout_seconds'],30)
        self.assertEqual(command['task_limit_seconds'],90);self.assertEqual(command['project_limit_seconds'],600)

if __name__=='__main__': unittest.main()
