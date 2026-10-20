"""Small synthetic method tests; no microscopic or Hamiltonian evaluation."""
import json
import os
from pathlib import Path
import sys
import unittest
from unittest.mock import patch
import numpy as np
from qgeom.discovery.rational_coeff import (PositiveBernsteinRationalCoefficient,PositiveShepardCoefficient,
    bernstein_tensor,TransformIneligible,coefficient_from_spec)
from qgeom.discovery.coordinate_charts import AffineMonotoneChart
from qgeom.validation.coverage import CoverageError
from qgeom.benchmarks.optical_tensor.method_dev import ROOT,WORK,ExposedDataLoader,read,sha


class RationalDevelopment(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.chart=AffineMonotoneChart(['x','y'],[[-1,1],[-1,1]],[[1,.15],[0,1]],[0,0],['u','v'],fixed_parameters={'eta':.12})
        a,b=np.meshgrid(np.linspace(-1,1,9),np.linspace(-1,1,9),indexing='ij')
        cls.x=dict(x=a.ravel(),y=b.ravel(),eta=.12)
        cls.cfg=dict(chart=cls.chart.to_dict(),transform='IDENTITY',noise_floor=1e-12,
            numerator_degrees=[1,1],denominator_degrees=[1,1],denominator_bounds=[.05,20.],ridge=0.,solver_tolerance=1e-12,solver_max_iterations=200)
        u=cls.chart.forward(cls.x);box=cls.chart.image_domains()
        cls.t=(np.column_stack([u[n] for n in cls.chart.output_names])-box[:,0])/(box[:,1]-box[:,0])

    def test_synthetic_positive_rational_two_solves(self):
        t=self.t;values=(2+.2*(2*t[:,0]-1)+.1*(2*t[:,1]-1))/(1+.3*t[:,0]+.2*t[:,1])
        model=PositiveBernsteinRationalCoefficient.fit(self.x,values,config=self.cfg)
        np.testing.assert_allclose(model.predict(self.x),values,rtol=1e-9,atol=1e-10)
        self.assertEqual(len(model.to_spec()['solver_diagnostics']),2)
        self.assertEqual([r['weighting'] for r in model.to_spec()['solver_diagnostics']],['uniform','1/Q_initial'])
        self.assertTrue(all(r['success'] for r in model.to_spec()['solver_diagnostics']))

    def test_sign_changing_numerator_and_log_ineligibility(self):
        values=(2*self.t[:,0]-1)/(1+.3*self.t[:,1])
        model=PositiveBernsteinRationalCoefficient.fit(self.x,values,config=self.cfg)
        np.testing.assert_allclose(model.predict(self.x),values,rtol=1e-9,atol=1e-10)
        self.assertTrue(np.all(model.components(self.x)[1]>0))
        for cls in (PositiveBernsteinRationalCoefficient,PositiveShepardCoefficient):
            with self.assertRaises(TransformIneligible):cls.fit(self.x,values,config=dict(self.cfg,transform='LOG_FIXED_SIGN',rho=.12))

    def test_bernstein_global_certificate_interior_and_edges(self):
        x,y=np.meshgrid(np.linspace(0,1,17),np.linspace(0,1,19),indexing='ij');t=np.column_stack((x.ravel(),y.ravel()))
        for degrees in ((1,3),(2,4)):
            basis=bernstein_tensor(t,degrees);np.testing.assert_allclose(basis.sum(axis=1),1,atol=1e-14)
            self.assertTrue(np.all(basis>=0));coefficients=np.linspace(.05,20,basis.shape[1]);coefficients[0]=1.
            q=basis@coefficients;self.assertGreaterEqual(q.min(),.05-1e-12);self.assertLessEqual(q.max(),20+1e-12)

    def test_signed_log_scale_restoration(self):
        for sign in (1.,-1.):
            values=sign*3*np.exp(.15*(2*self.t[:,0]-1)-.2*(2*self.t[:,1]-1))
            cfg=dict(self.cfg,transform='LOG_FIXED_SIGN')
            model=PositiveBernsteinRationalCoefficient.fit(self.x,values,config=cfg)
            np.testing.assert_allclose(model.predict(self.x),values,rtol=1e-8,atol=1e-9)
            self.assertEqual(model.target['sign'],sign)
            self.assertAlmostEqual(model.target['log_scale'],float(np.mean(np.log(np.abs(values)))))
            shepard=PositiveShepardCoefficient.fit(self.x,values,config=dict(cfg,rho=.12))
            self.assertTrue(np.all(sign*shepard.predict(self.x)>0))

    def test_shepard_positive_weights_continuity_and_all_centers(self):
        values=2+.1*self.x['x']-.2*self.x['y'];model=PositiveShepardCoefficient.fit(self.x,values,config=dict(self.cfg,rho=.12))
        self.assertEqual(len(model.centers),81)
        self.assertTrue(np.all(model.components(self.x)[1]>0))
        around=dict(x=np.array([-1e-8,0.,1e-8]),y=np.zeros(3),eta=.12)
        p=model.predict(around);self.assertLess(np.max(np.abs(np.diff(p))),1e-6)
        self.assertGreaterEqual(model.predict(self.x).min(),values.min()-1e-12)
        self.assertLessEqual(model.predict(self.x).max(),values.max()+1e-12)

    def test_single_chart_and_raw_domain_guards(self):
        model=PositiveShepardCoefficient.fit(self.x,np.ones(81),config=dict(self.cfg,rho=.12))
        np.testing.assert_array_equal(model.centers,self.t)
        for data in (dict(x=[1.01],y=[0.]),dict(x=[0.],y=[0.],eta=.13),dict(x=[float('nan')],y=[0.])):
            with self.assertRaises(CoverageError):model.predict(data)

    def test_train_only_scale_and_serialization_roundtrip(self):
        values=2+.1*self.x['x'];out=Path(os.environ['QGEOM_OUTPUT_DIR'])
        for cls in (PositiveBernsteinRationalCoefficient,PositiveShepardCoefficient):
            model=cls.fit(self.x,values,config=dict(self.cfg,ridge=1e-6,rho=.12))
            original=json.dumps(model.to_spec());self.assertAlmostEqual(model.target['training_rms'],float(np.sqrt(np.mean(values**2))))
            prediction=model.predict(dict(x=[-.5,.3],y=[.4,-.2],eta=.12))
            self.assertEqual(json.dumps(model.to_spec()),original)
            path=out/(cls.__name__+'.json');model.save(path)
            np.testing.assert_array_equal(cls.load(path).predict(self.x),model.predict(self.x))
            np.testing.assert_array_equal(coefficient_from_spec(json.loads(original)).predict(dict(x=[-.5,.3],y=[.4,-.2],eta=.12)),prediction)

    def test_loader_denies_reserved_paths_before_io(self):
        loader=ExposedDataLoader(read(WORK/'INPUT_CONTRACT.json'))
        with patch('numpy.load',side_effect=AssertionError('Unauthorized dataset IO')) as mocked:
            for key in ('spectral_final','fresh_jet','OPT_F1','OPT_F2','../OPTICAL_T002R/spectral_final_new_tomography.npz',
                str(ROOT/'workflow/outbox/OPTICAL_T002R/train_pooled.npz')):
                with self.assertRaises(PermissionError):loader.load_npz(key)
            self.assertEqual(mocked.call_count,0)
        with patch('numpy.load',wraps=np.load) as mocked:
            self.assertEqual(len(loader.load_npz('train')['Delta']),736)
            self.assertEqual(len(loader.load_npz('development')['Delta']),128)
            self.assertEqual(mocked.call_count,2)
        with self.assertRaises(PermissionError):loader.metadata('online_answer')

    def test_core_boundaries_and_zero_microscopic_imports(self):
        from qgeom.validation.audits import import_graph,boundary_violations
        graph=import_graph(ROOT/'src/qgeom');self.assertEqual(boundary_violations(graph),[])
        bad=dict(graph);bad['qgeom.discovery.rational_coeff']=['qgeom.benchmarks.optical_tensor.observable']
        self.assertTrue(boundary_violations(bad))
        self.assertNotIn('qgeom.observables.optical',sys.modules)
        self.assertNotIn('qgeom.benchmarks.optical_tensor.final_models',sys.modules)
        (Path(os.environ['QGEOM_OUTPUT_DIR'])/'import_audit.json').write_text(json.dumps(dict(graph=graph,violations=[],negative_control=True,
            raw_optical_imported=False,final_models_imported=False),indent=2))

    def test_unchanged_prior_fixture_evidence_without_new_kubo_calls(self):
        # The ticket's absolute zero-evaluation rule precludes rerunning raw fixtures.
        # Verify their original passing evidence and the exact source they tested.
        contract=read(WORK/'INPUT_CONTRACT.json')
        for item in contract['prior_fixture_evidence']:
            self.assertEqual(sha(ROOT/item['path']),item['sha256'])
        for name,digest in contract['unchanged_legacy_sources'].items():self.assertEqual(sha(ROOT/name),digest)
        run=read(ROOT/'workflow/outbox/OPTICAL_T002R/commands/robust-prepare-train-01/result.json')
        self.assertEqual(run['status'],'PASSED')
        log=(ROOT/'workflow/outbox/OPTICAL_T002R/commands/robust-prepare-train-01/test_output.txt').read_text()
        self.assertIn('test_old_golden_checks_unchanged',log);self.assertIn('Ran 9 tests',log);self.assertIn('OK',log)
        # No previously failed model or scientific state is promoted here.
        self.assertEqual(read(ROOT/'workflow/state.json')['per_task_consumption']['OPTICAL_T002R']['status'],'FAILED')


if __name__=='__main__':unittest.main()
