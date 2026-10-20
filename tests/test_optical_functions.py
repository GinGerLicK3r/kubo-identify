"""Small generic chart/transform and preserved-fixture checks; no task rerun."""
import importlib.util
import json
import os
from pathlib import Path
import unittest
import numpy as np
from qgeom.discovery.coordinate_charts import AffineMonotoneChart
from qgeom.discovery.smooth_coeff import ContinuousCoefficientFunction,ContinuousCoefficientModel,fit_coefficient_function
from qgeom.validation.coverage import CoverageGuard,CoverageError
from qgeom.validation.freeze import freeze_record,require_frozen_record
from qgeom.validation.audits import import_graph,boundary_violations

ROOT=Path(__file__).resolve().parents[1]


class GenericOpticalFunctions(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.out=Path(os.environ['QGEOM_OUTPUT_DIR'])
        cls.chart=AffineMonotoneChart(['x','y'],[[-1,1],[-1,1]],[[1,.2],[0,1]],[0,0],['u','v'],fixed_parameters={'eta':.12})
        a,b=np.meshgrid(np.linspace(-1,1,7),np.linspace(-1,1,7),indexing='ij')
        cls.x={'x':a.ravel(),'y':b.ravel(),'eta':.12}
        a,b=np.meshgrid(np.linspace(-.85,.85,5),np.linspace(-.8,.8,5),indexing='ij')
        cls.v={'x':a.ravel(),'y':b.ravel(),'eta':.12}
        cls.cfg=dict(domains={'x':[-1,1],'y':[-1,1]},warp_scale=1.,coordinate_warp='identity',coordinate_chart=cls.chart.to_dict(),
                     degree=3,counts=[4,4],lambda_s=[0.],tau=1e-6,max_condition=1e5,validation_relative_max=1e-8,validation_q95_max=1e-7,log_noise_floor=1e-12)

    def test_chart_bijection_and_serialization(self):
        u=self.chart.forward(self.v);x=self.chart.inverse(u)
        for name in ('x','y'):np.testing.assert_allclose(x[name],self.v[name],atol=1e-14,rtol=0)
        restored=AffineMonotoneChart.from_dict(json.loads(json.dumps(self.chart.to_dict())))
        for name,value in u.items():np.testing.assert_array_equal(restored.forward(self.v)[name],value)

    def test_raw_bounds_fixed_eta_and_no_second_warp(self):
        with self.assertRaises(CoverageError):self.chart.forward({'x':[1.01],'y':[0]})
        with self.assertRaises(CoverageError):self.chart.forward({'x':[0],'y':[0],'eta':.2})
        with self.assertRaises(CoverageError):self.chart.forward({'x':[float('nan')],'y':[0]})
        p=self.chart.forward({'x':[.3],'y':[.4]})
        np.testing.assert_allclose(p['u'],np.arcsinh([.38]),atol=1e-15)

    def fit_signed(self,sign,validation_multiplier=1.):
        u=self.chart.forward(self.x);v=self.chart.forward(self.v)
        train=sign*3*np.exp(.2*u['u']-.15*u['v']);values=validation_multiplier*sign*3*np.exp(.2*v['u']-.15*v['v'])
        return fit_coefficient_function(self.x,train,('x','y'),['LOG_FIXED_SIGN'],self.cfg,dict(spectral=self.v,coefficients=values)),train,values

    def test_positive_negative_signed_log_and_scale_roundtrip(self):
        for sign in (1,-1):
            fit,train,values=self.fit_signed(sign);self.assertIsNotNone(fit['specification'])
            spec=fit['specification'];self.assertEqual(spec['fixed_sign'],sign)
            self.assertAlmostEqual(spec['geometric_mean_scale'],float(np.exp(np.mean(np.log(np.abs(train))))),places=13)
            f=ContinuousCoefficientFunction(spec);np.testing.assert_allclose(f.predict(self.v),values,rtol=1e-11,atol=1e-12)
            p=self.out/f'signed_{sign}.json';f.save(p)
            np.testing.assert_array_equal(ContinuousCoefficientFunction.load(p).predict(self.v),f.predict(self.v))
            self.assertEqual(f.guard.warp,'identity')
            np.testing.assert_allclose([k[[0,-1]] for k in f.model.knots],self.chart.image_domains(),rtol=0,atol=0)

    def test_sign_changing_rejects_log_but_keeps_identity(self):
        u=self.chart.forward(self.x);v=self.chart.forward(self.v)
        fit=fit_coefficient_function(self.x,u['u'],('x','y'),['IDENTITY','LOG_FIXED_SIGN'],self.cfg,dict(spectral=self.v,coefficients=v['u']))
        self.assertEqual(fit['selected']['transform'],'IDENTITY')
        self.assertEqual(next(r for r in fit['candidates'] if r['transform']=='LOG_FIXED_SIGN')['exclusion_reason'],'training_sign_or_noise_floor')

    def test_inactive_constant_broadcasts_fixed_parameter(self):
        f=ContinuousCoefficientFunction(dict(name='inactive',dependency=[],constant_value=0,transform='IDENTITY'))
        np.testing.assert_array_equal(f.predict({'eta':.12,'x':[.1,.2,.3]}),np.zeros(3))

    def test_validation_does_not_change_training_transform_or_knots(self):
        a,_,_=self.fit_signed(-1);b,_,_=self.fit_signed(-1,1.03)
        sa,sb=a['parameters'][0],b['parameters'][0]
        for key in ('theta','log_scale','geometric_mean_scale','fixed_sign','physical_training_rms','spline','coordinate_chart'):
            self.assertEqual(sa[key],sb[key])

    def test_legacy_models_load_without_migration(self):
        p=ROOT/'workflow/outbox/MITS_DC_T003R3/frozen_continuous_model.json'
        model=ContinuousCoefficientModel.load(p)
        oldpath=ROOT/'workflow/work/OPTICAL_T002/before/src/qgeom/discovery/smooth_coeff.py'
        spec=importlib.util.spec_from_file_location('old_smooth_for_compatibility',oldpath)
        old=importlib.util.module_from_spec(spec);spec.loader.exec_module(old)
        for name,f in model.functions.items():
            x=np.asarray(f.specification['coverage']['training'])[:3]
            coords={n:x[:,i] for i,n in enumerate(f.guard.dependency)}
            np.testing.assert_array_equal(f.predict(coords),old.ContinuousCoefficientFunction(f.specification).predict(coords))
        guard=CoverageGuard(['x'],[[-1,1]],[[-.8],[0],[.8]])
        with self.assertRaises(CoverageError):guard.coordinates({'x':[.9]})

    def test_reserved_access_and_tamper_rejection(self):
        from qgeom.benchmarks.optical_tensor.functional_learning import require_role
        empty=self.out/'negative_access';empty.mkdir(exist_ok=True)
        for role in ('spectral_final','periodic_final'):
            with self.assertRaises(PermissionError): require_role(role,empty)
        p=empty/'test_freeze.json';freeze_record(p,{'identity':1});require_frozen_record(p)
        altered=json.loads(p.read_text());altered['payload']['identity']=2;p.write_text(json.dumps(altered))
        with self.assertRaises(PermissionError):require_frozen_record(p)

    def test_import_boundaries_and_negative_controls(self):
        graph=import_graph(ROOT/'src/qgeom');self.assertEqual(boundary_violations(graph),[])
        bad=dict(graph);bad['qgeom.observables.optical']=['qgeom.bridge'];bad['qgeom.bridge']=['qgeom.discovery.smooth_coeff']
        self.assertTrue(boundary_violations(bad))
        bad=dict(graph);bad['qgeom.observables.optical']=['qgeom.geometry.projectors'];self.assertTrue(boundary_violations(bad))
        (self.out/'import_audit.json').write_text(json.dumps(dict(graph=graph,violations=[],negative_controls_passed=True),indent=2),encoding='utf-8')

    def test_old_smokes_and_t001_raw_fixture(self):
        from qgeom.benchmarks.q1_two_band.run import smoke as q1
        from qgeom.benchmarks.mitscherling_dc.run import smoke as dc
        from qgeom.benchmarks.xiang_2024_ff import observable as xiang
        from qgeom.observables.optical import optical_tensor
        gold=json.loads((ROOT/'tests/fixtures/framework_golden.json').read_text())
        expected=np.asarray(gold['q1_label_real']).ravel()+1j*np.asarray(gold['q1_label_imag']).ravel()
        np.testing.assert_array_equal(q1().raw_labels,expected)
        self.assertTrue(dc()[1].accepted)
        with np.load(ROOT/'workflow/outbox/XIANG_FF_T001/control_complex_responses.npz') as data:
            raw=xiang.bare_band_data(data['H'],data['J'])
            np.testing.assert_allclose(xiang.orbital_liouville_response(raw,.37)['chi'],data['chi_L2_0_1'],rtol=1e-11,atol=1e-12)
        with np.load(ROOT/'workflow/outbox/OPTICAL_T001/raw_control.npz') as data:
            actual=optical_tensor(data['H'],data['J'],.8,.12,[1,0])
            np.testing.assert_array_equal(actual['sigma'],data['sigma'])
            np.testing.assert_array_equal(actual['ordered_terms'],data['ordered_terms'])


if __name__=='__main__':unittest.main()
