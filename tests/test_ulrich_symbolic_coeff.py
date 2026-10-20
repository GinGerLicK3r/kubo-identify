"""Small synthetic algebra/access tests plus one saved optical regression fixture."""
import ast
import json
from pathlib import Path
import unittest
from unittest.mock import patch
import numpy as np
from qgeom.discovery.rational_reconstruction import fit_rational,predict_rational,degree_schedule
from qgeom.discovery.expression_trees import Expression as E,combine
from qgeom.discovery.symbolic import TieredRationalSearch,SymbolicCandidate,SymbolicExpressionSearch
from qgeom.validation.symbolic_validation import numerical_zero_proposal,normalized_contribution,raw_domain_mesh,pole_screen
from qgeom.benchmarks.ulrich_nlhe.symbolic_coeff_run import ExposedTableLoader,ROOT


class SymbolicCoefficientTests(unittest.TestCase):
    def setUp(self):
        rng=np.random.default_rng(70031)
        self.x={n:rng.uniform(-1,1,80) for n in ('x','y')}
        self.dev={n:rng.uniform(-1,1,25) for n in ('x','y')}
        self.domain={'bounds':{'x':[-1,1],'y':[-1,1]}}
        self.engine=TieredRationalSearch(schedule=[(2,2)],domain_conditions=self.domain,
            domain_probes=raw_domain_mesh(self.domain['bounds'],9))

    def test_01_generic_rational_and_sign_changing_numerator(self):
        f=lambda x:(.31+.7*x['x']-.6*x['y']+.2*x['x']*x['y'])/(2+.2*x['x']**2+.3*x['y'])
        y=f(self.x);self.assertLess(y.min(),0);self.assertGreater(y.max(),0)
        row=self.engine.fit_pair(self.x,y,self.dev,f(self.dev),2,2)
        self.assertTrue(row['eligible']);self.assertEqual(len(row['model']['solver']),3)
        result=self.engine.finalize(row,self.x,y,self.dev,f(self.dev))
        self.assertTrue(result['eligible'])
        candidate=SymbolicCandidate.from_spec(json.loads(json.dumps(result['candidate'])))
        np.testing.assert_allclose(candidate.predict(self.dev),f(self.dev),rtol=1e-8,atol=1e-10)

    def test_02_noisy_zero_and_development_gate(self):
        values=np.array([2e-13,-1e-13,3e-13]);d=np.ones(3);b=np.ones(3)
        row=numerical_zero_proposal(values,np.ones(3)*1e-13,d,b)
        self.assertTrue(row['eligible']);self.assertEqual(row['rho'],3e-13)
        self.assertFalse(numerical_zero_proposal(np.ones(3)*1e-7,np.ones(3)*1e-7,d,b)['eligible'])
        self.assertFalse(numerical_zero_proposal(np.ones(3)*2e-10,np.zeros(3),d,b)['eligible'])
        self.assertGreater(normalized_contribution(np.ones(3)*2e-9,d,b),1e-9)

    def test_03_train_only_conditioning(self):
        y=.5+self.x['x']+.2*self.x['y']
        model=fit_rational(self.x,y,1,0)
        expected=[(v.max()+v.min())/2 for v in self.x.values()]
        np.testing.assert_array_equal(model['center'],expected)
        self.assertAlmostEqual(model['train_rms'],float(np.sqrt(np.mean(y*y))))
        before=json.dumps(model,sort_keys=True)
        predict_rational(model,{n:np.ones(2)*1e5 for n in self.x})
        self.assertEqual(before,json.dumps(model,sort_keys=True))

    def test_04_nonrectangular_domain_and_pole_screen(self):
        domain={'bounds':{'x':[-2,2],'y':[-2,2]},'linear_constraints':[
            {'coefficients':{'x':-1,'y':1},'lower':.5,'upper':2.}]}
        valid={'x':np.array([-1.,0.,.5]),'y':np.array([0.,1.,1.5])}
        expression=combine('/',E.constant(1),combine('-',E.variable('y'),E.variable('x')))
        candidate=SymbolicCandidate(expression,('x','y'),domain)
        np.testing.assert_array_equal(candidate.predict(valid),np.ones(3))
        with self.assertRaises(ValueError):candidate.predict({'x':np.array([0.]),'y':np.array([0.])})
        self.assertTrue(pole_screen(valid['y']-valid['x'],np.abs(valid['x'])+np.abs(valid['y']))['passed'])
        rectangle=raw_domain_mesh(domain['bounds'],5)
        self.assertFalse(pole_screen(rectangle['y']-rectangle['x'],np.ones(25))['passed'])

    def test_05_reserved_access_rejected_before_io(self):
        loader=ExposedTableLoader()
        with patch('numpy.load',side_effect=AssertionError('Forbidden IO')) as mocked:
            for i in range(128,160):
                with self.assertRaises(PermissionError):loader.coefficients(i)
                with self.assertRaises(PermissionError):loader.raw(i,'calibration')
            self.assertEqual(mocked.call_count,0)

    def test_06_serialization_and_legacy_default_search(self):
        engine=SymbolicExpressionSearch(rational_degree_budget=[(1,0)],domain_bounds=self.domain['bounds'])
        selected=engine.fit(raw_coordinates=self.x,coefficient_values=2+self.x['x'],
            development_coordinates=self.dev,development_values=2+self.dev['x'],method='rational')
        self.assertIsNotNone(selected)
        restored=SymbolicCandidate.from_spec(json.loads(json.dumps(selected.to_spec())))
        np.testing.assert_array_equal(selected.predict(self.dev),restored.predict(self.dev))

    def test_07_saved_optical_expression_behavior(self):
        root=ROOT/'workflow/outbox/OPTICAL_SYMBOLIC_T001'
        cfg=json.loads((ROOT/'configs/OPTICAL_SYMBOLIC_T001.json').read_text())
        with np.load(root/'spectral_final_arrays.npz',allow_pickle=False) as data:
            x={n:data[n] for n in ('Delta','omega')}
            for i,name in enumerate(('C_L','C_H')):
                candidate=SymbolicCandidate.from_spec(json.loads((root/f'candidate_{name.replace("_", "")}.json').read_text()))
                np.testing.assert_array_equal(candidate.predict(x),data[f'coefficients_predicted_{i}'][:,cfg['coefficients'][name]['column']])

    def test_08_tier_selection_schedule_and_import_boundaries(self):
        cfg=json.loads((ROOT/'configs/ULRICH_NLHE_T007.json').read_text())
        schedule=degree_schedule(2,8,8,12,64)
        self.assertEqual([list(p) for p in schedule],cfg['search']['degree_pairs'])
        self.assertEqual(len(schedule),71)
        rows=[dict(id='a',total_degree=2,eligible=True,parameter_count=5,condition=2.,development_metrics={'relative_l2':1e-9}),
              dict(id='b',total_degree=2,eligible=True,parameter_count=7,condition=1.,development_metrics={'relative_l2':1e-12})]
        self.assertEqual(TieredRationalSearch.select_tier(rows)['id'],'a')
        source=ast.parse((ROOT/'src/qgeom/benchmarks/ulrich_nlhe/symbolic_coeff_run.py').read_text())
        modules=[n.module or '' for n in ast.walk(source) if isinstance(n,ast.ImportFrom)]
        self.assertFalse(any(m.startswith(('qgeom.observables','qgeom.geometry')) or 'spectral_table_run' in m for m in modules))
        self.assertFalse(any('lstsq' in ast.unparse(n.func) for n in ast.walk(source) if isinstance(n,ast.Call)))

    def test_09_rejected_numeric_model_never_attempts_recognition(self):
        # Synthetic serialization fixture; no solve and no benchmark data.
        model=dict(variable_names=['x','y'],center=[0.,0.],scale=[1.,1.],train_rms=1.,
            numerator_powers=[[0,0]],denominator_powers=[[0,0]],numerator=[2.],denominator=[1.],
            condition=1.,fit_parameter_count=1,p=0,q=0)
        row=dict(id='rejected_constant',eligible=False,model=model)
        result=self.engine.finalize(row,self.x,np.ones(80),self.dev,np.ones(25))
        self.assertFalse(result['eligible'])
        self.assertFalse(result['recognition']['performed'])
        self.assertIsNone(result['recognized_expression'])
        self.assertEqual(result['recognition']['constants'],[])


if __name__=='__main__':unittest.main(verbosity=2)
