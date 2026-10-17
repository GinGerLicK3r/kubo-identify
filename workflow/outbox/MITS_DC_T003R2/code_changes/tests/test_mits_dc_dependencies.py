"""Bounded T003R2 tests; scientific execution requires the accounted runner."""
import ast
import copy
import inspect
import os
from pathlib import Path
import unittest
import numpy as np
from qgeom import spectral_dependencies as dep
from qgeom import coefficient_table,tomography
from qgeom import mits_dc_dependencies_run as run


class DependencyTask(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.stage=os.environ['QGEOM_STAGE']; cls.output=Path(os.environ['QGEOM_OUTPUT_DIR'])
        cls.experiment=run.Experiment(cls.output,cls.stage); cls.m=cls.experiment.run(); cls.fixture_result=None

    def preflight_only(self):
        if self.stage!='preflight': self.skipTest('Synthetic tests already executed in preflight')

    @classmethod
    def fixture(cls):
        if cls.fixture_result is None:
            cfg=copy.deepcopy(cls.experiment.cfg)
            cfg.update(spectral_names=['x','y'],coefficient_names=['first','second','interaction','constant'],
                class_names=['CONST','FIRST','SECOND','FULL_2D'],domains=dict(x=[-1,1],y=[-1,1]))
            cfg['basis']=dict(degree=3,univariate_n_basis=6,full_2d_n_basis=[6,6])
            x,y=np.meshgrid(np.linspace(-1,1,15),np.linspace(-1,1,16),indexing='ij')
            spectral=dict(x=x.ravel(),y=y.ravel())
            rng=np.random.default_rng(20261019); validation=dict(x=rng.uniform(-.96,.96,73),y=rng.uniform(-.96,.96,73))
            def values(s):
                u=np.arcsinh(s['x']/.18); v=np.arcsinh(s['y']/.18)
                return np.column_stack((.4+.2*u+.07*u*u,-.3+.15*v*v-.2*v,.3+.8*u*v,np.full(len(u),1.7)))
            result=dep.select_spectral_dependencies(spectral,values(spectral),dict(spectral=validation,coefficients=values(validation)),
                [(),('x',),('y',),('x','y')],cfg)
            cls.fixture_result=(result,validation,values(validation))
            run.write(cls.output/'synthetic_dependency_results.json',dict(selection=result['selection'],candidates=result['candidates']))
        return cls.fixture_result

    def test_01_stage_acceptance(self):
        self.assertIn(self.stage,self.m['completed_stages'],self.m.get('traceback'))
        self.assertFalse(self.m['required_failures']); self.assertNotIn('stop_reason',self.m)

    def test_02_first_coordinate_selected(self):
        self.preflight_only(); result,_,_=self.fixture()
        self.assertEqual(result['model'].components['first']['dependency'],['x'])

    def test_03_second_coordinate_selected(self):
        self.preflight_only(); result,_,_=self.fixture()
        self.assertEqual(result['model'].components['second']['dependency'],['y'])

    def test_04_interaction_requires_full(self):
        self.preflight_only(); result,_,_=self.fixture()
        self.assertEqual(result['model'].components['interaction']['dependency'],['x','y'])
        self.assertTrue(all(not r['acceptable'] for r in result['class_best'] if r['coefficient']=='interaction' and r['raw_coordinate_count']<2))

    def test_05_constant_selected(self):
        self.preflight_only(); result,_,_=self.fixture()
        self.assertEqual(result['model'].components['constant']['dependency'],[])
        self.assertIsNone(result['model'].components['constant']['lambda_s'])

    def test_06_irrelevant_coordinate_invariance(self):
        self.preflight_only(); result,validation,_=self.fixture(); model=result['model']
        pred=model.coefficient('first',**validation)
        np.testing.assert_array_equal(pred,model.coefficient('first',x=validation['x'],y=np.full(73,1e8)))
        np.testing.assert_array_equal(pred,model.coefficient('first',x=validation['x']))
        with self.assertRaises(ValueError): model.coefficient('first',y=validation['y'])
        with self.assertRaises(ValueError): model.coefficient('first',x=np.array([2.]))
        with self.assertRaises(ValueError): model.coefficient('first',**validation,derived=validation['x'])

    def test_07_freeze_serialization_roundtrip(self):
        self.preflight_only(); result,validation,values=self.fixture(); model=result['model']
        path=self.output/'synthetic_frozen_model.json'; model.save(path)
        other=dep.DependencyCoefficientModel.load(path)
        self.assertEqual(model.to_dict(),other.to_dict())
        np.testing.assert_array_equal(model.predict(validation),other.predict(validation))
        np.testing.assert_allclose(model.predict(validation),values,atol=1e-10,rtol=1e-10)

    def test_08_stability_gate(self):
        self.preflight_only()
        record=dict(relative_l2=1e-12,absolute_rms=1e-12,kkt_normalized=1e-15,retained_condition=10001,raw_coordinate_count=1)
        self.assertFalse(dep.eligible(record))
        record['retained_condition']=10000; self.assertTrue(dep.eligible(record))
        record['retained_condition']=float('inf'); self.assertFalse(dep.eligible(record))
        record.update(retained_condition=1,kkt_normalized=1,raw_coordinate_count=0)
        self.assertTrue(dep.eligible(record),'Finite CONST is always numerically eligible')

    def test_09_reserved_data_gates(self):
        self.preflight_only()
        for name in ('DEPENDENCY_SELECTION_FREEZE.json','COEFFICIENT_FUNCTION_FREEZE.json'):
            with self.assertRaises(PermissionError): run.require_freeze(self.output/name)
            self.assertFalse((run.WORK/name).exists())
        self.assertEqual(self.m['raw_spectral_final_labels'],0); self.assertEqual(self.m['raw_global_blocks'],0)

    def test_10_t003r_tomography_integrity(self):
        self.preflight_only(); e=self.experiment; previous=run.read(e.parent('scientific_state.json'))
        for key in ('tomography_train_validation.npz','tomography_points.csv','SPECTRAL_SPLIT_FREEZE.json'):
            self.assertEqual(run.sha(e.parent(key)),e.plan['reused_files'][key]['sha256'])
        records=previous['tomography_checks']; self.assertEqual(len(records),178)
        self.assertTrue(all(r['rank']==3 and r['subset_ranks']==[3,3] and r['condition']<=30 and
            r['reconstruction_relative_l2']<=1e-10 and r['subset_relative_discrepancy']<=1e-8 for r in records))
        with np.load(e.parent('tomography_train_validation.npz'),allow_pickle=False) as data:
            residual=np.einsum('pjc,pc->pj',data['structures'],data['coefficients'])-data['labels'].real
            relative=np.linalg.norm(residual,axis=1)/np.linalg.norm(data['labels'],axis=1)
            self.assertLessEqual(relative.max(),1e-10)
            self.assertEqual(data['labels'].size,1424)
        sources=run.read(e.parent('source_manifest.json'))
        for name in ('tomography','coefficient_table','geometry','kubo','mits_dc_tomography_run'):
            rel='src/qgeom/'+name+'.py'; self.assertEqual(run.sha(run.ROOT/rel),sources[rel])
        accounting=run.read(e.parent('resource_accounting.json'))
        self.assertEqual(next(t['passed'] for t in accounting['tests'] if t['attempt']=='preflight-01'),8)
        self.assertEqual(self.m['raw_train_validation_labels'],0)

    def test_11_information_boundary(self):
        self.preflight_only()
        for module in (dep,coefficient_table,tomography):
            text=inspect.getsource(module); tree=ast.parse(text)
            imports=[n.module for n in ast.walk(tree) if isinstance(n,ast.ImportFrom)]
            self.assertFalse(set(imports)&{'kubo','spectral','geometry','dc_features','mits_dc_model'})
            for name in ('Ipp','Imm','Ipm','primitive_integrals','fermi','lorentz','inverse_gap','xi_plus-xi_minus'):
                self.assertNotIn(name,text)
        self.assertNotIn('spectral_final',inspect.getsource(dep.select_spectral_dependencies))
        self.assertEqual(self.experiment.cfg['candidate_dependencies'],[[],['xi_plus'],['xi_minus'],['xi_plus','xi_minus']])

    def test_12_diagnostics_and_stage_evidence(self):
        if self.stage=='preflight':
            data=dict(x=np.array([0.,0.,1.,1.]),y=np.array([0.,1.,0.,1.]))
            rows=dep.invariance_diagnostics(data,np.column_stack((data['x'],data['y'])),['a','b'])
            self.assertEqual(rows[0]['max_within_group_range'],0)
            self.assertEqual(rows[1]['max_within_group_range'],1)
            self.assertEqual(rows[0]['repeated_groups'],2)
            self.assertFalse(rows[0]['selection_input'])
        if self.m['dependency_candidates']:
            self.assertEqual(len(self.m['dependency_candidates']),66)
            self.assertEqual(sum(r['reused'] for r in self.m['dependency_candidates']),21)
            self.assertTrue(all(not r['eligible'] for r in self.m['dependency_candidates'] if r['retained_condition']>1e4))
            for row in self.m['dependency_selection']:
                self.assertTrue(row['selected']); self.assertTrue(row['eligible'])
                self.assertLess(row['relative_l2'],.01)
        self.assertEqual(self.m['raw_train_validation_labels'],0)
        if self.m['raw_spectral_final_labels']:
            run.require_freeze(run.WORK/'DEPENDENCY_SELECTION_FREEZE.json')
            self.assertEqual(self.m['raw_spectral_final_labels'],152)
        if self.m['raw_global_blocks']: run.require_freeze(run.WORK/'COEFFICIENT_FUNCTION_FREEZE.json')

if __name__=='__main__': unittest.main()
