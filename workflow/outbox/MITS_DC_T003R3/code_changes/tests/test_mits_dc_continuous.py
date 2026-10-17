"""Accounted T003R3 generic tests and fixed scientific-stage checks."""
import ast
import csv
import inspect
import os
from pathlib import Path
import unittest
import numpy as np
from qgeom import continuous_coefficients as functions
from qgeom import continuous_sampling as sampling
from qgeom import coefficient_table,tomography
from qgeom import mits_dc_continuous_run as run


class ContinuousTask(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.stage=os.environ['QGEOM_STAGE']; cls.output=Path(os.environ['QGEOM_OUTPUT_DIR'])
        cls.experiment=run.Experiment(cls.output,cls.stage); cls.m=cls.experiment.run(); cls.fixture_result=None
    def preflight_only(self):
        if self.stage!='preflight': self.skipTest('Generic tests already executed in preflight')
    @classmethod
    def fixture(cls):
        if cls.fixture_result is None:
            nodes=sampling.interlaced_line([-1.,1.],49,.18)
            def target(x):
                u=np.arcsinh(x/.18)
                return np.exp(3*u+.2*u*u)
            config=dict(domains=dict(x=[-1,1]),warp_scale=.18,degree=3,counts=[12],
                lambda_s=[0,1e-10,1e-9,1e-8,1e-7,1e-6,1e-5,1e-4],tau=1e-6,max_condition=1e5,
                validation_relative_max=.005,validation_q95_max=.02)
            result=functions.fit_coefficient_function(dict(x=nodes['train']),target(nodes['train']),('x',),
                ['IDENTITY','LOG_POSITIVE'],config,dict(spectral=dict(x=nodes['validation']),coefficients=target(nodes['validation'])),name='generic_positive')
            cls.fixture_result=result,nodes,target,config
            run.write(cls.output/'synthetic_positive_results.json',dict(candidates=result['candidates'],selected=result['selected']))
        return cls.fixture_result

    def test_01_stage_acceptance(self):
        self.assertIn(self.stage,self.m['completed_stages'],self.m.get('traceback'))
        self.assertFalse(self.m['required_failures']); self.assertNotIn('stop_reason',self.m)

    def test_02_positive_dynamic_range(self):
        self.preflight_only(); result,nodes,target,_=self.fixture()
        self.assertGreater(target(nodes['train']).max()/target(nodes['train']).min(),1e6)
        self.assertEqual(result['selected']['transform'],'LOG_POSITIVE')
        self.assertEqual(result['selected']['sign_violations'],0)
        self.assertLess(result['selected']['pointwise_q95'],1e-9)

    def test_03_sign_changing_rejects_log(self):
        self.preflight_only(); _,nodes,_,config=self.fixture()
        result=functions.fit_coefficient_function(dict(x=nodes['train']),nodes['train'],('x',),['IDENTITY','LOG_POSITIVE'],config,
            dict(spectral=dict(x=nodes['validation']),coefficients=nodes['validation']),name='signed')
        log=[r for r in result['candidates'] if r['transform']=='LOG_POSITIVE']
        self.assertEqual(len(log),1); self.assertFalse(log[0]['eligible'])
        self.assertEqual(log[0]['exclusion_reason'],'nonpositive_training_coefficient')
        run.write(self.output/'synthetic_sign_results.json',dict(candidates=result['candidates'],selected=result['selected']))

    def test_04_tail_interpolation_and_roundtrip(self):
        self.preflight_only(); result,nodes,target,_=self.fixture()
        model=functions.ContinuousCoefficientModel(['x'],['generic_positive'],dict(generic_positive=result['specification']))
        pred=model.coefficient('generic_positive',x=nodes['spectral_final'])
        metrics=functions.continuous_metrics(pred,target(nodes['spectral_final']),result['specification']['physical_training_rms'])
        self.assertLess(metrics['pointwise_q95'],1e-9); self.assertTrue(np.all(pred>0))
        model.save(self.output/'synthetic_model.json'); restored=functions.ContinuousCoefficientModel.load(self.output/'synthetic_model.json')
        np.testing.assert_array_equal(pred,restored.coefficient('generic_positive',x=nodes['spectral_final']))
        run.write(self.output/'synthetic_tail_metrics.json',metrics)

    def test_05_univariate_actual_coverage(self):
        self.preflight_only()
        guard=functions.CoverageGuard(['x'],[[-1,1]],np.array([[-.8],[0.],[.8]]))
        with self.assertRaises(functions.CoverageError): guard.coordinates(dict(x=np.array([.9])))
        with self.assertRaises(functions.CoverageError): guard.coordinates(dict(x=np.array([-1.1])))
        self.assertEqual(guard.nearest(dict(x=np.array([0.])))['maximum'],0)

    def test_06_surface_domain_and_gap_guards(self):
        self.preflight_only(); e=self.experiment
        guard=e.guard('C_g',e.manifest()['points'])
        with self.assertRaises(functions.CoverageError): guard.coordinates(dict(xi_plus=[0.],xi_minus=[0.]))
        with self.assertRaises(functions.CoverageError): guard.coordinates(dict(xi_plus=[9.],xi_minus=[-3.]))
        guard.coordinates(dict(xi_plus=[3.],xi_minus=[-3.]))
        np.testing.assert_array_equal(guard.minimum,[-1.5,-8.2]); np.testing.assert_array_equal(guard.maximum,[8.,1.])

    def test_07_manifest_frozen_and_disjoint(self):
        manifest=self.experiment.manifest(); points=manifest['points']
        self.assertEqual(len(points),826)
        self.assertEqual(len({(p['xi_plus'],p['xi_minus']) for p in points}),826)
        self.assertEqual(manifest['counts']['C_plus'],dict(train=49,validation=48,spectral_final=48))
        self.assertEqual(manifest['counts']['C_minus'],dict(train=49,validation=48,spectral_final=48))
        self.assertEqual(manifest['counts']['C_g'],dict(train=344,validation=96,spectral_final=96))
        self.assertEqual(sum(p['kind']=='boundary_anchor' for p in points),24)
        self.assertTrue(all(p['xi_plus']-p['xi_minus']>1 for p in points))
        events=[r['event'] for r in self.m['events']]
        if 'LOCAL_TOMOGRAPHY_START' in events:
            self.assertLess(events.index('ALL_CONTINUOUS_POINTS_FROZEN'),events.index('LOCAL_TOMOGRAPHY_START'))
        for name in ('C_plus','C_minus'):
            dep=self.experiment.cfg['dependencies'][name][0]
            train=[p[dep] for p in points if p['coefficient']==name and p['split']=='train']
            self.assertEqual([min(train),max(train)],self.experiment.cfg['domains'][dep])

    def test_08_final_global_gate(self):
        self.preflight_only()
        with self.assertRaises(PermissionError): run.require_freeze(self.output/'CONTINUOUS_COEFFICIENT_FREEZE.json')
        self.assertFalse((run.WORK/'CONTINUOUS_SELECTION_FREEZE.json').exists())
        self.assertFalse((run.WORK/'CONTINUOUS_COEFFICIENT_FREEZE.json').exists())
        self.assertEqual(self.m['new_global_blocks'],0)
        self.assertEqual(len(self.m['spectrum_only_checks']),30)
        code=inspect.getsource(run.spectrum_only)
        self.assertNotIn('band_geometry',code); self.assertNotIn("['vx']",code); self.assertNotIn('symmetric_dc_integrand',code)

    def test_09_no_source_spectral_weights(self):
        self.preflight_only()
        for module in (functions,coefficient_table,tomography):
            source=inspect.getsource(module); tree=ast.parse(source)
            imports=[n.module for n in ast.walk(tree) if isinstance(n,ast.ImportFrom)]
            self.assertFalse(set(imports)&{'kubo','spectral','geometry','dc_features','mits_dc_model'})
            for forbidden in ('Ipp','Imm','Ipm','primitive_integrals','fermi','lorentz','inverse_gap','xi_plus'):
                self.assertNotIn(forbidden,source)

    def test_10_existing_tomography_integrity(self):
        self.preflight_only(); e=self.experiment
        with e.parent('reused_evidence/tomography_checks.csv').open(newline='') as f: records=list(csv.DictReader(f))
        self.assertEqual(len(records),178)
        self.assertTrue(all(int(r['rank'])==3 and float(r['condition'])<=30 and float(r['reconstruction_relative_l2'])<=1e-10 and float(r['subset_relative_discrepancy'])<=1e-8 for r in records))
        for name in ('reused_evidence/tomography_train_validation.npz','tomography_spectral_final.npz'):
            with np.load(e.parent(name),allow_pickle=False) as data:
                residual=np.einsum('pjc,pc->pj',data['structures'],data['coefficients'])-data['labels'].real
                self.assertLessEqual(np.max(np.linalg.norm(residual,axis=1)/np.linalg.norm(data['labels'],axis=1)),1e-10)
        previous=run.read(e.parent('DEPENDENCY_SELECTION_FREEZE.json'))
        self.assertEqual({n:c['dependency'] for n,c in previous['model']['components'].items()},e.cfg['dependencies'])
        events=[r for r in run.read(e.parent('scientific_state.json'))['events']]
        names=[r['event'] for r in events]
        self.assertLess(names.index('DEPENDENCY_SELECTION_FROZEN'),names.index('FINAL_TEST_EXPOSURE_START'))

    def test_11_saved_stage_evidence(self):
        ids=[r['point_id'] for r in self.m['tomography_checks']]
        self.assertEqual(len(ids),len(set(ids)))
        self.assertEqual(self.m['new_local_labels']+8*self.m['reused_tomography_points'],8*len(ids))
        if self.stage in ('preflight','tomography','fit'):
            self.assertFalse(any(r['split']=='spectral_final' for r in self.m['tomography_checks']))
            self.assertEqual(self.m['new_global_blocks'],0)
        if self.m['new_global_blocks']: run.require_freeze(run.WORK/'CONTINUOUS_COEFFICIENT_FREEZE.json')

if __name__=='__main__': unittest.main()
