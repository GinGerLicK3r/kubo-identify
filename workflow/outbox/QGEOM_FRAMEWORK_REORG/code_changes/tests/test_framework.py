"""Bounded numerical/API checks; historical experiment executors are not run."""
import importlib.util
import csv
import json
import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
import numpy as np
from framework_fixture import snapshot
from qgeom.core.model import MatrixJetModel,ModelMetadata,PointState
from qgeom.core.bands import diagonalize_state
from qgeom.geometry import spectral_projector_derivative,quantum_metric_from_projector_derivatives,quantum_metric_from_interband_matrix_elements
from qgeom.discovery.tomography import TomographyResult,tomograph_coefficients
from qgeom.discovery.dependency import DependencyResult,select_dependencies
from qgeom.discovery.smooth_coeff import ContinuousCoefficientFunction,fit_coefficient_function
from qgeom.validation.coverage import CoverageGuard,CoverageError
from qgeom.validation.metrics import continuous_metrics
from qgeom.validation.audits import import_graph,boundary_violations
from qgeom.validation.freeze import VerificationFreeze
from qgeom.results.formula import FormulaResult
from qgeom.benchmarks.q1_two_band.run import smoke as q1_smoke
from qgeom.benchmarks.mitscherling_dc.run import smoke as dc_smoke
from qgeom import kubo
from qgeom.core.quadrature import EnergyQuadrature
from test_evidence import FrozenEvidence

ROOT=Path(__file__).resolve().parents[1]


class Framework(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        spec=importlib.util.spec_from_file_location('synthetic_example',ROOT/'examples/synthetic_function_discovery.py')
        module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
        cls.synthetic=module.run()
        cls.q1=q1_smoke();cls.dc=dc_smoke()

    def test_01_golden_behavior_preserved(self):
        expected=json.loads((ROOT/'tests/fixtures/framework_golden.json').read_text())
        actual=snapshot()
        for name,values in expected.items(): np.testing.assert_array_equal(actual[name],values,err_msg=name)

    def test_02_multiband_reconstruction_hermiticity_metric_and_gauge(self):
        rng=np.random.default_rng(123)
        a=rng.normal(size=(3,3))+1j*rng.normal(size=(3,3));h=a+a.conj().T
        a=rng.normal(size=(3,3))+1j*rng.normal(size=(3,3));v=a+a.conj().T
        model=MatrixJetModel(h[None],(v[None],),ModelMetadata(1,((0,1),),band_count=3))
        state=PointState(np.zeros((1,1)),{},'s','train')
        bands=diagonalize_state(model,state,{})
        np.testing.assert_allclose(np.einsum('...n,...nij->...ij',bands.energies,bands.projectors),h[None],atol=1e-12)
        np.testing.assert_allclose(bands.projectors.sum(axis=-3),np.eye(3)[None],atol=1e-12)
        dp=spectral_projector_derivative(bands.energies,bands.vectors,v,0)
        metric=quantum_metric_from_projector_derivatives(dp,dp)
        independent=quantum_metric_from_interband_matrix_elements(bands.energies,bands.vectors,v,v,0)
        np.testing.assert_allclose(metric,independent,rtol=1e-12,atol=1e-12)
        phased=bands.vectors*np.exp(1j*rng.normal(size=3))
        np.testing.assert_allclose(dp,spectral_projector_derivative(bands.energies,phased,v,0),atol=1e-12)
        model.matrices[0,0,1]+=1j
        with self.assertRaisesRegex(ValueError,'Hermitian'): diagonalize_state(model,state,{})

    def test_03_raw_matrix_labels_do_not_diagonalize(self):
        h=np.array([[[.2,.1-.3j],[.1+.3j,-.7]]]);v=np.array([[[.1,.2],[.2,-.4]]])
        nodes,weights=EnergyQuadrature(64).nodes_weights()
        with patch.object(np.linalg,'eigh',side_effect=AssertionError('raw path diagonalized')),patch.object(np.linalg,'eigvalsh',side_effect=AssertionError('raw path diagonalized')):
            y,qa=kubo.symmetric_dc_integrand(h,v,nodes,weights,.15,0.,.18)
        self.assertTrue(np.isfinite(y).all());self.assertGreaterEqual(y.real.min(),-1e-11)
        self.assertLess(qa['inverse_residual_max'],1e-10)

    def test_04_q1_and_mits_end_to_end(self):
        self.assertEqual(self.q1.structure_matrix.shape,(64,4));self.assertEqual(self.q1.raw_labels.shape,(64,))
        self.assertEqual(set(self.q1.spectral_coordinates),{'Delta','Sx','Sy'})
        data,result=self.dc
        self.assertTrue(result.accepted);self.assertEqual(result.coefficients.shape,(2,3))
        for check in result.checks:
            self.assertLessEqual(check['reconstruction_relative_l2'],1e-10)
            self.assertLessEqual(check['subset_relative_discrepancy'],1e-8)
        np.testing.assert_array_equal(self.q1.raw_labels.real,np.asarray(json.loads((ROOT/'tests/fixtures/framework_golden.json').read_text())['q1_label_real']).ravel())

    def test_05_dependency_selection_and_smooth_prediction(self):
        tomography,dependencies,result,coords,measured=self.synthetic
        self.assertTrue(tomography.accepted);self.assertEqual(dependencies.dependencies,{'amplitude':['x']})
        np.testing.assert_allclose(result.predict(coords,np.ones((len(coords['x']),1))),measured['amplitude'],rtol=1e-10)
        self.assertEqual(result.status,'functional_learned')
        self.assertFalse(dependencies.provenance['final_targets_used'])

    def test_06_all_result_roundtrips(self):
        tomography,dependencies,result,coords,_=self.synthetic
        temporary_root=ROOT/'tmp';temporary_root.mkdir(exist_ok=True)
        self.assertTrue(temporary_root.resolve().is_relative_to(ROOT.resolve()))
        with tempfile.TemporaryDirectory(dir=temporary_root) as tmp:
            p=Path(tmp)/'result.json'
            tomography.save(p);restored=TomographyResult.load(p)
            np.testing.assert_array_equal(restored.coefficients,tomography.coefficients)
            dependencies.save(p);restored=DependencyResult.load(p)
            np.testing.assert_array_equal(restored.model.predict(coords),dependencies.model.predict(coords))
            function=result.coefficient_functions.functions['amplitude'];function.save(p)
            np.testing.assert_array_equal(ContinuousCoefficientFunction.load(p).predict(coords),function.predict(coords))
            result.save(p);restored=FormulaResult.load(p)
            np.testing.assert_array_equal(restored.predict(coords,np.ones((len(coords['x']),1))),result.predict(coords,np.ones((len(coords['x']),1))))
            self.assertEqual(restored.provenance['tomography_hash'],result.provenance['tomography_hash'])

    def test_07_import_boundaries(self):
        graph=import_graph(ROOT/'src/qgeom')
        self.assertEqual(boundary_violations(graph),[])
        # Ensure the audit detects a transitive violation, rather than just known strings.
        bad=dict(graph);bad['qgeom.observables.injected']=['qgeom.helper'];bad['qgeom.helper']=['qgeom.geometry.projectors']
        self.assertTrue(boundary_violations(bad))
        output=os.environ.get('QGEOM_REORG_OUTPUT')
        if output: (Path(output)/'imports_after.json').write_text(json.dumps(graph,indent=2))

    def test_08_t003r3_positive_and_signed_synthetic(self):
        from qgeom.validation.sampling import interlaced_line
        nodes=interlaced_line([-1.,1.],49,.18)
        def target(x):
            u=np.arcsinh(x/.18);return np.exp(3*u+.2*u*u)
        cfg=dict(domains=dict(x=[-1,1]),warp_scale=.18,degree=3,counts=[12],
            lambda_s=[0,1e-10,1e-9,1e-8,1e-7,1e-6,1e-5,1e-4],tau=1e-6,max_condition=1e5,
            validation_relative_max=.005,validation_q95_max=.02)
        result=fit_coefficient_function(dict(x=nodes['train']),target(nodes['train']),('x',),['IDENTITY','LOG_POSITIVE'],cfg,
            dict(spectral=dict(x=nodes['validation']),coefficients=target(nodes['validation'])),name='generic_positive')
        self.assertGreater(target(nodes['train']).max()/target(nodes['train']).min(),1e6)
        self.assertEqual(result['selected']['transform'],'LOG_POSITIVE');self.assertLess(result['selected']['pointwise_q95'],1e-9)
        function=ContinuousCoefficientFunction(result['specification'])
        metrics=continuous_metrics(function.predict(dict(x=nodes['spectral_final'])),target(nodes['spectral_final']),result['specification']['physical_training_rms'])
        self.assertLess(metrics['pointwise_q95'],1e-9)
        signed=fit_coefficient_function(dict(x=nodes['train']),nodes['train'],('x',),['IDENTITY','LOG_POSITIVE'],cfg,
            dict(spectral=dict(x=nodes['validation']),coefficients=nodes['validation']),name='signed')
        logs=[r for r in signed['candidates'] if r['transform']=='LOG_POSITIVE']
        self.assertEqual(logs[0]['exclusion_reason'],'nonpositive_training_coefficient')

    def test_09_coverage_and_failures_not_hidden(self):
        guard=CoverageGuard(['x'],[[-1,1]],np.array([[-.8],[0.],[.8]]))
        with self.assertRaises(CoverageError): guard.coordinates(dict(x=[.9]))
        self.assertEqual(guard.nearest(dict(x=[0.]))['maximum'],0)
        design=np.ones((1,4,2));y=np.ones((1,4))
        result=tomograph_coefficients(y,design,{'s':[0]},['a'],dict(subsets=[[0,1],[2,3]],max_condition=30,max_residual=1e-10,max_subset_discrepancy=1e-8))
        self.assertFalse(result.accepted);self.assertEqual(result.checks[0]['rank'],1)
        with self.assertRaisesRegex(ValueError,'imaginary'):
            tomograph_coefficients(y+1j,design,{'s':[0]},['a'],dict(subsets=[[0,1],[2,3]]))

    def test_10_split_and_candidate_caps(self):
        from qgeom.validation.splits import validate_split
        with self.assertRaises(ValueError): validate_split(dict(train=[0],validation=[0],final=[]),2)
        _,deps,_,coords,measured=self.synthetic
        cfg=dict(deps.provenance['configuration'],max_candidates=1)
        with self.assertRaisesRegex(ValueError,'cap'):
            select_dependencies(coords,measured,[(),('x',),('y',),('x','y')],deps.provenance['split_ids'],cfg)

    def test_11_freeze_and_symbolic_status(self):
        from qgeom.discovery.symbolic import UnimplementedSymbolicDistiller
        result=self.synthetic[2]
        with self.assertRaises(NotImplementedError): UnimplementedSymbolicDistiller().fit(None,None,{})
        with self.assertRaises(ValueError): VerificationFreeze.create(result,['old'],['old'])
        freeze=VerificationFreeze.create(result,['new']);freeze.expose(result,'new')
        with self.assertRaises(ValueError): freeze.expose(result,'new')
        freeze=VerificationFreeze.create(result,['other'])
        result.dependencies['amplitude'].append('y')
        try:
            with self.assertRaisesRegex(ValueError,'changed'): freeze.expose(result,'other')
        finally: result.dependencies['amplitude'].pop()

    def test_12_identity_warp_and_public_fit_api(self):
        x=np.linspace(-1,1,15);v=(x[:-1]+x[1:])/2
        cfg=dict(domains={'x':[-1,1]},warp_scale=1.,coordinate_warp='identity',degree=3,counts=[4],lambda_s=[0],
                 tau=1e-6,max_condition=1e5,validation_relative_max=1e-8,validation_q95_max=1e-8)
        model=ContinuousCoefficientFunction.fit({'x':x},1+x*x,('x',),cfg,{'spectral':{'x':v},'coefficients':1+v*v},
                                               target_transforms=['IDENTITY'])
        np.testing.assert_allclose(model.predict({'x':v}),1+v*v,rtol=1e-12)

    def test_13_verification_exposure_order_and_failure(self):
        from qgeom.discovery.pipeline import DiscoveryDataset,verify_on_new_models
        result=self.synthetic[2]
        # Use a separate in-memory result; no new physical Hamiltonians are evaluated.
        result=FormulaResult(result.structures,result.coefficient_functions,result.dependencies,result.validation_metrics,
                             dict(result.provenance,final_test_exposure=[]))
        x=np.array([-.3,.4]);coords={'x':x,'y':np.zeros(2)};matrix=np.ones((2,1));events=[]
        def sink(freeze,event): events.append(dict(event))
        def factory(model_id):
            self.assertEqual(events[-1]['status'],'EXPOSURE_STARTED')
            return DiscoveryDataset(result.predict(coords,matrix),matrix,coords,[model_id]*2,['final']*2,result.provenance)
        freeze=VerificationFreeze.create(result,['synthetic_new'])
        verified=verify_on_new_models(result,['synthetic_new'],factory,freeze,sink)
        self.assertEqual(verified.test_metrics['synthetic_new']['relative_l2'],0)
        self.assertEqual(events[-1]['status'],'EXPOSED')
        def failure(model_id): raise ArithmeticError('Synthetic failed raw backend')
        freeze=VerificationFreeze.create(result,['synthetic_failure'])
        with self.assertRaises(ArithmeticError): verify_on_new_models(result,['synthetic_failure'],failure,freeze,sink)
        self.assertEqual(events[-1]['status'],'EXPOSED_FAILED')
        self.assertEqual(freeze.exposure_events,['synthetic_failure'])

    def test_14_saved_t003r3_model_compatibility_without_refit(self):
        from qgeom.discovery.smooth_coeff import ContinuousCoefficientModel
        packet=ROOT/'workflow/outbox/MITS_DC_T003R3'
        model=ContinuousCoefficientModel.load(packet/'frozen_continuous_model.json')
        with (packet/'frozen_coefficient_samples.csv').open(newline='') as stream:
            rows=list(csv.DictReader(stream))
        for name in model.coefficient_names:
            selected=[r for r in rows if r['coefficient']==name][:7]
            coords={n:np.array([float(r[n]) for r in selected]) for n in model.components[name]['dependency']}
            np.testing.assert_allclose(model.coefficient(name,**coords),[float(r['value']) for r in selected],rtol=1e-13,atol=1e-15)

    def test_15_constant_dependency_and_unused_final_targets(self):
        from qgeom.discovery.pipeline import fit_smooth_coefficients
        cfg=dict(domains={'x':[-1,1]},tau=1e-6,validation_relative_max=1e-8,validation_q95_max=1e-8)
        fit=fit_smooth_coefficients({'x':np.arange(5)}, {'c':np.array([2.,2.,2.,2.,np.nan])}, {'c':[]},
            dict(train=[0,1,2],validation=[3],final=[4]),{'c':cfg})
        self.assertIsNotNone(fit['model'])
        np.testing.assert_array_equal(fit['model'].predict({'x':np.array([0.,1.])}),[[2.],[2.]])
        self.assertFalse(fit['final_targets_used'])


if __name__=='__main__': unittest.main()
