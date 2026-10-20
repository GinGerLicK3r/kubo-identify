"""Bounded generic response-selection tests and immutable old fixture checks."""
import json
import os
from pathlib import Path
import unittest
import numpy as np
from qgeom.validation.response_gates import (training_response_floor,grouped_response_metrics,
    coefficient_response_metrics,response_candidate_key)
from qgeom.validation.freeze import freeze_record
from qgeom.validation.coverage import CoverageError
from qgeom.discovery.coordinate_charts import AffineMonotoneChart
from qgeom.discovery.smooth_coeff import ContinuousCoefficientFunction,rerank_coefficient_candidates
from qgeom.discovery.coefficient_table import SmoothCoefficientTableModel
from qgeom.validation.coverage import CoverageGuard
from qgeom.benchmarks.optical_tensor.robust_functional_learning import ROOT,WORK,OLD,DESIGN,ACTIVITY,SELECTION,CONTINUOUS,stage_access
from qgeom.benchmarks.optical_tensor.functional_learning import read,sha


class RobustFunctions(unittest.TestCase):
    def test_aggregate_coefficient_success_does_not_hide_response_failure(self):
        from qgeom.validation.metrics import continuous_metrics
        y=np.ones(128);p=y.copy();p[25]=1.02
        coefficient=continuous_metrics(p,y,1.)
        self.assertLess(coefficient['relative_l2'],.01);self.assertLess(coefficient['pointwise_q95'],.05)
        metric=coefficient_response_metrics(y[:,None],np.ones((128,1,1)),p[:,None],list(range(128)),1e-10,.008,.004)
        self.assertFalse(metric['acceptable']);self.assertFalse(metric['groups'][25]['passed'])
        self.assertAlmostEqual(metric['maximum'],.02)

    def test_train_only_floor_and_absolute_near_zero(self):
        train=np.array([[3.,4.],[0.,10.],[0.,15.]])
        epsilon=training_response_floor(train);self.assertEqual(epsilon,1e-9)
        y=np.array([[0.,0.],[1e-14,0.],[1.,0.]])
        p=y.copy();p[0,0]=.007*epsilon;p[1,0]+=.009*epsilon
        metric=grouped_response_metrics(y,p,['zero','small','large'],epsilon,.008,.004)
        self.assertTrue(metric['groups'][0]['passed']);self.assertFalse(metric['groups'][1]['passed'])
        self.assertIsNone(metric['groups'][0]['relative_l2']);self.assertEqual(metric['groups'][0]['threshold'],.008*epsilon)
        self.assertEqual(metric['train_reference_floor'],epsilon)
        self.assertEqual(training_response_floor(train),epsilon)
        with self.assertRaises(ValueError):training_response_floor(np.zeros((2,3)))

    def test_generic_reranking_and_ties(self):
        specs=[dict(name='c',dependency=[],transform='IDENTITY',constant_value=x) for x in (1.,2.,3.)]
        rows=[dict(parameter_index=i,eligible=True,acceptable=False,kkt_normalized=1e-15,
            parameter_count=n,lambda_s=lam,transform=trans) for i,n,lam,trans in [(0,20,1e-5,'IDENTITY'),(1,10,1e-9,'LOG_FIXED_SIGN'),(2,10,1e-7,'IDENTITY')]]
        result=dict(candidates=rows,parameters=specs);original=json.dumps(result)
        evaluator=lambda spec:dict(acceptable=True,maximum=.001,equal_group_rms=.0005)
        ranked=rerank_coefficient_candidates(result,evaluator,response_candidate_key)
        self.assertEqual(ranked['selected']['parameter_index'],2);self.assertEqual(json.dumps(result),original)
        base=dict(response_validation=evaluator(None),parameter_count=10,lambda_s=1e-7,transform='IDENTITY')
        other=dict(base,transform='LOG_FIXED_SIGN');self.assertLess(response_candidate_key(base),response_candidate_key(other))
        best=dict(base,response_validation=dict(maximum=.0009,equal_group_rms=.0008),parameter_count=999)
        self.assertLess(response_candidate_key(best),response_candidate_key(base))
        bad=dict(candidates=[dict(rows[0],kkt_normalized=1.)],parameters=specs)
        self.assertIsNone(rerank_coefficient_candidates(bad,evaluator,response_candidate_key)['selected'])

    def test_all_basis_counts_chart_and_serialized_roundtrip(self):
        chart=AffineMonotoneChart(['x','y'],[[-1,1],[-1,1]],[[1,.2],[0,1]],[0,0],['u','v'])
        raw=dict(x=np.array([-.8,.1,.7]),y=np.array([.4,-.5,.2]));coords=chart.forward(raw)
        inverse=chart.inverse(coords)
        for name in raw:np.testing.assert_allclose(inverse[name],raw[name],atol=1e-14)
        out=Path(os.environ['QGEOM_OUTPUT_DIR'])
        for counts in ((12,20),(14,24),(16,28)):
            domain=chart.image_domains();train=np.column_stack([coords[n] for n in chart.output_names])
            guard=CoverageGuard(chart.output_names,domain,train,1.,warp='identity',support_policy='declared_domain')
            model=SmoothCoefficientTableModel(chart.output_names,['synthetic'],domain,coordinate_warp='identity',energy_scale=1.,degree=3,n_basis=counts)
            theta=np.linspace(-.2,.4,np.prod(counts))
            spec=dict(name='synthetic',dependency=['x','y'],transform='IDENTITY',coordinate_chart=chart.to_dict(),theta=theta.tolist(),
                coverage=guard.to_dict(),spline=dict(degree=3,counts=list(counts),knots=[x.tolist() for x in model.knots]))
            f=ContinuousCoefficientFunction(spec);path=out/f'roundtrip_{counts[0]}x{counts[1]}.json';f.save(path)
            np.testing.assert_array_equal(f.predict(raw),ContinuousCoefficientFunction.load(path).predict(raw))
            with self.assertRaises(CoverageError):f.predict(dict(x=[1.1],y=[0.]))

    def test_frozen_role_access_and_separate_task_stop(self):
        folder=Path(os.environ['QGEOM_OUTPUT_DIR'])/'access';folder.mkdir()
        prior=ROOT/'workflow/work/OPTICAL_T002/STOP.json';digest=sha(prior)
        for role in ('train','validation','spectral_final','fresh_jet','periodic_final'):
            with self.assertRaises(PermissionError):stage_access(role,folder)
        freeze_record(folder/DESIGN,dict(task='synthetic'))
        stage_access('train',folder)
        for role in ('validation','spectral_final','fresh_jet','periodic_final'):
            with self.assertRaises(PermissionError):stage_access(role,folder)
        freeze_record(folder/ACTIVITY,dict(train_only=True));stage_access('validation',folder)
        with self.assertRaises(ValueError):freeze_record(folder/DESIGN,dict(task='changed'))
        self.assertEqual(sha(prior),digest)
        state=read(ROOT/'workflow/state.json')
        self.assertEqual(state['per_task_consumption']['OPTICAL_T002']['status'],'FAILED')
        self.assertEqual(state['per_task_consumption']['OPTICAL_T002R']['status'],'IMPLEMENTING')

    def test_new_reserved_coordinates_and_ids_exclude_old_exposure(self):
        design=read(WORK/DESIGN)['payload'];points=design['points']
        old=design['old_exposure_registry'];old_ids={p['id'] for p in old}
        old_xy={tuple(np.round([p['Delta'],p['omega']],14)) for p in old}
        fresh=[p for p in points if p['origin']=='new_T002R']
        self.assertEqual(len(fresh),448)
        self.assertFalse(old_ids&{p['id'] for p in fresh})
        self.assertFalse(old_xy&{tuple(np.round([p['Delta'],p['omega']],14)) for p in fresh})
        self.assertEqual(len(design['independent_point_ids']),24)
        for component in ('uniform','broad_focus','tight_focus'):
            chosen=sorted([p for p in points if p['role']=='spectral_final' and p['component']==component],key=lambda p:p['stream_index'])[:8]
            self.assertTrue(all(p['id'] in design['independent_point_ids'] for p in chosen))

    def test_import_boundaries_negative_controls(self):
        from qgeom.validation.audits import import_graph,boundary_violations
        graph=import_graph(ROOT/'src/qgeom');self.assertEqual(boundary_violations(graph),[])
        bad=dict(graph);bad['qgeom.validation.response_gates']=['qgeom.benchmarks.optical_tensor.observable']
        self.assertTrue(boundary_violations(bad))
        bad=dict(graph);bad['qgeom.observables.optical']=['qgeom.bridge'];bad['qgeom.bridge']=['qgeom.discovery.smooth_coeff']
        self.assertTrue(boundary_violations(bad))
        (Path(os.environ['QGEOM_OUTPUT_DIR'])/'import_audit.json').write_text(json.dumps(dict(graph=graph,violations=[],negative_controls_passed=True),indent=2))

    def test_old_golden_checks_unchanged(self):
        from test_optical_functions import GenericOpticalFunctions
        GenericOpticalFunctions('test_old_smokes_and_t001_raw_fixture').test_old_smokes_and_t001_raw_fixture()
        GenericOpticalFunctions('test_legacy_models_load_without_migration').test_legacy_models_load_without_migration()
        # T002's frozen signed-log spline representation also remains loadable.
        from qgeom.benchmarks.optical_tensor.functional_learning import predict_coefficients
        payload=read(OLD/'OPTICAL_FUNCTION_SELECTION_FREEZE.json')['payload']
        for target in payload['models']:
            p=predict_coefficients(payload,target,dict(Delta=[2.4],omega=[.8],eta=.12))
            self.assertEqual(p.shape,(1,6));self.assertTrue(np.isfinite(p).all())

    def test_saved_small_raw_and_projector_gauge_fixture(self):
        from qgeom.observables.optical import optical_tensor
        from qgeom.geometry.projectors import (spectral_projector_derivative,quantum_metric_from_projector_derivatives,
            quantum_metric_from_interband_matrix_elements,berry_curvature_from_projector_derivatives)
        with np.load(ROOT/'workflow/outbox/OPTICAL_T001/raw_control.npz') as data:h,j=data['H'],data['J']
        raw=optical_tensor(h,j,.8,.12,[1,0]);e,u=raw['energies'],raw['vectors']
        seed=read(ROOT/'workflow/outbox/OPTICAL_T001/CONVENTIONS_FREEZE.json')['payload']['gauge_seed']
        phased=u*np.exp(1j*np.random.default_rng(seed).uniform(-np.pi,np.pi,e.shape))[None,:]
        other=optical_tensor(h,j,.8,.12,[1,0],phased)
        np.testing.assert_allclose(raw['sigma'],other['sigma'],rtol=1e-11,atol=1e-11)
        values=[]
        for vectors in (u,phased):
            a,b=[spectral_projector_derivative(e,vectors,v,0) for v in j]
            v=vectors[:,0];p=v[:,None]*v.conj()[None,:]
            values.append([quantum_metric_from_projector_derivatives(a,b),berry_curvature_from_projector_derivatives(p,a,b)])
            np.testing.assert_allclose(values[-1][0],quantum_metric_from_interband_matrix_elements(e,vectors,j[0],j[1],0),rtol=1e-11,atol=1e-11)
        np.testing.assert_allclose(values[0],values[1],rtol=1e-11,atol=1e-11)


if __name__=='__main__':unittest.main()
