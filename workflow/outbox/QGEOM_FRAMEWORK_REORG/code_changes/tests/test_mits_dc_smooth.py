"""Accounted tests for the generic model and the fixed T003 benchmark."""
import ast
import inspect
import os
from pathlib import Path
import unittest
import numpy as np
from scipy import linalg
from qgeom import smooth_coeff as smooth, spline_basis, kubo,geometry,dc_features
from qgeom import mits_dc_smooth_run as run
from qgeom.functional_discovery import lambda_group_max

class SmoothTask(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.stage=os.environ['QGEOM_STAGE'];cls.output=Path(os.environ['QGEOM_OUTPUT_DIR'])
        cls.experiment=run.Experiment(cls.output,cls.stage);cls.m=cls.experiment.run()
        cls.synthetic=None

    def generic_only(self):
        if self.stage!='preflight':self.skipTest('Generic tests already executed in preflight')

    @classmethod
    def fixture(cls):
        if cls.synthetic is None:
            rng=np.random.default_rng(6053);n=4096
            coords=dict(x=rng.uniform(-1,1,n),d=rng.uniform(1,2,n))
            structures=dict(a=rng.normal(size=n),b=rng.normal(size=n),zero=np.zeros(n))
            # Exactly representable generic polynomials, unrelated to any response formula.
            coefficients=np.column_stack((.7+.2*coords['x']-.05*coords['d'],
                -.3+.1*coords['x']*coords['d']+.04*coords['x']**2,np.zeros(n)))
            target=np.sum(coefficients*np.column_stack(list(structures.values())),axis=1)
            model=smooth.SmoothCoefficientModel(['x','d'],['a','b','zero'],3,[6,5],[[-1,1],[1,2]])
            problem=model.prepare(coords,structures,target)
            fit=smooth.refit(problem,0.,[0,1],model.size);model.set_fit(fit['theta'],0.)
            cls.synthetic=(model,problem,coords,structures,target,coefficients,fit)
        return cls.synthetic

    def test_01_stage_complete(self):
        self.assertIn(self.stage,self.m['completed_stages'],self.m.get('traceback'))
        self.assertFalse(self.m['required_failures']);self.assertNotIn('stop_reason',self.m)

    def test_02_tensor_partition_and_domain(self):
        self.generic_only();model=self.experiment.new_model()
        x,d=np.meshgrid(np.linspace(-2.6,2.6,41),np.linspace(1.,12.5,37),indexing='ij')
        basis=model.basis(dict(xi_bar=x.ravel(),gap=d.ravel()))
        error=float(np.max(np.abs(np.asarray(basis.sum(axis=1)).ravel()-1)))
        self.assertLessEqual(error,1e-13);self.assertLessEqual(np.diff(basis.indptr).max(),16)
        with self.assertRaises(smooth.SpectralDomainError):model.basis(dict(xi_bar=np.array([2.7]),gap=np.array([2.])))
        with self.assertRaisesRegex(ValueError,'coordinates'):
            model.basis(dict(xi_bar=np.array([0.]),gap=np.array([2.]),inverse_gap=np.array([.5])))
        run.write(self.output/'basis_checks.json',dict(partition_max_absolute=error,maximum_nonzeros_per_row=int(np.diff(basis.indptr).max())))

    def test_03_roughness_and_legacy_utility_reuse(self):
        self.generic_only();theta=np.arange(30,dtype=float).reshape(6,5)**2
        penalty=spline_basis.single_surface_roughness((6,5))
        direct=float(np.sum(np.diff(theta,n=2,axis=0)**2)+np.sum(np.diff(theta,n=2,axis=1)**2))
        self.assertAlmostEqual(float(theta.ravel()@penalty@theta.ravel()),direct,places=9)
        before=(run.WORK/'before/src/qgeom/q1_function_model.py').read_text(encoding='utf-8')
        tree=ast.parse(before);tree.body=[n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name in ('knots','smoothness_matrix')]
        env=dict(np=np,linalg=linalg);exec(compile(tree,'preserved_helpers','exec'),env)
        for count in (4,8,16):np.testing.assert_array_equal(env['knots'](count),spline_basis.clamped_knots(count))
        expected=env['smoothness_matrix']((8,4,4));p=spline_basis.single_surface_roughness((8,4,4))
        np.testing.assert_array_equal(expected,linalg.block_diag(p,p,p,p))

    def test_04_exact_synthetic_and_physical_scaling(self):
        self.generic_only();model,problem,coords,g,y,truth,fit=self.fixture()
        pred=model.predict(coords,g);c=model.coefficients(coords)
        relative=float(np.linalg.norm(pred-y)/np.linalg.norm(y));cerr=float(np.linalg.norm(c[:,:2]-truth[:,:2])/np.linalg.norm(truth[:,:2]))
        run.write(self.output/'synthetic_recovery.json',dict(response_relative=relative,coefficient_relative=cerr,kkt=fit['kkt_normalized']))
        self.assertLessEqual(relative,1e-10);self.assertLessEqual(cerr,1e-10);self.assertTrue(fit['converged'])
        np.testing.assert_allclose(c,np.asarray(model.basis(coords)@model.theta.T)*(model.target_scale/model.structure_scales),rtol=1e-13,atol=1e-13)
        self.assertNotEqual(model.target_scale,1.);self.assertEqual(problem['weights'][2],0.)

    def test_05_zero_channel_group_sparsity_and_KKT(self):
        self.generic_only();model,problem,*_=self.fixture();settings=self.experiment.cfg['solver']
        lam=.1*lambda_group_max(problem,model.size)
        fit=smooth.fit_groups(problem,1e-6,lam,model.size,settings)
        run.write(self.output/'synthetic_group_solver.json',fit)
        self.assertTrue(fit['converged']);self.assertLessEqual(fit['kkt_normalized'],1e-8)
        self.assertNotIn(2,fit['support']);np.testing.assert_array_equal(np.array(fit['theta']).reshape(3,-1)[2],0)
        again=smooth.fit_groups(problem,1e-6,lam,model.size,settings)
        self.assertEqual(fit,again)

    def test_06_serialization_and_predict_roundtrip(self):
        self.generic_only();model,_,coords,g,*_=self.fixture();path=self.output/'synthetic_model.json';model.save(path)
        restored=smooth.SmoothCoefficientModel.load(path)
        np.testing.assert_array_equal(restored.predict(coords,g),model.predict(coords,g))
        np.testing.assert_array_equal(restored.coefficient('a',**coords),model.coefficient('a',**coords))
        self.assertEqual(restored.active_channels,model.active_channels)

    def test_07_reserved_gate_and_chronology(self):
        with self.assertRaises(PermissionError):run.require_frozen('final_test',self.output/'nonexistent_freeze.json')
        with self.assertRaises(PermissionError):run.require_frozen('previously_exposed_diagnostic',self.output/'nonexistent_freeze.json')
        events=self.m['events'];exposed=[e for e in events if e['event']=='FINAL_TEST_EXPOSURE_START']
        if exposed:
            frozen=next(i for i,e in enumerate(events) if e['event']=='SMOOTH_SELECTION_FROZEN')
            for i,e in enumerate(events):
                if e['event']=='FINAL_TEST_EXPOSURE_START':self.assertGreater(i,frozen)
            self.assertEqual(run.sha(run.WORK/'SMOOTH_SELECTION_FREEZE.json'),self.m['selection_freeze_sha256'])
        else:self.assertFalse(any(r['role']=='final_test' for r in self.m['blocks'].values()))

    def test_08_information_boundary(self):
        for module in (smooth,spline_basis):
            names={n.id for n in ast.walk(ast.parse(inspect.getsource(module))) if isinstance(n,ast.Name)}
            self.assertFalse(names.intersection({'Ipp','Imm','Ipm','kubo','mits_dc_model','discovery','q1_function_model'}))
        tree=ast.parse(inspect.getsource(run));calls={n.func.attr for n in ast.walk(tree) if isinstance(n,ast.Call) and isinstance(n.func,ast.Attribute)}
        self.assertFalse(calls.intersection({'primitive_integrals','design_matrix','discover_formula'}))
        self.assertEqual(self.experiment.cfg['spectral_coordinates'],['xi_bar','gap'])
        self.assertEqual(self.experiment.cfg['structures'],['vpx2','vmx2','gxx','gyy','gxy'])
        ktree=ast.parse(inspect.getsource(kubo));imports=[n.module for n in ast.walk(ktree) if isinstance(n,ast.ImportFrom)]
        self.assertFalse(set(imports).intersection({'smooth_coeff','geometry','dc_features','basis'}))
        self.assertEqual(run.sha(run.ROOT/'src/qgeom/kubo.py'),self.experiment.plan['protected_sha256']['src/qgeom/kubo.py'])

    def test_09_numerical_geometry_and_labels(self):
        if self.stage=='preflight':self.skipTest('Fixed-model geometry and labels start in data')
        self.assertEqual({r['model'] for r in self.m['metric_checks']},{'M1','M2','M4'})
        self.assertEqual(len(self.m['metric_checks']),36)
        self.assertTrue(all(r['relative_l2']<=1e-10 for r in self.m['metric_checks']))
        for rec in self.m['blocks'].values():
            self.assertLessEqual(rec['qa']['label_imaginary_max'],1e-10);self.assertGreaterEqual(rec['qa']['label_minimum'],-1e-11)
            if rec['label_reused']:self.assertEqual(run.sha(run.ROOT/rec['parent']['path']),rec['parent']['sha256'])
            else:self.assertTrue(rec['role']=='final_test' or rec['mu'] in (-.8,.8))

    def test_10_paths_scaling_and_freeze(self):
        for r in self.m['smoothness_path']+self.m['group_path']+self.m.get('support_refits',[]):
            self.assertTrue(r['converged']);self.assertLessEqual(r['kkt_normalized'],1e-8)
        if 'selected_lambda_s' in self.m:
            records=self.m['smoothness_path'];best=min(r['validation_aggregate'] for r in records)
            expected=max(r['lambda_s'] for r in records if r['validation_aggregate']<=best+1e-6)
            self.assertEqual(self.m['selected_lambda_s'],expected)
        if self.stage=='fit':
            train=self.experiment.blocks('train');ys=np.concatenate([b['target'] for b in train.values()])
            gs=np.concatenate([np.column_stack(list(b['structures'].values())) for b in train.values()])
            np.testing.assert_array_equal(np.sqrt(np.mean(gs*gs,axis=0)),self.m['training_design']['structural_scales'])
            self.assertEqual(float(np.sqrt(np.mean(ys*ys))),self.m['training_design']['target_scale'])
        if self.m.get('selected'):
            selected=self.m['selected'];self.assertTrue(selected['acceptable'])
            self.assertEqual(len(selected['support']),min(len(r['support']) for r in self.m['support_refits'] if r['acceptable']))

    def test_11_preserved_evidence_and_resources(self):
        for rel,h in self.experiment.plan['protected_sha256'].items():self.assertEqual(run.sha(run.ROOT/rel),h,rel)
        self.assertTrue((run.ROOT/'workflow/budget_ledger.csv').read_bytes().startswith((run.WORK/'before/workflow/budget_ledger.csv').read_bytes()))
        command=run.read(self.output/'command.json');self.assertLessEqual(command['timeout_seconds'],35.)
        self.assertEqual(command['task_limit_seconds'],120);self.assertEqual(command['project_limit_seconds'],600)

if __name__=='__main__':unittest.main()
