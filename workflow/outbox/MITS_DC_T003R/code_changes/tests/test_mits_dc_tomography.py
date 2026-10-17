"""Accounted T003R tests; never discover this scientific ticket casually."""
import ast
import importlib.util
import inspect
import os
from pathlib import Path
import unittest
import numpy as np
from qgeom import coefficient_table as table_model, tomography, geometry, kubo
from qgeom import mits_dc_tomography_run as run
from qgeom.spline_basis import single_surface_roughness


class TomographyTask(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.stage=os.environ['QGEOM_STAGE']; cls.output=Path(os.environ['QGEOM_OUTPUT_DIR'])
        cls.experiment=run.Experiment(cls.output,cls.stage); cls.m=cls.experiment.run()

    def preflight_only(self):
        if self.stage!='preflight': self.skipTest('Generic tests already executed in preflight')

    def test_01_stage_acceptance(self):
        self.assertIn(self.stage,self.m['completed_stages'],self.m.get('traceback'))
        self.assertFalse(self.m['required_failures'])
        self.assertNotIn('stop_reason',self.m)

    def test_02_generic_tomography_and_failed_ranks(self):
        self.preflight_only()
        g=np.array([[1,0,0],[0,1,0],[0,0,1],[1,2,1],[2,1,0],[0,2,1],[1,0,2],[1,1,1.]])
        coef=np.array([.7,-1.2,2.3]); subsets=[[0,1,2,3],[4,5,6,7]]
        result=tomography.coefficient_tomography(g[None],(g@coef)[None],subsets)
        np.testing.assert_allclose(result['coefficients'][0],coef,atol=1e-14)
        self.assertLess(result['checks'][0]['subset_relative_discrepancy'],1e-14)
        bad=g.copy(); bad[:,2]=bad[:,1]
        failed=tomography.coefficient_tomography(bad[None],(bad@coef)[None],subsets)
        self.assertEqual(failed['checks'][0]['rank'],2)
        zero=tomography.coefficient_tomography(g[None],np.zeros((1,8)),subsets)
        self.assertEqual(zero['checks'][0]['subset_metric'],'absolute')
        with self.assertRaises(ValueError):
            tomography.coefficient_tomography(g[None],(g@coef)[None],[[0,1,2],[2,3,4]])
        run.write(self.output/'generic_tomography_checks.json',dict(exact=result['checks'],rank_failure=failed['checks'],zero=zero['checks']))

    def test_03_local_geometry_and_phase(self):
        self.preflight_only()
        points=self.experiment.split['points'][:3]
        h,v=run.local_jets([[p['xi_plus'],p['xi_minus']] for p in points],self.experiment.cfg['jet_templates'])
        structures=run.local_structures(h,v); e,u=np.linalg.eigh(h)
        inter=geometry.quantum_metric_from_interband_matrix_elements(e,u,v,v,0)
        phase=np.exp(1j*np.arange(e.size).reshape(e.shape)*.713)
        dp=geometry.spectral_projector_derivative(e,u*phase[...,None,:],v,0)
        gauge=geometry.quantum_metric_from_projector_derivatives(dp,dp)
        np.testing.assert_allclose(structures[...,2],inter,atol=1e-14,rtol=1e-14)
        np.testing.assert_allclose(structures[...,2],gauge,atol=1e-14,rtol=1e-14)
        self.assertLess(np.linalg.cond(structures).max(),10)
        # eigh sorts minus first, whereas the supplied local basis has plus first.
        velocity=np.einsum('...in,...ij,...jn->...n',u.conj(),v,u).real
        np.testing.assert_allclose(structures[...,0],velocity[...,1]**2)
        np.testing.assert_allclose(structures[...,1],velocity[...,0]**2)
        run.write(self.output/'local_geometry_checks.json',dict(condition_max=float(np.linalg.cond(structures).max()),
            interband_max_absolute=float(np.max(np.abs(inter-structures[...,2]))),
            gauge_max_absolute=float(np.max(np.abs(gauge-structures[...,2])))))

    def test_04_basis_domain_and_shared_roughness(self):
        self.preflight_only(); model=self.experiment.new_model()
        p=np.linspace(-1.2,7.2,19); m=np.linspace(-7.7,.8,19)
        b=model.basis(dict(xi_plus=p,xi_minus=m))
        np.testing.assert_allclose(np.asarray(b.sum(axis=1)).ravel(),1,atol=1e-14)
        self.assertLessEqual(np.diff(b.indptr).max(),16)
        np.testing.assert_allclose(np.sinh(np.arcsinh(p/.18))*.18,p,rtol=1e-14,atol=1e-14)
        d=table_model.second_difference_operator([6,5])
        np.testing.assert_array_equal(d.T@d,single_surface_roughness([6,5]))
        with self.assertRaisesRegex(ValueError,'outside'):
            model.basis(dict(xi_plus=np.array([8.]),xi_minus=np.array([0.])))
        with self.assertRaisesRegex(ValueError,'Only named raw'):
            model.basis(dict(xi_plus=p,xi_minus=m,gap=p-m))

    def test_05_generic_fit_scaling_and_serialization(self):
        self.preflight_only()
        x,y=np.meshgrid(np.linspace(-1,1,12),np.linspace(-2,2,11),indexing='ij')
        coords=dict(x=x.ravel(),y=y.ravel())
        # Generic affine function in warped coordinates, unrelated to Kubo.
        values=np.column_stack((.7+.2*np.arcsinh(coords['x']/.4)-.13*np.arcsinh(coords['y']/.4),np.zeros(x.size)))
        val=dict(x=np.linspace(-.91,.93,31),y=np.linspace(1.81,-1.83,31))
        vv=np.column_stack((.7+.2*np.arcsinh(val['x']/.4)-.13*np.arcsinh(val['y']/.4),np.zeros(31)))
        model=table_model.SmoothCoefficientTableModel(['x','y'],['a','zero'],[[-1,1],[-2,2]],energy_scale=.4,n_basis=[6,5])
        result=model.fit(coords,values,dict(spectral=val,coefficients=vv),[0.,1e-6])
        np.testing.assert_allclose(model.predict(val),vv,rtol=1e-12,atol=1e-13)
        self.assertTrue(all(r['kkt_normalized']<1e-10 for r in result['path']))
        self.assertTrue(result['selected'][1]['near_zero'])
        model.save(self.output/'synthetic_model.json')
        restored=table_model.SmoothCoefficientTableModel.load(self.output/'synthetic_model.json')
        np.testing.assert_array_equal(restored.predict(val),model.predict(val))
        scaled=table_model.SmoothCoefficientTableModel(['x','y'],['a','zero'],[[-1,1],[-2,2]],energy_scale=.4,n_basis=[6,5])
        scaled.fit(coords,values*1e4,dict(spectral=val,coefficients=vv*1e4),[0.,1e-6])
        np.testing.assert_allclose(scaled.predict(val)/1e4,model.predict(val),rtol=1e-12,atol=1e-13)
        run.write(self.output/'synthetic_fit_checks.json',dict(path=result['path'],selected=result['selected']))

    def test_06_information_boundaries(self):
        self.preflight_only()
        for module in (table_model,tomography):
            tree=ast.parse(inspect.getsource(module))
            imports=[node.module for node in ast.walk(tree) if isinstance(node,ast.ImportFrom)]
            self.assertFalse(set(imports)&{'kubo','geometry','spectral','dc_features','mits_dc_model'})
            for forbidden in ('primitive_integrals','Ipp','Imm','Ipm','fermi','lorentz','gap_power'):
                self.assertNotIn(forbidden,inspect.getsource(module))
        self.assertEqual(run.sha(run.ROOT/'src/qgeom/kubo.py'),self.experiment.plan['protected_sha256']['src/qgeom/kubo.py'])
        code=inspect.getsource(kubo)
        self.assertNotIn('eigh(',code)
        self.assertNotIn('coefficient_table',code)
        self.assertNotIn('spectral_final',inspect.getsource(run.Experiment.table_data))
        self.assertNotIn('primitive_integrals',inspect.getsource(run))

    def test_07_split_and_exposure_gates(self):
        self.preflight_only()
        spec=importlib.util.spec_from_file_location('prepare_t003r',run.ROOT/'scripts/prepare_mits_dc_tomography.py')
        prepare=importlib.util.module_from_spec(spec); spec.loader.exec_module(prepare)
        for point in self.experiment.split['points']:
            h=prepare.point_hash(round(point['xi_plus']*100),round(point['xi_minus']*100))
            self.assertEqual(h,point['integer_hash'])
            self.assertEqual(point['split'],'train' if h%10<7 else 'validation' if h%10<9 else 'spectral_final')
        self.assertEqual(self.experiment.split['counts'],{'train':142,'validation':36,'spectral_final':19})
        with self.assertRaises(PermissionError):
            run.require_global_freeze(self.output/'NO_FREEZE.json')
        self.assertFalse((run.WORK/'COEFFICIENT_FUNCTION_FREEZE.json').exists())
        self.assertFalse((run.WORK/'SPECTRAL_SELECTION_LOCK.json').exists())

    def test_08_evidence_and_no_duplicate_calculation(self):
        records=self.m['tomography_checks']
        ids=[r['point_id'] for r in records]
        self.assertEqual(len(ids),len(set(ids)))
        self.assertEqual(self.m['raw_local_label_rows'],8*len(ids))
        self.assertTrue(all(r['rank']==3 and r['condition']<=30 for r in records))
        if self.stage in ('preflight','tomography','fit'):
            self.assertFalse(any(r['split']=='spectral_final' for r in records))
            self.assertEqual(self.m['raw_global_label_blocks'],0)
            self.assertEqual(self.m['reused_global_blocks'],0)
        for record in self.m['fit_path']:
            self.assertLess(record['kkt_normalized'],1e-10)
        if self.m['response_errors']:
            run.require_global_freeze(run.WORK/'COEFFICIENT_FUNCTION_FREEZE.json')


if __name__=='__main__': unittest.main()
