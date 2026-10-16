"""One shared authorized batch; tests inspect its actual saved evidence."""
import json
import os
from pathlib import Path
import sys
import unittest
from unittest.mock import patch

import numpy as np
from qgeom import q1_evaluate as q1


class Q1Tests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.output = Path(os.environ['QGEOM_OUTPUT_DIR'])
        cls.eigh_shapes = []
        eigh = np.linalg.eigh
        def counted(a):
            cls.eigh_shapes.append(list(a.shape))
            return eigh(a)
        with patch.object(np.linalg, 'eigh', new=counted):
            cls.metrics = q1.evaluate(cls.output)
        q1.write(cls.output/'solver_audit.json', dict(eigh_calls=len(cls.eigh_shapes), shapes=cls.eigh_shapes,
                                                    test_assertions_new_solves=0))

    def arrays(self, block):
        path = q1.ROOT/block['arrays']['path']
        self.assertEqual(q1.digest(path), block['arrays']['sha256'])
        with np.load(path, allow_pickle=False) as saved:
            return {name:saved[name] for name in saved.files}

    def test_01_all_gates_and_explicit_coverage(self):
        m = self.metrics
        self.assertTrue(m['complete'], json.dumps({k:m.get(k) for k in ('failure','stop_reason','traceback')}))
        self.assertFalse(m['required_failures'])
        for check in m['checks']:
            self.assertEqual(check['status'], 'PASS', str(check))
        self.assertTrue(m['source_match'])
        self.assertEqual(m['incomplete_coverage'], [])

    def test_02_exact_scope_and_single_shared_batch(self):
        m = self.metrics
        expected = [(n,c) for n in (32,64,128) for c in ('C0','CX','CY')]
        actual = [(b['N'],b['case_id']) for b in m['blocks']]
        self.assertEqual(actual, expected[:len(actual)])
        self.assertEqual(len(actual), len(set(actual)))
        self.assertEqual(len(self.eigh_shapes), m['solver_calls'])
        self.assertLessEqual(m['solver_calls'], 63)
        self.assertTrue(all(s in ([32,32,2,2],[64,64,2,2],[128,128,2,2]) for s in self.eigh_shapes))
        self.assertEqual(m['fits'], 0)
        self.assertEqual(m['neural_runs'], 0)
        self.assertNotIn('qgeom.fitting', sys.modules)
        if m['complete']:
            self.assertEqual(m['completed_base_rows'], 64512)
            self.assertEqual(m['completed_model_grid_q_blocks'], 63)
            for n,c in expected:
                self.assertEqual([r['q'] for r in m['q_records'] if (r['N'],r['case_id'])==(n,c)],
                                 [0,0.02,-0.02,0.01,-0.01,0.005,-0.005])

    def test_03_arrays_precision_and_source_comparison(self):
        for block in self.metrics['blocks']:
            a = self.arrays(block)
            n = block['N']
            self.assertEqual(a['Phi_FD'].shape, (n,n,3))
            self.assertEqual(a['Y_delta'].shape, (n,n,3))
            self.assertEqual(a['Y_K'].dtype, np.complex128)
            self.assertEqual(a['KA0'].dtype, np.complex128)
            self.assertEqual(a['Phi_FD'].dtype, np.float64)
            self.assertEqual(a['Phi_diag'].dtype, np.float64)
            self.assertEqual(str(a['case_id']), block['case_id'])
            np.testing.assert_array_equal(a['positive_q_steps'], [0.02,0.01,0.005])
            np.testing.assert_array_equal(a['Y_src_FD'], a['Phi_FD'][...,0]-a['Phi_FD'][...,1]-a['Phi_FD'][...,2])
            np.testing.assert_array_equal(a['Y_src_diag'], a['Phi_diag'][...,0]-a['Phi_diag'][...,1]-a['Phi_diag'][...,2])
            self.assertEqual(a['kx'][0,0], -np.pi)
            self.assertLess(a['kx'][-1,0], np.pi)
            self.assertEqual(a['ky'][0,0], -np.pi)

    def test_04_reconstruct_numerical_features_from_saved_base(self):
        for block in self.metrics['blocks']:
            a = self.arrays(block)
            path = q1.ROOT/block['base_raw']['path']
            self.assertEqual(q1.digest(path), block['base_raw']['sha256'])
            with np.load(path, allow_pickle=False) as raw:
                v = raw['vectors'][..., :, 0]
                p = v[..., :,None]*v.conj()[...,None,:]
                h = 2*np.pi/block['N']
                px = (np.roll(p,-1,axis=0)-np.roll(p,1,axis=0))/(2*h)
                py = (np.roll(p,-1,axis=1)-np.roll(p,1,axis=1))/(2*h)
                gxx = (0.5*np.trace(px@px,axis1=-2,axis2=-1)).real
                gxy = (0.5*np.trace(px@py,axis1=-2,axis2=-1)).real
                dgxy = (np.roll(gxy,-1,axis=0)-np.roll(gxy,1,axis=0))/(2*h)
                expected = np.stack((a['Sx']/a['gap']*gxy,a['Sy']/a['gap']*gxx,dgxy),axis=-1)
                np.testing.assert_allclose(expected, a['Phi_FD'], rtol=0, atol=1e-14)
                np.testing.assert_array_equal(raw['energies'][...,1]-raw['energies'][...,0],a['gap'])
                ka = -1j*(raw['Gxy']-raw['Gyx'])
                np.testing.assert_array_equal(ka, a['KA0'])

    def test_05_saved_residuals_and_observed_orders(self):
        for block in self.metrics['blocks']:
            a = self.arrays(block)
            for j,record in enumerate(block['q_errors']):
                error = a['Y_delta'][...,j]-a['Y_K']
                relative = float(np.linalg.norm(error.ravel())/np.linalg.norm(a['Y_K'].ravel()))
                self.assertAlmostEqual(relative, record['relative_l2'], places=14)
                self.assertAlmostEqual(float(np.sqrt(np.mean(np.abs(error)**2))), record['rms'], places=14)
            for name, left, right in [('gxx',a['gxx_FD'],a['gxx_diag']),('gxy',a['gxy_FD'],a['gxy_diag']),
                                     ('dgxy',a['Phi_FD'][...,2],a['Phi_diag'][...,2]),
                                     ('Omega',a['Omega_FD'],a['Omega_diag']),('Y_src_FD',a['Y_src_FD'],a['Y_K'])]:
                error = float(np.linalg.norm((left-right).ravel())/np.linalg.norm(right.ravel()))
                self.assertAlmostEqual(error, block['geometry_errors'][name]['relative_l2'], places=12)
        for record in self.metrics.get('grid_convergence',[]):
            for i,p in enumerate(record['orders']):
                self.assertAlmostEqual(p, np.log2(record['relative_errors'][i]/record['relative_errors'][i+1]),places=14)

    def test_06_gauge_and_scalar_coverage(self):
        checks = self.metrics['checks']
        gauge = [c for c in checks if c['category']=='gauge']
        self.assertTrue(all(c['N']==32 for c in gauge))
        self.assertEqual(self.metrics['gauge']['seed'],2026)
        if self.metrics['complete']:
            for case in ('C0','CX','CY'):
                self.assertEqual({c['q'] for c in gauge if c['case_id']==case and c['name']=='gauge_Fxy'},
                                 {0,0.02,-0.02,0.01,-0.01,0.005,-0.005})
            self.assertEqual(len([c for c in checks if c['name']=='scalar_Y_difference']),6)
            self.assertEqual(len([c for c in checks if c['name']=='control_feature_nonzero']),3)

    def test_07_witnesses_are_actual_base_values(self):
        for witness in self.metrics['witnesses']:
            block = next((b for b in self.metrics['blocks'] if b['case_id']==witness['case_id'] and b['N']==witness['N']),None)
            if block is None:
                continue
            with np.load(q1.ROOT/block['base_raw']['path'],allow_pickle=False) as raw:
                index = tuple(witness['index'])
                for key in ('energies','vectors','Fxy','Fyx'):
                    encoded = witness['values'][key]
                    expected = np.array(encoded['real'])+1j*np.array(encoded['imag'])
                    np.testing.assert_array_equal(expected,raw[key][index])

    def test_08_provenance_and_no_old_changes(self):
        plan = q1.read(q1.WORK/'evaluation_plan.json')
        self.assertEqual(q1.digest(q1.WORK/'evaluation_plan.json'),self.metrics['plan_sha256'])
        for path,expected in {**plan['input_sha256'],**plan['code_sha256']}.items():
            self.assertEqual(q1.digest(q1.ROOT/path),expected,path)
        for path,record in q1.read(q1.WORK/'old_file_manifest.json').items():
            if path not in plan['mutable_old_paths']:
                self.assertEqual(q1.digest(q1.ROOT/path),record['sha256'],path)
        for record in self.metrics['raw_cache_metadata']:
            if record['q']!=0:
                self.assertEqual(record['storage'],'streamed_not_retained')
                self.assertIsNone(record['path'])


if __name__=='__main__':
    unittest.main()
