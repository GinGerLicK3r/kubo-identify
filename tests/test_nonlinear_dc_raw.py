"""Focused tests only; run through the accounted ULRICH task runner."""
import ast
import inspect
import os
import csv
from pathlib import Path
import unittest
from types import SimpleNamespace
import numpy as np
from qgeom.observables.nonlinear_dc import (
    NonlinearDCGreenFunction, quadratic_dc_at_energy, retarded_green,
    spectral_density, minus_fermi_derivative,
)


def fixture():
    rng = np.random.default_rng(913)
    matrices = []
    for _ in range(5):
        m = rng.normal(size=(3,3))+1j*rng.normal(size=(3,3))
        matrices.append((m+m.conj().T)/2)
    return matrices


def explicit_eigenbasis_trace(h, ha, hb, hc, hbc, energy, mu, gamma):
    """Independent scalar sums; no production resolvent or trace helper."""
    values, u = np.linalg.eigh(h)
    a, b, c, bc = [u.conj().T @ m @ u for m in (ha,hb,hc,hbc)]
    g = 1/(energy+mu-values+1j*gamma)
    spectral = gamma/(np.pi*((energy+mu-values)**2+gamma**2))
    out = 0j
    for i in range(len(values)):
        for j in range(len(values)):
            vertex = bc[j,i]
            for k in range(len(values)):
                vertex += b[j,k]*g[k]*c[k,i]+c[j,k]*g[k]*b[k,i]
            out += spectral[i]*a[i,j]*(-g[j]**2)*vertex
    return out.real


class NonlinearRawTests(unittest.TestCase):
    def test_three_band_trace_against_independent_scalar_sum(self):
        matrices = fixture()
        for energy in (-.37,.21):
            actual = quadratic_dc_at_energy(*matrices,energy=energy,chemical_potential=.43,gamma=.29)
            expected = explicit_eigenbasis_trace(*matrices,energy,.43,.29)
            self.assertAlmostEqual(float(actual),float(expected),places=11)

    def test_contact_exchange_and_order_mutations_are_detected(self):
        h, a, b, c, bc = fixture()
        gr = retarded_green(h,.21,.43,.29)
        aa = spectral_density(gr)
        correct = explicit_eigenbasis_trace(h,a,b,c,bc,.21,.43,.29)
        mutations = {
            'missing_contact': np.trace(aa@a@(-gr@gr)@(b@gr@c+c@gr@b)).real,
            'missing_exchange': np.trace(aa@a@(-gr@gr)@(b@gr@c+.5*bc)).real,
            'wrong_operator_order': np.trace(aa@(-gr@gr)@a@(b@gr@c+c@gr@b+bc)).real,
        }
        for name,value in mutations.items():
            with self.subTest(mutation=name):
                delta=abs(value-correct)
                threshold=1e-6*max(1.,abs(correct))
                if os.environ.get('QGEOM_OUTPUT_DIR'):
                    path=Path(os.environ['QGEOM_OUTPUT_DIR'])/'contact_exchange_tests.csv'
                    exists=path.exists()
                    with path.open('a',newline='',encoding='utf-8') as stream:
                        writer=csv.DictWriter(stream,fieldnames=['control','reference','mutated','absolute_difference','minimum_detection','passed'])
                        if not exists: writer.writeheader()
                        writer.writerow(dict(control=name,reference=float(correct),mutated=float(value),absolute_difference=float(delta),minimum_detection=float(threshold),passed=bool(delta>threshold)))
                self.assertGreater(delta,threshold)

    def test_equal_inputs_keep_exchange_factor_and_one_contact(self):
        h, a, b, _, bc = fixture()
        actual = quadratic_dc_at_energy(h,a,b,b,bc,energy=.21,chemical_potential=.43,gamma=.29)
        expected = explicit_eigenbasis_trace(h,a,b,b,bc,.21,.43,.29)
        gr = retarded_green(h,.21,.43,.29)
        wrong = np.trace(spectral_density(gr)@a@(-gr@gr)@(b@gr@b+bc)).real
        self.assertAlmostEqual(float(actual),float(expected),places=11)
        self.assertGreater(abs(actual-wrong),1e-6)

    def test_distinct_input_symmetry(self):
        h,a,b,c,bc = fixture()
        kw = dict(energy=.21,chemical_potential=.43,gamma=.29)
        np.testing.assert_allclose(quadratic_dc_at_energy(h,a,b,c,bc,**kw),
                                   quadratic_dc_at_energy(h,a,c,b,bc,**kw),rtol=1e-13,atol=1e-13)

    def test_matrix_spectral_density_is_normalized_lorentzian(self):
        h = fixture()[0]
        energy,mu,gamma=.21,.43,.29
        gr=retarded_green(h,energy,mu,gamma)
        values,u=np.linalg.eigh(h)
        expected=(u*(gamma/(np.pi*((energy+mu-values)**2+gamma**2))))@u.conj().T
        np.testing.assert_allclose(spectral_density(gr),expected,rtol=1e-12,atol=1e-12)
        literal=-np.pi*(gr-gr.conj().T)/(2j)
        np.testing.assert_allclose(literal,np.pi**2*expected,rtol=1e-12,atol=1e-12)

    def test_parameter_and_vertex_guards(self):
        for kwargs in [dict(gamma=0),dict(temperature=-1),dict(gamma=float('nan')),
                       dict(contact_vertex=False),dict(spectral_normalization='literal_main'),
                       dict(backend='geometry'),dict(temperature=.1),dict(output_axis='a')]:
            with self.subTest(kwargs=kwargs),self.assertRaises(ValueError):
                NonlinearDCGreenFunction(**kwargs)
        h,a,b,c,bc=fixture()
        with self.assertRaises(ValueError):
            quadratic_dc_at_energy(h+1j*np.eye(3),a,b,c,bc,energy=0,chemical_potential=0,gamma=.2)
        with self.assertRaises(TypeError):
            NonlinearDCGreenFunction().evaluate_pointwise(object(),SimpleNamespace(k=np.zeros((2,2)),params={}),{})

    def test_pointwise_protocol_shape_and_metadata(self):
        h,a,b,c,bc=fixture()
        class Model:
            def hamiltonian(self,k,params): return np.broadcast_to(h,k.shape[:-1]+h.shape)
            def derivative(self,k,axis,params): return np.broadcast_to([b,a][axis],k.shape[:-1]+h.shape)
            def second_derivative(self,k,j,l,params): return np.broadcast_to(bc,k.shape[:-1]+h.shape)
        obs=NonlinearDCGreenFunction(chemical_potential=.43,gamma=.29)
        state=SimpleNamespace(k=np.zeros((2,4,2)),params={})
        self.assertEqual(obs.evaluate_pointwise(Model(),state,{}).shape,(2,4))
        meta=obs.tensor_metadata()
        self.assertEqual(meta['component'],['y','x','x'])
        self.assertEqual(meta['spectral_normalization'],'unit_integral')
        self.assertTrue(meta['contact_vertex'])
        self.assertEqual(meta['integration_mode'],'delta_energy_at_zero')

    def test_finite_temperature_weight_is_stable(self):
        w=minus_fermi_derivative(np.array([-1000.,0.,1000.]),.1)
        np.testing.assert_array_equal(w,np.array([0.,2.5,0.]))

    def test_raw_module_import_boundary(self):
        import qgeom.observables.nonlinear_dc as raw
        tree=ast.parse(inspect.getsource(raw))
        names=[]
        for node in ast.walk(tree):
            if isinstance(node,ast.ImportFrom): names.append(node.module or '')
            elif isinstance(node,ast.Import): names.extend(a.name for a in node.names)
        self.assertFalse(any(any(x in n for x in ('geometry','discovery','benchmarks')) for n in names),names)


if __name__=='__main__': unittest.main(verbosity=2)
