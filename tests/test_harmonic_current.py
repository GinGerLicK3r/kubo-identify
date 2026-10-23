"""Physical controls for leading third/fifth electric-field harmonics."""
import unittest
from math import factorial
import numpy as np
from scipy.special import jv
from qgeom.observables.harmonic_current import highest_harmonic_current, lehmann_highest_harmonics
from qgeom.benchmarks.harmonic_models import hamiltonian_jets, hamiltonian_derivative
from qgeom.validation.harmonic_floquet import finite_field_harmonics

MODEL = dict(constant=[0,0,0,2],terms=[dict(harmonic=1,cos=[0,0,0,.2],sin=[0,.5,.2,0]),
                                       dict(harmonic=2,cos=[.03,.1,0,0],sin=[0,0,.08,0])])


class HarmonicCurrentTests(unittest.TestCase):
    def setUp(self):
        self.h = hamiltonian_jets(MODEL,[.37])

    def test_diagonal_contact_exact_all_orders(self):
        jets = np.asarray([np.diag([-2+.2*np.cos(.4+r*np.pi/2),2]) if r==0
                           else np.diag([.2*np.cos(.4+r*np.pi/2),0]) for r in range(7)],dtype=complex)
        result = highest_harmonic_current(jets,.23)
        expected = [-jets[n+1,0,0]/factorial(n) for n in range(6)]
        np.testing.assert_allclose(result['vector_potential_coefficients'],expected,atol=1e-13)
        np.testing.assert_allclose(result['rho'][1:],0,atol=1e-13)

    def test_constant_hamiltonian_zero_response(self):
        h = np.zeros((7,2,2));h[0]=np.diag([-2,2])
        np.testing.assert_allclose(highest_harmonic_current(h,.23)['conductivity'],0,atol=1e-14)

    def test_orbital_and_entrywise_solvers_agree(self):
        a = highest_harmonic_current(self.h,.23)
        np.testing.assert_allclose(a['vector_potential_coefficients'],lehmann_highest_harmonics(self.h,.23),rtol=1e-11,atol=1e-12)

    def test_trace_projector_and_equation_constraints(self):
        a = highest_harmonic_current(self.h,.23)
        for key in ['trace_errors','projector_coefficient_errors','equation_relative_residuals']:
            self.assertLess(float(np.max(a[key])),1e-10,key)

    def test_constant_unitary_covariance(self):
        u = np.asarray([[1,1j],[1j,1]])/np.sqrt(2)
        transformed = np.asarray([u@h@u.conj().T for h in self.h])
        a = highest_harmonic_current(self.h,.23)['conductivity']
        b = highest_harmonic_current(transformed,.23)['conductivity']
        np.testing.assert_allclose(a,b,rtol=1e-10,atol=1e-10)

    def test_energy_origin_and_frequency_conversion(self):
        shifted=self.h.copy();shifted[0]+=3*np.eye(2)
        a=highest_harmonic_current(self.h,.23);b=highest_harmonic_current(shifted,.23)
        np.testing.assert_allclose(a['conductivity'],b['conductivity'],rtol=1e-10,atol=1e-10)
        for n in [1,3,5]:
            self.assertAlmostEqual(a['conductivity'][n-1]*(1j*.23)**n,a['vector_potential_coefficients'][n])

    def test_missing_sixth_derivative_and_resonance_rejected(self):
        with self.assertRaises(ValueError): highest_harmonic_current(self.h[:6],.23)
        with self.assertRaises(ValueError): highest_harmonic_current(self.h,1.)
        with self.assertRaises(ValueError): highest_harmonic_current(self.h,0.)

    def test_model_derivative_independent_difference(self):
        eps=1e-5
        difference=(hamiltonian_derivative(MODEL,[.37+eps])-hamiltonian_derivative(MODEL,[.37-eps]))/(2*eps)
        np.testing.assert_allclose(self.h[1],difference,rtol=1e-8,atol=1e-9)

    def test_current_contacts_are_nontrivial(self):
        a=highest_harmonic_current(self.h,.23)
        self.assertGreater(abs(a['vector_potential_coefficients'][5]-a['current_contact_sectors'][5,0]),1e-6)

    def test_floquet_diagonal_bessel_reference(self):
        h=lambda k:np.diag([-2+.2*np.cos(k[0]),2])
        current=lambda k:np.diag([.2*np.sin(k[0]),0])
        a=.06;k=.4
        ref=finite_field_harmonics(h,current,np.asarray([k]),.23,a,cutoff=7,time_samples=128,harmonics=(1,3,5))
        self.assertTrue(ref['tracking_pass'])
        for n in [1,3,5]:
            expected=.2*np.sin(k+n*np.pi/2)*jv(n,2*a)
            self.assertLess(abs(ref['harmonics'][n]-expected),2e-12)


if __name__=='__main__': unittest.main()
