"""Analytical texture controls independent of fitted optical coefficients."""
from math import factorial
import unittest
import numpy as np
from qgeom.benchmarks.flat_optical_geometry import (
    flat_hamiltonian,flat_current,flat_hamiltonian_jets,projector_geometry_from_jets)

MODEL=dict(theta0=.9,phi0=.2,winding=2,theta_cos=[.12,.04],theta_sin=[.07],
           phi_cos=[.06],phi_sin=[.15,.04,.02])

class FlatOpticalTests(unittest.TestCase):
    def test_direct_and_jets(self):
        for k in [.37,-.83]:
            h=flat_hamiltonian_jets(MODEL,k,1.3)
            np.testing.assert_allclose(h[0],flat_hamiltonian(MODEL,k,1.3),atol=1e-13)
            np.testing.assert_allclose(-h[1],flat_current(MODEL,k,1.3),atol=1e-13)
            for step in [.01,-.01]:
                t=sum(h[j]*step**j/factorial(j) for j in range(7))
                np.testing.assert_allclose(t,flat_hamiltonian(MODEL,k+step,1.3),atol=2e-12,rtol=0)

    def test_projector_recursion_against_flat_identity(self):
        h=flat_hamiltonian_jets(MODEL,.37,1.3)
        actual=projector_geometry_from_jets(h)
        p1,p2,p3=-h[1:4]/1.3
        expected=dict(g=.5*np.trace(p1@p1).real,Q=.5*np.trace(p2@p2).real,
                      R=.5*np.trace(p3@p3).real,gprime=np.trace(p1@p2).real,
                      pseudoscalar=np.trace(p1@p2@p3).imag)
        for name in expected:self.assertAlmostEqual(actual[name],expected[name],places=10)

    def test_constant_basis_and_gap_invariance(self):
        h=flat_hamiltonian_jets(MODEL,.37,1.3)
        u=np.array([[1,1j],[1j,1]])/np.sqrt(2)
        a=projector_geometry_from_jets(h)
        for other in [h*2.1,np.array([u@x@u.conj().T for x in h])]:
            b=projector_geometry_from_jets(other)
            for name in a:self.assertAlmostEqual(a[name],b[name],places=9)

    def test_periodicity_and_constant_gap(self):
        points=np.linspace(-np.pi,np.pi,17)[:,None]
        h=flat_hamiltonian(MODEL,points,1.7)
        np.testing.assert_allclose(np.linalg.eigvalsh(h),np.broadcast_to([-.85,.85],(17,2)),atol=1e-14)
        np.testing.assert_allclose(h,flat_hamiltonian(MODEL,points+2*np.pi,1.7),atol=1e-14)

    def test_invalid_models_rejected(self):
        with self.assertRaises(ValueError):flat_hamiltonian(dict(MODEL,winding=.5),0,1)
        with self.assertRaises(ValueError):flat_hamiltonian(MODEL,0,0)
        with self.assertRaises(ValueError):flat_hamiltonian_jets(MODEL,0,1,7)

if __name__=='__main__':unittest.main()
