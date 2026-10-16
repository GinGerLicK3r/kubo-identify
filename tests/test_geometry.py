import unittest
import numpy as np
from kubo_identify import (Hamiltonian, spectral_context, GapError, InputError, Grid,
                           metric, gap, energy, pair_geometry, subspace_geometry)
from kubo_identify.demo import two_band, three_band


class GeometryTests(unittest.TestCase):
    def test_two_band_metric_and_curvature_analytic(self):
        sx = np.array([[0, 1], [1, 0]])
        sy = np.array([[0, -1j], [1j, 0]])
        sz = np.diag([1., -1.])
        model = Hamiltonian("Dirac", lambda k: k[0]*sx+k[1]*sy+1.3*sz, 2,
                            lambda k: np.array([sx, sy]))
        k = np.array([0.2, -0.7])
        c = spectral_context(model, k)
        norm2 = 1.3**2+sum(k*k)
        expected = (np.eye(2)-np.outer(k, k)/norm2)/(4*norm2)
        measured = np.array([[c.qgt(0, i, j).real for j in range(2)] for i in range(2)])
        np.testing.assert_allclose(measured, expected, atol=1e-14)
        self.assertAlmostEqual(-2*c.qgt(0, 0, 1).imag, 1.3/(2*norm2**1.5), places=14)

    def test_constant_basis_rotation_invariance_multiband(self):
        original = three_band()
        rng = np.random.default_rng(7)
        unitary, _ = np.linalg.qr(rng.normal(size=(3, 3))+1j*rng.normal(size=(3, 3)))
        rotated = Hamiltonian("rotated", lambda k: unitary@original.matrix(k)@unitary.conj().T, 2,
                              lambda k: np.asarray([unitary@d@unitary.conj().T for d in original.derivative(k)]))
        for k in ([0.2, 0.7], [-0.4, -1.5]):
            a, b = spectral_context(original, k), spectral_context(rotated, k)
            for i in range(2):
                for j in range(2):
                    np.testing.assert_allclose(a.qgt(0, i, j), b.qgt(0, i, j), atol=1e-14)

    def test_projector_geometry_independent_finite_difference(self):
        model = three_band()
        k, step = np.array([0.37, -0.8]), 1e-5
        def projector(k):
            _, u = np.linalg.eigh(model.matrix(k))
            return np.outer(u[:, 0], u[:, 0].conj())
        p = projector(k)
        derivatives = [(projector(k+step*e)-projector(k-step*e))/(2*step) for e in np.eye(2)]
        spectral = spectral_context(model, k)
        for i in range(2):
            for j in range(2):
                projected = np.trace(p@derivatives[i]@derivatives[j])
                self.assertLess(abs(projected-spectral.qgt(0, i, j)), 1e-10)

    def test_finite_matrix_derivative(self):
        exact = two_band("exact", 1.3, .8, 1.1, .13)
        numerical = Hamiltonian("numerical", exact.matrix, 2)
        k = [.32, -.71]
        np.testing.assert_allclose(numerical.context(k).dh, exact.context(k).dh, atol=2e-11)

    def test_internal_degeneracy_subspace_geometry(self):
        def unitary(t):
            return np.array([[np.cos(t), 0, np.sin(t)], [0, 1, 0], [-np.sin(t), 0, np.cos(t)]])
        model = Hamiltonian("degenerate", lambda k: unitary(k[0])@np.diag([0, 0, 2])@unitary(k[0]).T, 1)
        c = spectral_context(model, [.2])
        with self.assertRaises(GapError):
            c.qgt(0, 0, 0)
        self.assertAlmostEqual(c.subspace_qgt((0, 1), 0, 0).real, 1, places=10)
        self.assertAlmostEqual(subspace_geometry((0, 1), 0, 0)(c).real, 1, places=10)

    def test_invalid_matrices_and_geometry(self):
        invalid = Hamiltonian("bad", lambda k: np.array([[0, 1], [0, 0]]), 1)
        with self.assertRaises(InputError):
            invalid.context([0])
        c = spectral_context(two_band("m", 1.4, 1, 1), [.2, .3])
        for call in (lambda: c.qgt(-1, 0, 0), lambda: c.qgt(0, 2, 0), lambda: c.gap(0, 0),
                     lambda: c.subspace_qgt((0, 0), 0, 0)):
            with self.assertRaises(InputError):
                call()
        with self.assertRaises(InputError):
            pair_geometry(0, 1, 0, 0, part="bad")

    def test_candidate_composition_and_mesh_measure(self):
        c = spectral_context(two_band("m", 1.4, 1, 1), [.2, .3])
        composite = gap(0, 1)**-1 * metric(0, 0, 0) + 2*energy(0)
        self.assertAlmostEqual(composite(c).real, c.qgt(0, 0, 0).real/c.gap(0, 1)+2*c.energies[0])
        self.assertAlmostEqual(sum(Grid.periodic((4, 5)).weights), 1)
        self.assertAlmostEqual(sum(Grid.periodic((4, 5), normalized=False).weights), (2*np.pi)**2)


if __name__ == "__main__":
    unittest.main()
