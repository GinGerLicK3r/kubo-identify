"""Small correctness checks for the attributed analytic projector-jet port.

Execute only through the project's accounted runner. No response labels, fits,
reserved data, colleague test harness, or additional dependency is needed.
"""
from types import SimpleNamespace
import unittest

import numpy as np

from qgeom.core.bands import BandState
from qgeom.geometry.band_jets import band_jet_geometry
from qgeom.geometry.hermitian_forms import form_channel, hermitian_form
from qgeom.geometry.projector_jets import (
    energy_jets, jet_band_state, model_jets, multi_indices, projector_jets,
)
from qgeom.geometry.projectors import spectral_projector_derivative


def two_band_data():
    """A batched Hermitian jet with complex couplings and mixed derivatives."""
    sx = np.array([[0., 1.], [1., 0.]], complex)
    sy = np.array([[0., -1j], [1j, 0.]], complex)
    sz = np.diag([1., -1.]).astype(complex)
    h = np.stack([1.4*sz + .3*sx + a*sy for a in (-.2, .1, .35)])
    jets = {(): h, (0,): np.broadcast_to(.6*sx + .2*sz, h.shape),
            (1,): np.broadcast_to(.4*sy - .15*sz, h.shape),
            (0, 0): np.broadcast_to(.2*sz, h.shape),
            (0, 1): np.broadcast_to(.07*sx, h.shape),
            (1, 1): np.broadcast_to(-.1*sy, h.shape)}
    e, u = np.linalg.eigh(h)
    return e, u, jets


def rotating_three_band_data(order=5):
    """Exact unitary-orbit derivatives: H(t)=exp(t A) H(0) exp(-t A)."""
    e = np.array([-2., .5, 3.])
    u = np.eye(3, dtype=complex)
    generator = np.array([[0., .2+.05j, -.13j],
                          [-.2+.05j, .03j, .17-.04j],
                          [-.13j, -.17-.04j, -.06j]])  # A^dagger = -A.
    h = np.diag(e).astype(complex)
    p = np.diag([1., 0., 0.]).astype(complex)
    jets, exact = {(): h}, {(): p}
    for n in range(1, order + 1):
        h = generator @ h - h @ generator
        p = generator @ p - p @ generator
        jets[(0,)*n], exact[(0,)*n] = h, p
    return e, u, jets, exact


class HybridGeometryTests(unittest.TestCase):
    def test_low_order_matches_existing_independent_backend(self):
        e, u, jets = two_band_data()
        dd = np.stack([np.stack([jets[tuple(sorted((i, j)))] for j in range(2)], axis=-3)
                       for i in range(2)], axis=-4)
        old = band_jet_geometry(BandState(e, u, (jets[(0,)], jets[(1,)])), dd)
        indices = multi_indices(2, 2)
        for band in range(2):
            pj = projector_jets(e, u, jets, band, indices)
            ej = energy_jets(e, u, jets, band, indices)
            for i in range(2):
                np.testing.assert_allclose(pj[(i,)], old['dprojectors'][..., band, i, :, :], atol=2e-13)
                np.testing.assert_allclose(ej[(i,)], old['velocities'][..., band, i], atol=2e-13)
                for j in range(2):
                    np.testing.assert_allclose(ej[tuple(sorted((i, j)))], old['hessians'][..., band, i, j], atol=2e-13)
                    np.testing.assert_allclose(hermitian_form('g', pj, (i, j)), old['metric'][..., band, i, j], atol=2e-13)
                    np.testing.assert_allclose(hermitian_form('Omega', pj, (i, j)), old['curvature'][..., band, i, j], atol=2e-13)

    def test_fifth_order_against_exact_three_band_unitary_orbit(self):
        e, u, jets, exact = rotating_three_band_data()
        indices = [(0,)*n for n in range(1, 6)]
        actual = projector_jets(e, u, jets, 0, indices)
        energies = energy_jets(e, u, jets, 0, indices)
        for index in indices:
            np.testing.assert_allclose(actual[index], exact[index], rtol=2e-12, atol=2e-13)
            self.assertLess(abs(energies[index]), 2e-12)  # Eigenvalues are constant on the orbit.
        np.testing.assert_allclose(actual[(0,)], spectral_projector_derivative(e, u, jets[(0,)], 0), atol=2e-13)

    def test_phase_invariance_including_higher_forms(self):
        e, u, jets, _ = rotating_three_band_data()
        indices = [(0,)*n for n in range(1, 6)]
        phased = u * np.exp(1j*np.array([.31, -.72, 1.19]))[None, :]
        reference = projector_jets(e, u, jets, 0, indices)
        actual = projector_jets(e, phased, jets, 0, indices)
        for index in [()] + indices:
            np.testing.assert_allclose(actual[index], reference[index], atol=2e-13)
        for name, rank in [('T', 3), ('Lambda', 4), ('Lambda_tilde', 4), ('ReQ5', 5), ('ImQ5', 5)]:
            np.testing.assert_allclose(hermitian_form(name, actual, (0,)*rank),
                                       hermitian_form(name, reference, (0,)*rank), atol=2e-13)

    def test_requested_band_must_be_isolated(self):
        e = np.array([-2., 1., 1.])
        u = np.eye(3, dtype=complex)
        dh = np.array([[0., .2, .1], [.2, 0., .3], [.1, .3, 0.]])
        jets = {(): np.diag(e), (0,): dh}
        # Degeneracy wholly outside the requested band is allowed.
        pj = projector_jets(e, u, jets, 0, [(0,)])
        np.testing.assert_allclose(pj[(0,)], spectral_projector_derivative(e, u, dh, 0), atol=2e-13)
        with self.assertRaisesRegex(ValueError, 'isolated'):
            projector_jets(e, u, jets, 1, [(0,)])

    def test_invalid_spectral_and_jet_inputs_are_rejected(self):
        e, u, jets, _ = rotating_three_band_data(1)
        for band in (-1, 3):
            with self.subTest(band=band), self.assertRaises(ValueError):
                projector_jets(e, u, jets, band, [(0,)])
        for tolerance in (0., -1., float('nan')):
            with self.subTest(tolerance=tolerance), self.assertRaises(ValueError):
                projector_jets(e, u, jets, 0, [(0,)], gap_tol=tolerance)
        with self.assertRaises(ValueError):
            projector_jets(e[:-1], u, jets, 0, [(0,)])
        with self.assertRaises(KeyError):
            projector_jets(e, u, {(): jets[()]}, 0, [(0,)])
        for bad in (np.full((3, 3), np.nan), np.triu(np.ones((3, 3)), 1)):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                projector_jets(e, u, {(): jets[()], (0,): bad}, 0, [(0,)])

    def test_existing_model_and_structural_channel_adapters(self):
        e, _, source_jets, _ = rotating_three_band_data(2)
        model = SimpleNamespace(
            metadata=SimpleNamespace(dimensionality=1, band_count=3),
            hamiltonian=lambda k, params: np.diag(e),
            derivative=lambda k, axis, params: source_jets[(0,)],
            second_derivative=lambda k, axes, params: source_jets[(0, 0)],
        )
        state = SimpleNamespace(k=np.zeros(1), params={})
        jets = model_jets(model, state.k, state.params, [(0, 0)])
        np.testing.assert_equal(jets[(0, 0)], source_jets[(0, 0)])
        with self.assertRaisesRegex(ValueError, 'analytic derivative'):
            model_jets(model, state.k, state.params, [(0, 0, 0)])
        bands = jet_band_state(model, state, {'bands': [0], 'projector_order': 2})
        channel = form_channel('g', ('x', 'x'), band=0)
        self.assertEqual(channel.name, 'g_xx')
        self.assertEqual(channel.derivative_order, 2)
        expected = hermitian_form('g', bands.context['projector_jets'][0], (0, 0))
        np.testing.assert_allclose(channel.evaluate(bands, {}), expected, atol=2e-13)


if __name__ == '__main__':
    unittest.main(verbosity=2)
