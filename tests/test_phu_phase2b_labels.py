"""Phase 2b: two-energy models H = eps^C 1 - Delta P and the index-form labels F^{VV}_{ij,h...}, C_n.

Run: python -m unittest discover -s tests -p 'test_phu_*.py' -v
"""
from pathlib import Path
import sys
import unittest
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'studies'/'phu'/'common'))
sys.path.insert(0, str(ROOT/'studies'/'phu'/'intraband_index'))
from two_energy_model import TwoEnergyModel, random_parameters, grid  # noqa: E402
from labels import jet_context, correlator_coefficients, contract  # noqa: E402
import qgeom.observables.intraband_index as ii  # noqa: E402
from qgeom.geometry.projector_jets import projector_jets, energy_jets, multi_indices  # noqa: E402
from qgeom.validation.audits import import_graph, boundary_violations  # noqa: E402


def rel(a, b):
    return float(np.linalg.norm(np.ravel(a-b))/np.linalg.norm(np.ravel(b)))


def model(bands, dimension, seed=5):
    rng = np.random.default_rng(seed)
    return TwoEnergyModel(random_parameters(rng, bands, dimension, 100+seed, 3.0, 0.5, grid_n=16))


class TwoEnergyModels(unittest.TestCase):
    def test_spectrum_and_jets(self):
        for bands, d in ((3, 2), (4, 3)):
            m = model(bands, d)
            k = grid(5, d).reshape(-1, d)
            ctx = jet_context(m, k)
            e = ctx['energies']
            self.assertLess(np.abs(e[:, 0]-m.eps_v(k)).max(), 1e-12)
            self.assertLess(np.abs(e[:, 1:]-m.eps_c(k)[:, None]).max(), 1e-12)
            pj0 = m.projector_jets(k, 4)
            self.assertLess(max(rel(ctx['P'][a], pj0[a]) for a in multi_indices(d, 4)), 1e-12)
            ej = energy_jets(e, np.linalg.eigh(ctx['H'][()])[1], ctx['H'], 0, multi_indices(d, 5))
            scale = max(np.abs(m.eps_v(k, a)).max() for a in multi_indices(d, 5))   # some 3D jets vanish identically
            # order-5 energy recursion: roundoff ~1e-10 of the largest jet
            self.assertLess(max(np.abs(ej[a]-m.eps_v(k, a)).max() for a in multi_indices(d, 5))/scale, 1e-9)


class Labels(unittest.TestCase):
    def test_multivariate_series_matches_directional_series(self):
        for bands, d in ((3, 2), (3, 3)):
            m = model(bands, d, seed=7)
            k = grid(4, d).reshape(-1, d)
            ctx = jet_context(m, k)
            for centred in (True, False):
                x = correlator_coefficients(ctx, centred=centred)
                u = np.linspace(.3, .9, d)
                u /= np.linalg.norm(u)
                series = ii.directional_series(m, k, u, 4, centred)
                for n in range(5):
                    self.assertLess(rel(contract(x[n], u, n), series[n]), 1e-13)

    def test_polarization_recovers_components(self):
        m = model(4, 2, seed=8)
        k = grid(4, 2).reshape(-1, 2)
        x = correlator_coefficients(jet_context(m, k), centred=True)
        dirs = ii.polarization_directions(2, 3)
        t, cond = ii.polarize([ii.directional_series(m, k, u, 3, True)[3] for u in dirs], dirs, 3)
        self.assertLess(rel(t, x[3]), 1e-13)
        self.assertLess(cond, 10)

    def test_centred_parity_and_order_zero(self):
        m = model(3, 3, seed=9)
        k = grid(4, 3).reshape(-1, 3)
        x = correlator_coefficients(jet_context(m, k), centred=True)
        v = np.stack([m.eps_v(k, (a,)) for a in range(3)], -1)
        self.assertLess(rel(x[0][..., 0], v[:, :, None]*v[:, None, :]), 1e-13)
        for n in range(1, 5):
            t = np.swapaxes(x[n], -2, -3)
            scale = np.linalg.norm(x[n])
            if n % 2:
                self.assertLess(np.linalg.norm(x[n].real)/scale, 1e-13)
                self.assertLess(np.linalg.norm(x[n]+t)/scale, 1e-13)
            else:
                self.assertLess(np.linalg.norm(x[n].imag)/scale, 1e-13)
                self.assertLess(np.linalg.norm(x[n]-t)/scale, 1e-13)

    def test_gauge_invariance_with_degenerate_block(self):
        m = model(4, 2, seed=10)
        k = grid(4, 2).reshape(-1, 2)
        ctx = jet_context(m, k)
        rng = np.random.default_rng(0)
        u = np.linalg.eigh(ctx['H'][()])[1]*np.exp(2j*np.pi*rng.random((16, 4)))[:, None, :]
        q, _ = np.linalg.qr(rng.normal(size=(16, 3, 3))+1j*rng.normal(size=(16, 3, 3)))
        u[:, :, 1:] = u[:, :, 1:]@q
        x, y = correlator_coefficients(ctx), correlator_coefficients(jet_context(m, k, vectors=u))
        for n in range(5):
            self.assertLess(rel(y[n], x[n]), 1e-13)

    def test_raw_observable_imports_no_geometry(self):
        graph = import_graph(ROOT/'src'/'qgeom')
        self.assertFalse(any(n.startswith(('qgeom.geometry', 'qgeom.discovery')) for n in graph['qgeom.observables.intraband_index']))
        self.assertEqual(boundary_violations(graph), [])


if __name__ == '__main__':
    unittest.main()
