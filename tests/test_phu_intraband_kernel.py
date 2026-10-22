"""Intraband correlator F^VV and integrand K^VV (Phase 2, raw labels).

Run: python -m unittest discover -s tests -p 'test_phu_*.py' -v
"""
import json
from pathlib import Path
import sys
import unittest
from unittest.mock import patch
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'studies'/'phu'/'common'))
from s2_family import S2Model, grid  # noqa: E402
import qgeom.observables.intraband_kernel as ik  # noqa: E402
import qgeom.observables.q_kernel as qk  # noqa: E402
from qgeom.geometry.projector_jets import model_jets, energy_jets, multi_indices  # noqa: E402
from qgeom.validation.audits import import_graph, boundary_violations  # noqa: E402

DEV = json.loads((ROOT/'configs'/'Q1_2B_T005.json').read_text())['models']
KEYS = ('xx', 'xy', 'yx', 'yy')


def rel(a, b):
    return float(np.linalg.norm(np.ravel(a-b))/np.linalg.norm(np.ravel(b)))


class Correlator(unittest.TestCase):
    def setUp(self):
        self.k = grid(20)
        self.model = S2Model(DEV[0])
        self.b = ik.taylor_coefficients(self.model, self.k, (1, 0), order=4)

    def test_order_zero_is_product_of_velocities(self):
        jets = model_jets(self.model, self.k, {}, multi_indices(2, 1))
        e, u = np.linalg.eigh(jets[()])
        v = energy_jets(e, u, jets, 0, multi_indices(2, 1))
        self.assertLess(rel(self.b['xy'][0], v[(0,)]*v[(1,)]), 1e-13)
        self.assertLess(rel(self.b['xx'][0], v[(0,)]**2), 1e-13)

    def test_hermiticity(self):
        for n in range(5):
            self.assertLess(np.max(np.abs(self.b['xy'][n].conj()-self.b['yx'][n])), 1e-13*np.max(np.abs(self.b['xy'][n])))
        lit = ik.correlator(self.model, self.k, (0.2, -0.1))
        self.assertLess(np.max(np.abs(lit['xy'].conj()-lit['yx'])), 1e-14)

    def test_routes_agree(self):
        for p in DEV:
            m = S2Model(p)
            b = ik.taylor_coefficients(m, self.k, (1, 0), order=4)
            a = ik.finite_q_coefficients(m, self.k, (1, 0), h=0.04, m=6)
            for n, tol in ((0, 1e-11), (1, 1e-10), (2, 1e-10), (3, 1e-7), (4, 1e-6)):
                with self.subTest(case=p['case_id'], n=n):
                    self.assertLess(max(rel(a[key][n], b[key][n]) for key in KEYS), tol)

    def test_series_matches_literal_along_other_directions(self):
        for direction in ((0, 1), (1, 1)):
            b = ik.taylor_coefficients(self.model, self.k, direction, order=4)
            t = 1e-2
            literal = ik.correlator(self.model, self.k, (t*direction[0], t*direction[1]))
            for key in KEYS:
                series = sum(b[key][n]*t**n for n in range(5))
                self.assertLess(rel(series, literal[key]), 1e-10)

    def test_gauge_invariance(self):
        rng = np.random.default_rng(5)
        original = np.linalg.eigh

        def gauged(h):
            e, u = original(h)
            return e, u*np.exp(2j*np.pi*rng.uniform(size=e.shape))[..., None, :]
        with patch.object(qk, '_eigensystem', gauged), patch.object(ik, '_eigensystem', gauged):
            g = ik.taylor_coefficients(self.model, self.k, (1, 0), order=4)
            lit = ik.correlator(self.model, self.k, (0.1, 0))
        for n in range(5):
            self.assertLess(max(rel(g[key][n], self.b[key][n]) for key in KEYS), 1e-12)
        self.assertLess(rel(lit['xy'], ik.correlator(self.model, self.k, (0.1, 0))['xy']), 1e-13)


class IntrabandIntegrand(unittest.TestCase):
    def setUp(self):
        self.k = grid(20)
        self.model = S2Model(DEV[1])
        jets = model_jets(self.model, self.k, {}, multi_indices(2, 1))
        e, u = np.linalg.eigh(jets[()])
        vx = np.abs(energy_jets(e, u, jets, 0, multi_indices(2, 1))[(0,)])
        self.mask = vx > 0.05*np.median(vx)
        self.lau = ik.kernel_laurent_series(self.model, self.k, (1, 0), max_power=2)

    def test_no_q_minus_two_and_parity(self):
        scale = max(np.max(np.abs(self.lau[key][-1][self.mask])) for key in ('xy', 'yy'))
        for key in KEYS:
            self.assertLess(np.max(np.abs(self.lau[key][-2][self.mask])), 1e-12*scale)
        for p in (-1, 1):
            self.assertLess(np.max(np.abs(self.lau['A'][p][self.mask])), 1e-12*scale)
        for p in (0, 2):
            self.assertLess(np.max(np.abs(self.lau['S'][p][self.mask])), 1e-10*np.max(np.abs(self.lau['A'][p][self.mask])))

    def test_longitudinal_q_minus_one_vanishes_transverse_does_not(self):
        yy = np.abs(self.lau['yy'][-1][self.mask])
        self.assertLess(np.max(np.abs(self.lau['xx'][-1][self.mask])), 1e-11*np.max(yy))
        self.assertGreater(np.median(yy), 1e-3)

    def test_laurent_series_matches_literal_kernel(self):
        t = 2e-3
        literal = ik.kernel(self.model, self.k, (t, 0))
        for key in ('S', 'A'):
            series = sum(self.lau[key][p]*t**p for p in range(-2, 3))
            self.assertLess(rel(series[self.mask], literal[key][self.mask]), 1e-6)

    def test_raw_label_does_not_import_geometry(self):
        graph = import_graph(ROOT/'src'/'qgeom')
        self.assertFalse(any(n.startswith(('qgeom.geometry', 'qgeom.discovery')) for n in graph['qgeom.observables.intraband_kernel']))
        self.assertEqual(boundary_violations(graph), [])


if __name__ == '__main__':
    unittest.main()
