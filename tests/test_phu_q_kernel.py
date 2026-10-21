"""q-dependent interband kernel labels (user's lane, Phase 1).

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
from s2_family import S2Model, grid, jet  # noqa: E402
import qgeom.observables.q_kernel as qk  # noqa: E402
from qgeom.benchmarks.q1_two_band.q1_discovery_model import matrices  # noqa: E402
from qgeom.benchmarks.q1_two_band.q1_kernel import direct_derivative  # noqa: E402
from qgeom.geometry.projector_jets import model_jets, projector_jets  # noqa: E402
from qgeom.geometry.hermitian_forms import hermitian_form  # noqa: E402
from qgeom.validation.audits import import_graph, boundary_violations  # noqa: E402

DEV = json.loads((ROOT/'configs'/'Q1_2B_T005.json').read_text())['models']
HELD = json.loads((ROOT/'studies'/'phu'/'q1_exact_geometry'/'heldout.json').read_text())['models']


def rel(a, b):
    return float(np.linalg.norm(np.ravel(a-b))/np.linalg.norm(np.ravel(b)))


class S2Family(unittest.TestCase):
    def test_matches_collaborator_matrices(self):
        k = grid(32)
        for p in DEV:
            ref = matrices(k[..., 0], k[..., 1], p)
            for name, axes in (('H', ()), ('Jx', (0,)), ('Jy', (1,)), ('Hxx', (0, 0)), ('Hxy', (0, 1))):
                self.assertLess(np.max(np.abs(jet(k, axes, p)-ref[name])), 1e-14)

    def test_third_derivatives_against_finite_differences(self):
        k = np.random.default_rng(0).uniform(-np.pi, np.pi, size=(50, 2))
        p, h = DEV[2], 1e-4
        for axes in ((0, 0, 0), (0, 0, 1), (0, 1, 1), (1, 1, 1)):
            last = axes[-1]
            shift = np.zeros(2)
            shift[last] = h
            fd = (jet(k+shift, axes[:-1], p)-jet(k-shift, axes[:-1], p))/(2*h)
            self.assertLess(np.max(np.abs(fd-jet(k, axes, p))), 1e-6)


class QKernelLabels(unittest.TestCase):
    def setUp(self):
        self.k = grid(24)
        self.models = [S2Model(p) for p in (DEV[0], DEV[4], HELD[2], HELD[4])]   # H1, H5, X3 (small gap), X5 (Chern)

    def test_two_routes_agree(self):
        for p in DEV:
            m = S2Model(p)
            a = qk.finite_q_coefficients(m, self.k, (1, 0))
            b = qk.taylor_coefficients(m, self.k, (1, 0), order=2)
            with self.subTest(case=p['case_id']):
                self.assertLess(rel(a['KA2'], b['A'][2]), 1e-10)
                self.assertLess(rel(a['KS1'], b['S'][1]), 1e-10)
                self.assertLess(rel(a['KA0'], b['A'][0]), 1e-14)

    def test_zeroth_order_is_minus_berry_curvature(self):
        for m in self.models:
            b = qk.taylor_coefficients(m, self.k, (1, 0), order=0)
            jets = model_jets(m, self.k, {}, [(0,), (1,)])
            e, u = np.linalg.eigh(jets[()])
            omega = hermitian_form('Omega', projector_jets(e, u, jets, 0, [(0,), (1,)]), 'xy')
            self.assertLess(np.max(np.abs(b['A'][0]+omega))/np.max(np.abs(omega)), 1e-12)

    def test_parity_of_literal_kernel(self):
        for m in self.models:
            for t in (0.3, 0.05):
                plus, minus = qk.kernel(m, self.k, (t, 0)), qk.kernel(m, self.k, (-t, 0))
                scale = np.max(np.abs(plus['xy']))
                self.assertLess(np.max(np.abs(plus['A']-minus['A']))/scale, 1e-13)
                self.assertLess(np.max(np.abs(plus['S']+minus['S']))/scale, 1e-13)

    def test_first_order_matches_collaborator_q1_kernel(self):
        for p in DEV:
            m = S2Model(p)
            ref = matrices(self.k[..., 0], self.k[..., 1], p)
            e, u = np.linalg.eigh(ref['H'])
            y = direct_derivative(dict(ref, energies=e, vectors=u))['Y_K']
            b = qk.taylor_coefficients(m, self.k, (1, 0), order=1)
            self.assertLess(rel(b['S'][1], 1j*y), 1e-10)

    def test_gauge_invariance(self):
        rng = np.random.default_rng(5)
        original = np.linalg.eigh

        def gauged(h):
            e, u = original(h)
            return e, u*np.exp(2j*np.pi*rng.uniform(size=e.shape))[..., None, :]
        for m in self.models:
            ref_b = qk.taylor_coefficients(m, self.k, (1, 0), order=2)
            ref_a = qk.kernel(m, self.k, (0.1, 0))
            with patch.object(qk, '_eigensystem', gauged):
                b = qk.taylor_coefficients(m, self.k, (1, 0), order=2)
                a = qk.kernel(m, self.k, (0.1, 0))
            for order in range(3):
                self.assertLess(np.max(np.abs(b['A'][order]-ref_b['A'][order])), 1e-12*np.max(np.abs(ref_b['A'][order]))+1e-300)
            self.assertLess(np.max(np.abs(a['A']-ref_a['A'])), 1e-13*np.max(np.abs(ref_a['A'])))

    def test_finite_q_route_converges(self):
        for m in self.models[:2]:
            a = qk.finite_q_coefficients(m, self.k, (1, 0), steps=(0.04, 0.02, 0.01, 0.005))
            b = qk.taylor_coefficients(m, self.k, (1, 0), order=2)['A'][2]
            errors = [rel(level, b) for level in a['KA2_levels']]
            self.assertLess(errors[1], errors[0])
            self.assertLess(errors[2], errors[1])
            self.assertLess(min(errors), 1e-10)

    def test_direction_and_series_consistency(self):
        """Along y, and along a diagonal, the series matches the literal kernel at small t."""
        m = self.models[0]
        for direction in ((0, 1), (1, 1)):
            b = qk.taylor_coefficients(m, self.k, direction, order=4)
            t = 1e-2
            series = sum(b['xy'][n]*t**n for n in range(5))
            literal = qk.kernel(m, self.k, (t*direction[0], t*direction[1]))['xy']
            self.assertLess(rel(series, literal), 1e-9)

    def test_raw_label_does_not_import_geometry(self):
        graph = import_graph(ROOT/'src'/'qgeom')
        self.assertFalse(any(n.startswith(('qgeom.geometry', 'qgeom.discovery')) for n in graph['qgeom.observables.q_kernel']))
        self.assertEqual(boundary_violations(graph), [])


if __name__ == '__main__':
    unittest.main()
