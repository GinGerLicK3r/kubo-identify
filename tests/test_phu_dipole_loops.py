"""Phase 4a: dipole loops (geometry/dipole_loops.py) are gauge invariant and satisfy J5, J7 (5-factor form) and J8."""
import itertools
import sys
import unittest
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'studies'/'phu'/'common'))
from multiband_model import random_parameters, build, grid  # noqa: E402
from qgeom.geometry.multiband_jets import model_band_jets, random_phases  # noqa: E402
from qgeom.geometry import dipole_loops as dl, multistate_invariants as mi  # noqa: E402


def context(seed, vectors=None):
    rng = np.random.default_rng(seed)
    p = random_parameters(rng, 4, 2, 3.0, 0.25)
    model = build(p)
    k = grid(4, 2).reshape(-1, 2)
    ctx = model_band_jets(model, k, 3)
    return model, k, ctx


def rel(a, b):
    return np.linalg.norm(a-b)/max(np.linalg.norm(a), np.linalg.norm(b), 1e-300)


class DipoleLoops(unittest.TestCase):
    def setUp(self):
        self.model, self.k, self.ctx = context(20261132)
        self.ctx2 = model_band_jets(self.model, self.k, 3, vectors=random_phases(self.ctx['vectors'], np.random.default_rng(1)))

    def test_gauge(self):
        for expr in (dl.loop2_dd(0, 1, 0, 1, 0, 1), dl.loop2_d_d(1, 2, 0, 1, 1, 0), dl.loop3_d(0, 1, 2, 0, 1, 1, 0),
                     dl.loop4(0, 1, 2, 3, 0, 1, 0, 1)):
            self.assertLess(rel(mi.evaluate(self.ctx2, expr), mi.evaluate(self.ctx, expr)), 1e-13)

    def test_loop4_short_form(self):
        for a, b, l, m in itertools.permutations(range(4), 4):
            self.assertLess(rel(mi.evaluate(self.ctx, dl.loop4_short(a, b, l, m, 0, 1, 1, 0)),
                                mi.evaluate(self.ctx, dl.loop4(a, b, l, m, 0, 1, 1, 0))), 1e-13)

    def test_J5_projector_form(self):
        a, b, i, j = 0, 2, 1, 0
        lhs = dl.evaluate_poly(self.ctx, dl.A_nab2A(a, b, i, 1, 0, j))-dl.evaluate_poly(self.ctx, dl.A_nab2A(a, b, i, 0, 1, j))
        om = mi.evaluate(self.ctx, mi.single('Omega', a, (0, 1)))-mi.evaluate(self.ctx, mi.single('Omega', b, (0, 1)))
        rhs = 1j*om*mi.evaluate(self.ctx, dl.Q_pair(a, b, i, j))
        self.assertLess(np.linalg.norm(lhs-rhs)/np.linalg.norm(dl.evaluate_poly(self.ctx, dl.A_nab2A(a, b, i, 0, 1, j))), 1e-13)

    def test_J8_closed(self):
        a, b, l, x, i, k, w = 0, 1, 2, 0, 1, 0, 1
        lhs = sum(mi.evaluate(self.ctx, dl.loop4(a, b, l, m, x, i, k, w))-mi.evaluate(self.ctx, dl.loop4(a, b, l, m, x, i, w, k))
                  for m in range(4) if m not in (l, a))
        rhs = -1j*(mi.evaluate(self.ctx, dl.loop3_d(a, b, l, x, i, k, w))-mi.evaluate(self.ctx, dl.loop3_d(a, b, l, x, i, w, k)))
        self.assertLess(rel(lhs, rhs), 1e-13)


if __name__ == '__main__':
    unittest.main()
