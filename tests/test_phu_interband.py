"""Phase 3b: two-state invariants as trace expressions, H-inserted words, and the interband labels.

Run: python -m unittest discover -s tests -p 'test_phu_*.py' -v
"""
from pathlib import Path
import itertools
import sys
import unittest
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'studies'/'phu'/'common'))
from multiband_model import random_parameters, build, grid  # noqa: E402
from qgeom.geometry.multiband_jets import model_band_jets, random_phases  # noqa: E402
from qgeom.geometry import multistate_forms as ms  # noqa: E402
from qgeom.geometry import multistate_invariants as mi  # noqa: E402
from qgeom.geometry.hermitian_forms import hermitian_form  # noqa: E402


def context(d=3, n=4, seed=3, order=3, grid_n=3, vectors_seed=None):
    model = build(random_parameters(np.random.default_rng(seed), n, d, 1.0*(n-1), 0.25))
    k = grid(grid_n, d).reshape(-1, d)
    ctx = model_band_jets(model, k, order)
    if vectors_seed is not None:
        ctx = model_band_jets(model, k, order, vectors=random_phases(ctx['vectors'], np.random.default_rng(vectors_seed)))
    return ctx


def err(a, b, scale):
    return np.linalg.norm(np.ravel(a)-np.ravel(b))/scale


class TestInvariants(unittest.TestCase):
    def test_matches_multistate_forms_and_single_forms(self):
        ctx = context()
        for c in itertools.product(range(3), repeat=3):
            for name in ('C_ab', 'Torsion_ab'):
                ref = ms.form(ctx, name, (0, 2), c)
                self.assertLess(err(mi.evaluate(ctx, mi.two_state(name, 0, 2, c)), ref, 1+np.linalg.norm(ref)), 1e-13)
            for name in ('Q3', 'Gamma', 'T', 'Gamma_tilde'):
                ref = hermitian_form(name, ctx['P'][1], c)
                self.assertLess(err(mi.evaluate(ctx, mi.single(name, 1, c)), ref, 1+np.linalg.norm(ref)), 1e-13)

    def test_gauge_invariance(self):
        ctx, ctx2 = context(), context(vectors_seed=5)
        for c in itertools.product(range(3), repeat=3):
            exprs = [mi.two_state(nm, 1, 3, c) for nm in ('Xi_ab', 'Gamma_ab', 'Gamma_tilde_ab', 'T_ab', 'Contorsion_ab')]
            exprs += [mi.h_inserted(nm, 1, 3, c) for nm in ('vel_word_P', 'vel_word', 'I9_trace', 'vel_torsion')]
            exprs += [mi.three_state('torsion_resolved', 1, 3, 0, c)]
            for e in exprs:
                a, b = mi.evaluate(ctx, e), mi.evaluate(ctx2, e)
                self.assertLess(err(a, b, 1+np.linalg.norm(b)), 1e-12)

    def test_band_exchange_and_n2_limits(self):
        ctx = context(n=2)
        for c in itertools.product(range(3), repeat=3):
            xi = mi.evaluate(ctx, mi.two_state('Xi_ab', 0, 1, c))
            self.assertLess(err(mi.evaluate(ctx, mi.two_state('Xi_ab', 1, 0, c)), np.conj(xi), 1+np.linalg.norm(xi)), 1e-13)
            self.assertLess(np.abs(mi.evaluate(ctx, mi.two_state('Torsion_ab', 0, 1, c))).max(), 1e-13)
            t = mi.evaluate(ctx, mi.two_state('T_ab', 0, 1, c)).real
            ref = .5*(mi.evaluate(ctx, mi.single('T', 0, c))-mi.evaluate(ctx, mi.single('T', 1, c))).real
            self.assertLess(err(t, ref, 1+np.linalg.norm(ref)), 1e-13)


if __name__ == '__main__':
    unittest.main()
