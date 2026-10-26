"""Phase 3a: per-band jets, multi-state forms, band words and the elementary-relation generator.

Run: python -m unittest discover -s tests -p 'test_phu_*.py' -v
"""
from pathlib import Path
import itertools
import sys
import unittest
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'studies'/'phu'/'common'))
sys.path.insert(0, str(ROOT/'studies'/'phu'/'multistate'))
from multiband_model import random_parameters, build, grid  # noqa: E402
from qgeom.geometry.multiband_jets import model_band_jets, structure_residuals, random_phases  # noqa: E402
from qgeom.geometry import multistate_forms as ms  # noqa: E402
from qgeom.geometry import band_words as bw  # noqa: E402
from qgeom.validation.audits import import_graph, boundary_violations  # noqa: E402
import word_algebra as wa  # noqa: E402


def context(d=2, n=4, seed=7, order=3, grid_n=5):
    p = random_parameters(np.random.default_rng(seed), n, d, 1.2*(n-1), 0.2)
    model = build(p)
    k = grid(grid_n, d).reshape(-1, d)
    return model, k, model_band_jets(model, k, order)


def rel(a, b):
    a, b = np.asarray(a), np.asarray(b)
    return np.linalg.norm(a-b)/max(np.linalg.norm(a), np.linalg.norm(b), 1e-300)


class TestJets(unittest.TestCase):
    def test_algebra_of_all_bands(self):
        _, _, ctx = context(order=4)
        for o, r in structure_residuals(ctx).items():
            scale = max(np.abs(ctx['P'][b][i]).max() for b in range(ctx['bands']) for i in ctx['P'][b] if len(i) == o)
            for key in ('orthogonality', 'completeness', 'spectral'):
                self.assertLess(r[key]/max(scale, 1.), 1e-12, (o, key))


class TestForms(unittest.TestCase):
    def test_gauge_invariance(self):
        model, k, ctx = context()
        ctx2 = model_band_jets(model, k, 3, vectors=random_phases(ctx['vectors'], np.random.default_rng(1)))
        comps = list(itertools.product(range(2), repeat=3))
        for name in ms.TWO_STATE:
            a = [ms.form(ctx, name, (0, 2), c[:ms.RANK[name]]) for c in comps]
            b = [ms.form(ctx2, name, (0, 2), c[:ms.RANK[name]]) for c in comps]
            self.assertLess(rel(a, b), 1e-12, name)
        self.assertLess(rel([ms.triple(ctx, 0, 1, 3, *c) for c in comps], [ms.triple(ctx2, 0, 1, 3, *c) for c in comps]), 1e-12)
        self.assertGreater(rel(ms._connection(ctx, 0, 1, 0), ms._connection(ctx2, 0, 1, 0)), 1e-2)

    def test_torsion_is_antisymmetric_part_of_C(self):
        _, _, ctx = context()
        for c in itertools.product(range(2), repeat=3):
            t = ms.form(ctx, 'Torsion_ab', (1, 3), c)
            self.assertLess(np.abs(t-(ms.form(ctx, 'C_ab', (1, 3), c)-ms.form(ctx, 'C_ab', (1, 3), (c[0], c[2], c[1])))).max(), 1e-12)

    def test_background_identities(self):
        _, _, ctx = context()
        # each identity is compared over all components at once (some components vanish identically)
        c3, c2 = list(itertools.product(range(2), repeat=3)), list(itertools.product(range(2), repeat=2))
        for a, b, l in itertools.permutations(range(4), 3):
            lhs = [ms.band_trace(ctx, ((a, (x,)), (b, (i,)), (l, (j,)))) for x, i, j in c3]
            rhs = [1j*(ms.cycle(ctx, (l, a, b), c)-ms.cycle(ctx, (a, b, l), c)) for c in c3]
            self.assertLess(rel(lhs, rhs), 1e-12)                                                          # B.3.4
            self.assertLess(rel([ms.triple(ctx, a, b, l, *c) for c in c3], [ms.cycle(ctx, (a, b, l), c) for c in c3]), 1e-12)
        for a, b in itertools.permutations(range(4), 2):
            lhs = [ms.band_trace(ctx, ((b, ()), (a, (x,)), (a, (i,)), (b, (j,)))) for x, i, j in c3]
            rhs = [-1j*sum(ms.cycle(ctx, (b, a, m), c) for m in ms.others(ctx, a, b)) for c in c3]
            self.assertLess(rel(lhs, rhs), 1e-12)                                                          # B.3.5
            self.assertLess(rel([ms.energy_weighted_triple(ctx, a, b, *c) for c in c3],
                                [ms.energy_weighted_triple_trace(ctx, a, b, *c) for c in c3]), 1e-12)     # B.3.6
            self.assertLess(rel([ms.form(ctx, 'Q2_ab', (a, b), c) for c in c2], [-ms.cycle(ctx, (b, a), c) for c in c2]), 1e-12)  # B.3.2


class TestWords(unittest.TestCase):
    def test_reverse_is_conjugate(self):
        _, _, ctx = context()
        bands = dict(nu=0, ga=2, mu=3)
        axes = dict(a=0, i=1, j=1)
        for w in bw.enumerate_words(3, 4, ('nu', 'ga', 'mu'))[:200]:
            v = bw.evaluate(ctx, w, bands, axes)
            r = bw.evaluate(ctx, tuple(reversed(w)), bands, axes)
            self.assertLess(np.abs(v-np.conj(r)).max(), 1e-12)

    def test_dropped_words_vanish_or_reduce(self):
        _, _, ctx = context()
        bands = dict(nu=0, ga=1, mu=3)
        for w in [(('nu', ()), ('mu', ('a',)), ('ga', ())), (('nu', ('a',)),), (('nu', ()), ('ga', ()), ('mu', ('a', 'i')))]:
            self.assertTrue(bw.vanishes(w))
            self.assertLess(np.abs(bw.evaluate(ctx, w, bands, dict(a=0, i=1))).max(), 1e-12)

    def test_generated_relations_hold(self):
        _, _, ctx = context(d=3, n=5, grid_n=3)
        F = bw.LABELS[:2]
        keys = wa.library(2, F)
        cols = [bw.Column(k, p, F, tuple(s for s in bw.LABELS[2:] if any(b == s for b, _ in k)))
                for k in keys for p in (('re',) if bw.reverse(k) == k else ('re', 'im'))]
        colkeys = [(c.word, c.part) for c in cols]
        x = []
        for assign in itertools.permutations(range(5), 2):
            for comp in itertools.product(range(3), repeat=2):
                b, a = dict(zip(F, assign)), dict(zip('ai', comp))
                x.append(np.stack([c.values(ctx, b, a) for c in cols], axis=-1))
        x = np.concatenate(x)
        typical = np.median(np.sqrt(np.mean(x*x, axis=0)))
        for row in wa.real_rows(wa.generate(2, F, 5), colkeys):
            v = sum(float(c)*x[:, i] for i, c in row.items())
            self.assertLess(np.sqrt(np.mean(v*v))/typical, 1e-12)


class TestAudit(unittest.TestCase):
    def test_import_boundaries(self):
        self.assertEqual(boundary_violations(import_graph(ROOT/'src'/'qgeom')), [])


if __name__ == '__main__':
    unittest.main()
