"""Phase 2b: index-form libraries for the centred intraband coefficients C_n.

Run: python -m unittest discover -s tests -p 'test_phu_*.py' -v
"""
from pathlib import Path
import itertools
import sys
import unittest
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'studies'/'phu'/'common'))
from two_energy_model import TwoEnergyModel, random_parameters, grid  # noqa: E402
from qgeom.geometry.index_library import generate_index_library, index_context, components  # noqa: E402
from qgeom.geometry.hermitian_forms import hermitian_form  # noqa: E402


def setup(d=3, bands=4, seed=3):
    model = TwoEnergyModel(random_parameters(np.random.default_rng(seed), bands, d, 50+seed, 3.0, 0.5, grid_n=12))
    k = grid(3, d).reshape(-1, d)
    return model, k, index_context(model, k)


def tensor(name, pj, d, rank):
    return np.array([hermitian_form(name, pj, idx) for idx in itertools.product(range(d), repeat=rank)]).reshape((d,)*rank+(-1,))


def symmetrize(t, n, parity):
    perms = list(itertools.permutations(range(2, 2+n)))
    t = sum(np.transpose(t, (0, 1)+p+(2+n,)) for p in perms)/len(perms)
    return (t+np.swapaxes(t, 0, 1))/2 if parity == 'sym' else (t-np.swapaxes(t, 0, 1))/2


class IndexLibrary(unittest.TestCase):
    def test_sizes(self):
        self.assertEqual([len(generate_index_library(n)) for n in range(5)], [6, 13, 69, 142, 517])

    def test_every_label_once(self):
        for n in range(5):
            for c in generate_index_library(n):
                labels = ''.join(''.join(g) for _, gs in c.pattern[0]+c.pattern[1] for g in gs)
                self.assertEqual(sorted(labels), sorted('ij'+'h'*n))

    def test_columns_match_explicit_contractions(self):
        model, k, ctx = setup()
        g, om = tensor('g', ctx['P'], 3, 2), tensor('Omega', ctx['P'], 3, 2)
        v = np.array([model.eps_v(k, (a,)) for a in range(3)])
        cases = [
            (2, 'Delta*Delta | Omega_hi*g_hj [sym]', np.einsum('hip,kjp->ijhkp', om, g)*model.delta(k)**2),
            (3, 'Delta*dh_epsV | Omega_hi*g_hj [anti]', model.delta(k)*np.einsum('hp,kip,ljp->ijhklp', v, om, g)),
        ]
        for n, code, raw in cases:
            column = {c.code: c for c in generate_index_library(n)}[code]
            expected = symmetrize(raw, n, column.parity)
            err = max(np.abs(column.evaluate(ctx, i, j, a)-expected[(i, j)+a]).max() for i, j, a in components(3, n, column.parity))
            self.assertLess(err, 1e-13)

    def test_parity_in_ij(self):
        _, _, ctx = setup(d=2)
        for n in (1, 2):
            for c in generate_index_library(n)[:20]:
                for a in itertools.combinations_with_replacement(range(2), n):
                    sign = 1 if c.parity == 'sym' else -1
                    self.assertLess(np.abs(c.evaluate(ctx, 0, 1, a)-sign*c.evaluate(ctx, 1, 0, a)).max(), 1e-14)

    def test_bianchi_relation_in_c1(self):
        _, _, ctx = setup()
        lib = {c.code: c for c in generate_index_library(1)}
        a, b = lib['Delta*Delta | di_Omega_hj [anti]'], lib['Delta*Delta | dh_Omega_ij [anti]']
        for i, j, alpha in components(3, 1, 'anti'):
            self.assertLess(np.abs(a.evaluate(ctx, i, j, alpha)-.5*b.evaluate(ctx, i, j, alpha)).max(), 1e-12)


if __name__ == '__main__':
    unittest.main()
