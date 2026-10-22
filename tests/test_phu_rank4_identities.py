"""Rank-4 identities verified in Phase 1b (studies/phu/rank4/identities.py), as regression tests.

Run: python -m unittest discover -s tests -p 'test_phu_*.py' -v
Small grids (16 x 16 in 2D, 8^3 in 3D); masked where g^{-1} appears.
"""
from pathlib import Path
import sys
import unittest
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'studies'/'phu'/'rank4'))
from identities import build, rhs_all, components, two_band_t_forms, rank3_components  # noqa: E402
from fourier_model import random_model, qwz_model  # noqa: E402
from s2_family import S2Model  # noqa: E402

H1 = dict(s=0.85, tx=0.9, ty=1.1, u=0.15, v=-0.1, m=3.35, zx=0.9, zy=0.75, zm=0.2, a=0.16, b=-0.11, c=0.08)
TWO_BAND_2D = {'H1': S2Model(H1), 'H1_m1.0_Chern': S2Model(dict(H1, m=1.0)), 'QWZ_m1': qwz_model(1.0)}
TWO_BAND_3D = {'R3D_s301': random_model(2, 301, dimension=3)}
EMBEDDING = {'CP2_s31': random_model(3, 31), 'CP3_s42': random_model(4, 42)}
CACHE = {}


def data(name, model):
    if name not in CACHE:
        t = build(model, 8 if model.metadata.dimensionality == 3 else 16)
        CACHE[name] = (t, rhs_all(t))
    return CACHE[name]


class EveryProjector(unittest.TestCase):
    """Identities that hold for one projector in any CP^{n-1} (two bands and embedding checks)."""

    def each(self):
        return {**TWO_BAND_2D, **TWO_BAND_3D, **EMBEDDING}.items()

    def test_lambda_tilde_identity_i4(self):
        for name, model in self.each():
            t, (rhs, _, _) = data(name, model)
            with self.subTest(model=name):
                self.assertLess(components(t, t['Lt'], rhs['I4'], False)[1], 1e-12)

    def test_lambda_identity_i1_and_antisymmetry(self):
        for name, model in self.each():
            t, (rhs, _, _) = data(name, model)
            lam, dgam = t['Lam'], t['dGam']
            anti = np.max(np.abs((lam-np.einsum('...iajk->...aijk', lam))-(np.einsum('...iajk->...aijk', dgam)-dgam)))
            with self.subTest(model=name):
                self.assertLess(components(t, lam, rhs['I1'], False)[1], 1e-12)
                self.assertLess(anti/np.max(np.abs(lam)), 1e-12)

    def test_derived_forms_l10_l11_and_eq10_with_c(self):
        for name, model in {**TWO_BAND_2D, **EMBEDDING}.items():
            t, (rhs, _, _) = data(name, model)
            with self.subTest(model=name):
                self.assertLess(components(t, t['Lam'], rhs['L10'], True)[1], 1e-11)
                self.assertLess(components(t, t['Lam'], rhs['M10_minus_C'], True)[1], 1e-11)
                self.assertLess(components(t, t['Lt'], rhs['L11'], True)[1], 1e-10)
                self.assertGreater(components(t, t['Lam'], rhs['M10'], True)[1], 1e-2)   # Eq. (10) as printed

    def test_eq11_needs_more_than_c_tilde_for_embedding(self):
        for name, model in EMBEDDING.items():
            t, (rhs, _, ct) = data(name, model)
            with self.subTest(model=name):
                self.assertGreater(components(t, t['Lt'], rhs['M11']+ct, True)[1], 1e-4)


class TwoBand(unittest.TestCase):
    def test_eq11_plus_c_tilde_and_parallel_curvature(self):
        for name, model in TWO_BAND_2D.items():
            t, (rhs, _, ct) = data(name, model)
            m = t['mask']
            nab = (t['dOm']-np.einsum('...cia,...cb->...iab', t['Gup'], t['Om'])-np.einsum('...cib,...ac->...iab', t['Gup'], t['Om']))
            with self.subTest(model=name):
                self.assertLess(components(t, t['Lt'], rhs['M11']+ct, True)[1], 1e-10)
                self.assertGreater(components(t, t['Lt'], rhs['M11'], True)[1], 1e-2)
                self.assertLess(np.linalg.norm(nab[m])/np.linalg.norm(t['dOm'][m]), 1e-12)

    def test_two_band_forms(self):
        for name, model in TWO_BAND_2D.items():
            t, (rhs, _, _) = data(name, model)
            forms = two_band_t_forms(t)
            ratio = forms['R_over_det'][t['mask']]
            with self.subTest(model=name):
                self.assertLess(components(t, t['Lam'], rhs['Q4a'], True)[1], 1e-11)
                self.assertLess(components(t, t['Lt'], rhs['Q4b'], True)[1], 1e-10)
                self.assertLess(rank3_components(t, *forms['Q4c'])[1], 1e-11)
                self.assertLess(components(t, *forms['P1'])[1], 1e-11)                  # full grid, no mask
                self.assertLess(rank3_components(t, *forms['P2'])[1], 1e-11)            # full grid, no mask
                self.assertLess(np.max(np.abs(ratio-4))/4, 1e-6)
                self.assertTrue(np.allclose(t['Om'][..., 0, 1]**2, 4*t['det'], rtol=0, atol=1e-12*np.max(t['det'])))

    def test_two_band_forms_fail_on_embedding_checks(self):
        for name, model in EMBEDDING.items():
            t, (rhs, _, _) = data(name, model)
            forms = two_band_t_forms(t)
            with self.subTest(model=name):
                self.assertGreater(components(t, t['Lt'], rhs['Q4b'], True)[1], 1e-3)
                self.assertGreater(rank3_components(t, *forms['Q4c'])[1], 1e-3)
                self.assertGreater(rank3_components(t, *forms['P2'])[1], 1e-3)

    def test_three_dimensional_two_band_metric_has_rank_two(self):
        t, _ = data('R3D_s301', TWO_BAND_3D['R3D_s301'])
        self.assertFalse(t['mask'].any())
        eig = np.linalg.eigvalsh(t['g'])
        self.assertLess(np.max(np.abs(eig[..., 0]))/np.max(eig), 1e-12)


if __name__ == '__main__':
    unittest.main()
