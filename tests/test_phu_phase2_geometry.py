"""Rank-5 form Q_{a,ijkl} (ReQ5, ImQ5), energy jets to fifth order, intraband library (Phase 2).

Run: python -m unittest discover -s tests -p 'test_phu_*.py' -v
"""
from pathlib import Path
import itertools
import sys
import unittest
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'studies'/'phu'/'common'))
from fourier_model import random_model  # noqa: E402
from s2_family import S2Model  # noqa: E402
from qgeom.core.bands import BandState  # noqa: E402
from qgeom.geometry.band_jets import band_jet_geometry  # noqa: E402
from qgeom.geometry.projector_jets import model_jets, projector_jets, energy_jets, multi_indices  # noqa: E402
from qgeom.geometry.hermitian_forms import hermitian_form, form_channel  # noqa: E402
from qgeom.geometry.intraband_library import generate_intraband_library, intraband_context, design_matrix  # noqa: E402

H1 = dict(s=0.85, tx=0.9, ty=1.1, u=0.15, v=-0.1, m=3.35, zx=0.9, zy=0.75, zm=0.2, a=0.16, b=-0.11, c=0.08)
MODELS = {'H1': S2Model(H1), 'Chern': S2Model(dict(H1, m=1.0)), 'CP2': random_model(3, 31), 'CP3': random_model(4, 41)}


def jets_at(model, k, order, phases=None):
    jets = model_jets(model, k, {}, multi_indices(2, order))
    e, u = np.linalg.eigh(jets[()])
    if phases is not None:
        u = u*np.exp(2j*np.pi*phases.uniform(size=e.shape))[..., None, :]
    return jets, e, u


def rel(a, b):
    return float(np.max(np.abs(a-b))/max(np.max(np.abs(b)), 1e-300))


class RankFive(unittest.TestCase):
    def setUp(self):
        self.k = np.random.default_rng(0).uniform(-np.pi, np.pi, (60, 2))

    def test_real_and_imaginary_parts_and_r4_i(self):
        for name, model in MODELS.items():
            jets, e, u = jets_at(model, self.k, 4)
            pj = projector_jets(e, u, jets, 0, multi_indices(2, 4))
            for idx in [(0, 0, 0, 0, 1), (1, 0, 0, 1, 1), (0, 1, 1, 1, 1)]:
                q5 = hermitian_form('Q5', pj, idx)
                half_trace = 0.5*np.trace(pj[(idx[0],)]@pj[tuple(sorted(idx[1:]))], axis1=-2, axis2=-1).real
                with self.subTest(model=name, idx=idx):
                    self.assertLess(rel(hermitian_form('ReQ5', pj, idx), q5.real), 1e-14)
                    self.assertLess(rel(hermitian_form('ImQ5', pj, idx), q5.imag), 1e-14)
                    self.assertLess(rel(hermitian_form('ReQ5', pj, idx), half_trace), 1e-13)        # R.4 (i)

    def test_symmetry_in_ijkl_and_gauge_invariance(self):
        for name, model in MODELS.items():
            jets, e, u = jets_at(model, self.k, 4)
            _, e2, u2 = jets_at(model, self.k, 4, phases=np.random.default_rng(3))
            pj = projector_jets(e, u, jets, 0, multi_indices(2, 4))
            pg = projector_jets(e2, u2, jets, 0, multi_indices(2, 4))
            for form in ('ReQ5', 'ImQ5'):
                ref = hermitian_form(form, pj, (1, 0, 0, 1, 0))
                with self.subTest(model=name, form=form):
                    for perm in set(itertools.permutations((0, 0, 1, 0))):
                        self.assertLess(rel(hermitian_form(form, pj, (1,)+perm), ref), 1e-13)
                    self.assertLess(rel(hermitian_form(form, pg, (1, 0, 0, 1, 0)), ref), 1e-13)

    def test_r4_ii_antisymmetric_part(self):
        """Re[Q_{a,ijkl}] - Re[Q_{i,ajkl}] = d_iLambda_{a,jkl} - d_aLambda_{i,jkl}."""
        for name, model in MODELS.items():
            jets, e, u = jets_at(model, self.k, 5)
            pj = projector_jets(e, u, jets, 0, multi_indices(2, 5))
            for a, i, j, k, l in [(0, 1, 0, 0, 1), (1, 0, 1, 1, 0), (0, 1, 1, 1, 1), (1, 0, 0, 0, 0)]:
                left = hermitian_form('ReQ5', pj, (a, i, j, k, l))-hermitian_form('ReQ5', pj, (i, a, j, k, l))
                right = (hermitian_form('Lambda', pj, (a, j, k, l), (i,))-hermitian_form('Lambda', pj, (i, j, k, l), (a,)))
                with self.subTest(model=name, idx=(a, i, j, k, l)):
                    self.assertLess(rel(left, right), 1e-12)

    def test_channels_are_named_reQ5_and_imQ5(self):
        self.assertEqual(form_channel('ReQ5', 'xxxxy').name, 'ReQ5_x,xxxy')
        self.assertEqual(form_channel('ImQ5', 'yxxyy', 'x').name, 'dx_ImQ5_y,xxyy')
        self.assertEqual(form_channel('ReQ5', 'xxxxy').derivative_order, 5)


class EnergyJets(unittest.TestCase):
    def test_up_to_second_order_match_band_jets(self):
        k = np.random.default_rng(1).uniform(-np.pi, np.pi, (80, 2))
        for name, model in MODELS.items():
            jets, e, u = jets_at(model, k, 2)
            second = np.stack([np.stack([jets[tuple(sorted((i, j)))] for j in (0, 1)], -3) for i in (0, 1)], -4)
            ref = band_jet_geometry(BandState(e, u, (jets[(0,)], jets[(1,)])), second)
            for band in range(e.shape[-1]):
                if np.min(np.abs(np.delete(e, band, axis=-1)-e[..., band, None])) < 1e-6:
                    continue
                eps = energy_jets(e, u, jets, band, multi_indices(2, 2))
                with self.subTest(model=name, band=band):
                    for i in (0, 1):
                        self.assertLess(rel(eps[(i,)], ref['velocities'][..., band, i]), 1e-12)
                        for j in (0, 1):
                            self.assertLess(rel(eps[tuple(sorted((i, j)))], ref['hessians'][..., band, i, j]), 1e-11)

    def test_orders_three_to_five_against_finite_differences(self):
        k = np.random.default_rng(2).uniform(-np.pi, np.pi, (40, 2))
        h = 1e-4
        for name in ('H1', 'Chern'):
            model = MODELS[name]
            jets, e, u = jets_at(model, k, 5)
            eps = energy_jets(e, u, jets, 1, multi_indices(2, 5))
            for index in [(0, 0, 1), (0, 1, 1, 1), (0, 0, 0, 1, 1), (1, 1, 1, 1, 1)]:
                axis, lower = index[-1], index[:-1]
                shift = np.zeros(2)
                shift[axis] = h
                vals = []
                for sign in (1, -1):
                    jp, ep, up = jets_at(model, k+sign*shift, 4)
                    vals.append(energy_jets(ep, up, jp, 1, multi_indices(2, 4))[lower])
                fd = (vals[0]-vals[1])/(2*h)
                with self.subTest(model=name, index=index):
                    self.assertLess(rel(fd, eps[index]), 1e-6)


class Library(unittest.TestCase):
    def test_sizes_and_order_zero_columns(self):
        sizes = {n: len(generate_intraband_library((0, 1)+(0,)*n)) for n in range(5)}
        self.assertEqual(sizes, {0: 8, 1: 20, 2: 53, 3: 127, 4: 287})
        names = [c.name for c in generate_intraband_library((0, 0))]
        self.assertEqual(names, ['Delta*Delta | g_xx', 'Delta*dxdx_epsC | 1', 'Delta*dxdx_Delta | 1',
                                 'dx_epsC*dx_epsC | 1', 'dx_epsC*dx_Delta | 1', 'dx_Delta*dx_Delta | 1'])
        for c in generate_intraband_library((0, 1, 1, 0, 0, 0)):
            self.assertEqual(c.order, 6)
            self.assertTrue(all(len(e.indices) <= 5 for e in c.energy))

    def test_design_matrix_is_finite(self):
        k = np.random.default_rng(4).uniform(-np.pi, np.pi, (30, 2))
        jets, e, u = jets_at(MODELS['H1'], k, 5)
        context = intraband_context(e, u, jets)
        x = design_matrix(generate_intraband_library((0, 1, 0, 0)), context)
        self.assertEqual(x.shape, (30, len(generate_intraband_library((0, 1, 0, 0)))))
        self.assertTrue(np.isfinite(x).all())


if __name__ == '__main__':
    unittest.main()
