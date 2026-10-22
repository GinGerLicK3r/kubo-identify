"""Normal frame of manuscript Eqs. (7)-(9) and the frame-free sums F0-F6 (Phase 1b).

Run: python -m unittest discover -s tests -p 'test_phu_*.py' -v
Embedding checks: the lowest band of random 3x3 and 4x4 Hamiltonians (CP^2, CP^3).
"""
from pathlib import Path
import sys
import unittest
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'studies'/'phu'/'common'))
from fourier_model import random_model  # noqa: E402
from s2_family import S2Model  # noqa: E402
from qgeom.geometry.projector_jets import model_jets, projector_jets, multi_indices  # noqa: E402
import qgeom.geometry.normal_bundle as nb  # noqa: E402

H1 = dict(s=0.85, tx=0.9, ty=1.1, u=0.15, v=-0.1, m=3.35, zx=0.9, zy=0.75, zm=0.2, a=0.16, b=-0.11, c=0.08)
SUMS = ('F1', 'F2', 'F3', 'F4', 'F5', 'F6')


def setup(model, seed=0, points=150, vectors_phase=None):
    k = np.random.default_rng(seed).uniform(-np.pi, np.pi, (points, 2))
    jets = model_jets(model, k, {}, multi_indices(2, 3))
    e, u = np.linalg.eigh(jets[()])
    if vectors_phase is not None:
        u = u*np.exp(2j*np.pi*vectors_phase.uniform(size=e.shape))[..., None, :]
    pj = projector_jets(e, u, jets, 0, multi_indices(2, 3))
    tensors = nb.geometric_tensors(pj, 2)
    ginv, mask, _ = nb.inverse_metric(tensors['g'])
    frame = nb.normal_frame(u, pj)
    return dict(u=u, pj=pj, t=tensors, ginv=ginv, mask=mask, frame=frame, obj=nb.frame_objects(u, pj, frame))


def close(a, b, tol=1e-12):
    scale = max(float(np.max(np.abs(b))), 1e-300)
    return float(np.max(np.abs(a-b)))/scale < tol


EMBEDDINGS = [(3, 31), (3, 32), (4, 41), (4, 42)]


class NormalFrame(unittest.TestCase):
    def test_frame_conditions(self):
        for n, seed in EMBEDDINGS:
            s = setup(random_model(n, seed))
            f, v = s['frame'], s['u'][..., :, 0]
            with self.subTest(n=n, seed=seed):
                self.assertEqual(f.shape[-1], 2*n-4)
                gram = np.einsum('...ma,...mb->...ab', f.conj(), f)
                self.assertLess(np.max(np.abs(gram.real-np.eye(2*n-4))), 1e-13)              # Re[<a'|b'>] = delta
                self.assertLess(np.max(np.abs(np.einsum('...ma,...m->...a', f.conj(), v))), 1e-13)   # <a'|V> = 0
                for b in (0, 1):                                                                # manuscript Eq. (9)
                    tr = np.trace(s['obj']['N']@s['pj'][(b,)][..., None, :, :], axis1=-2, axis2=-1)
                    self.assertLess(np.max(np.abs(tr)), 1e-13)
                self.assertLess(np.max(np.abs(s['obj']['g_tilde']-np.eye(2*n-4))), 1e-13)

    def test_trace_and_inner_product_forms_agree(self):
        s = setup(random_model(4, 41))
        f, v, pj = s['frame'], s['u'][..., :, 0], s['pj']
        for a in (0, 1):
            z = np.einsum('...mf,...mn,...n->...f', f.conj(), pj[(a,)], v)
            self.assertTrue(close(s['obj']['Omega_tilde'][..., a, :], 2*z.imag))
        for i, j in ((0, 0), (0, 1), (1, 1)):
            z = np.einsum('...mf,...mn,...n->...f', f.conj(), pj[(i, j)], v)
            self.assertTrue(close(s['obj']['K'][..., i, j], z.real))
        gram = np.einsum('...ma,...mb->...ab', f.conj(), f)
        self.assertTrue(close(s['obj']['Omega_perp'], -2*gram.imag))

    def test_frame_sums_equal_frame_free_formulas(self):
        for n, seed in EMBEDDINGS:
            s = setup(random_model(n, seed))
            fs = nb.frame_sums(s['frame'], s['obj'])
            ff = nb.frame_free_sums(s['pj'], s['t'], s['ginv'], s['u'])
            for name in SUMS:
                with self.subTest(n=n, seed=seed, sum=name):
                    self.assertTrue(close(fs[name][s['mask']], ff[name][s['mask']], 1e-11))

    def test_sums_invariant_under_gauge_and_frame_rotation(self):
        for n, seed in EMBEDDINGS:
            base = setup(random_model(n, seed))
            ref = nb.frame_sums(base['frame'], base['obj'])
            gauged = setup(random_model(n, seed), vectors_phase=np.random.default_rng(9))
            dim = 2*n-4
            r, _ = np.linalg.qr(np.random.default_rng(seed).normal(size=(dim, dim)))
            # A real O(dim W) rotation of the frame acts on (Re, Im) coordinates as f -> f R.
            rotated_frame = base['frame']@r
            rotated = nb.frame_sums(rotated_frame, nb.frame_objects(base['u'], base['pj'], rotated_frame))
            for name in SUMS:
                g = nb.frame_sums(gauged['frame'], gauged['obj'])[name]
                with self.subTest(n=n, seed=seed, sum=name):
                    self.assertTrue(close(g, ref[name], 1e-11))
                    self.assertTrue(close(rotated[name], ref[name], 1e-11))

    def test_operator_completeness_f0(self):
        rng = np.random.default_rng(4)
        for n, seed in EMBEDDINGS:
            s = setup(random_model(n, seed))
            p = s['pj'][()]
            q = np.eye(n)-p
            raw = rng.normal(size=p.shape)+1j*rng.normal(size=p.shape)
            x = p@raw@q
            x = x+np.swapaxes(x.conj(), -1, -2)                              # Hermitian, PXP = QXQ = 0
            n_ops = s['obj']['N']
            coef = 0.5*np.trace(n_ops@x[..., None, :, :], axis1=-2, axis2=-1).real
            left = np.einsum('...f,...fmn->...mn', coef, n_ops)
            right = nb.tangent_completeness(x, s['pj'], s['ginv'], 2)
            with self.subTest(n=n, seed=seed):
                self.assertTrue(close(left[s['mask']], right[s['mask']], 1e-11))

    def test_block_decomposition(self):
        for n, seed in EMBEDDINGS:
            s = setup(random_model(n, seed))
            f1 = nb.frame_sums(s['frame'], s['obj'])['F1']
            for i, j in ((0, 0), (0, 1), (1, 1)):
                right = nb.block_decomposition(s['pj'], s['t'], s['ginv'], f1, i, j)
                with self.subTest(n=n, ij=(i, j)):
                    self.assertTrue(close(right[s['mask']], s['pj'][(i, j)][s['mask']], 1e-11))

    def test_counter_example_rotated_states_violate_eq9(self):
        """i|a'> satisfies manuscript Eq. (8) but Tr[N_{ia'} d_bP] = Omega_tilde_{ba'} != 0."""
        for n, seed in EMBEDDINGS:
            s = setup(random_model(n, seed))
            rotated = 1j*s['frame']
            n_rot = nb.mixing_operators(s['u'], rotated)
            gram = np.einsum('...ma,...mb->...ab', rotated.conj(), rotated)
            self.assertLess(np.max(np.abs(gram.real-np.eye(2*n-4))), 1e-13)
            self.assertTrue(close(np.einsum('...mf,...nf->...mn', rotated, rotated.conj()),
                                  np.einsum('...mf,...nf->...mn', s['frame'], s['frame'].conj())))
            for b in (0, 1):
                tr = np.trace(n_rot@s['pj'][(b,)][..., None, :, :], axis1=-2, axis2=-1).real
                with self.subTest(n=n, b=b):
                    self.assertTrue(close(tr, s['obj']['Omega_tilde'][..., b, :]))
                    self.assertGreater(np.max(np.abs(tr)), 1e-3)


class TwoBand(unittest.TestCase):
    def test_empty_frame_vanishing_sums_and_b2(self):
        for p in (H1, dict(H1, m=1.0)):
            s = setup(S2Model(p))
            self.assertEqual(s['frame'].shape[-1], 0)
            ff = nb.frame_free_sums(s['pj'], s['t'], s['ginv'], s['u'])
            for name in SUMS:
                scale = {'F1': np.max(np.abs(s['pj'][(0, 0)])), 'F2': np.max(np.abs(s['t']['ImQ3'])),
                         'F3': np.max(np.abs(s['t']['g']))**2, 'F4': np.max(np.abs(s['t']['g'])),
                         'F5': np.max(np.abs(s['t']['g']))**2, 'F6': 1.}[name]
                with self.subTest(sum=name):
                    self.assertLess(np.max(np.abs(ff[name][s['mask']]))/scale, 1e-11)
            for i, j in ((0, 0), (0, 1), (1, 1)):
                right = nb.two_band_block(s['pj'], s['t'], s['ginv'], i, j)
                self.assertTrue(close(right[s['mask']], s['pj'][(i, j)][s['mask']], 1e-11))


if __name__ == '__main__':
    unittest.main()
