"""Exact projector jets and Table I Hermitian forms (user's lane, Phase 0).

Run: python -m unittest discover -s tests -p 'test_phu_*.py' -v
"""
import itertools
from pathlib import Path
import unittest
import numpy as np
from qgeom.core.model import ModelMetadata, PointState
from qgeom.geometry import spectral_projector_derivative, quantum_metric_from_projector_derivatives
from qgeom.geometry.projectors import berry_curvature_from_projector_derivatives
from qgeom.geometry.band_jets import band_jet_geometry
from qgeom.core.bands import BandState
from qgeom.geometry.projector_jets import (multi_indices, closure, model_jets, projector_jets,
                                           energy_jets, jet_band_state)
from qgeom.geometry.periodic_fft import periodic_derivative, periodic_projector_jets
from qgeom.geometry.hermitian_forms import hermitian_form, form_channel, projector_order
from qgeom.discovery.grammar import StructureGrammar
from qgeom.validation.audits import import_graph, boundary_violations

ROOT = Path(__file__).resolve().parents[1]
PAIRS = list(itertools.product((0, 1), repeat=2))
TRIPLES = list(itertools.product((0, 1), repeat=3))
QUADS = list(itertools.product((0, 1), repeat=4))
H1 = dict(s=0.85, tx=0.9, ty=1.1, u=0.15, v=-0.1, m=3.35, zx=0.9, zy=0.75, zm=0.2, a=0.16, b=-0.11, c=0.08)


class FourierModel:
    """H(k) = sum_nu M_nu exp(i nu.k) with M_{-nu} = M_nu^dagger; exact jets of any order."""

    def __init__(self, terms):
        self.terms = terms
        nb = terms[0][1].shape[0]
        self.metadata = ModelMetadata(2, ((-np.pi, np.pi), (-np.pi, np.pi)), {}, nb)

    def hamiltonian_jet(self, k, axes, params):
        k = np.asarray(k)
        out = np.zeros(k.shape[:-1]+self.terms[0][1].shape, dtype=complex)
        for nu, matrix in self.terms:
            factor = np.prod([1j*nu[a] for a in axes]) if axes else 1.
            if factor != 0:
                out = out+(factor*np.exp(1j*(k[..., 0]*nu[0]+k[..., 1]*nu[1])))[..., None, None]*matrix
        return out

    def hamiltonian(self, k, params):
        return self.hamiltonian_jet(k, (), params)

    def derivative(self, k, axis, params):
        return self.hamiltonian_jet(k, (axis,), params)


def _hermitian_terms(pairs):
    terms = {}
    for nu, matrix in pairs:
        terms[nu] = terms.get(nu, 0)+matrix
        if any(nu):
            minus = (-nu[0], -nu[1])
            terms[minus] = terms.get(minus, 0)+matrix.conj().T
    return [(np.array(nu), m) for nu, m in terms.items()]


def q1_family(p):
    """The Q1 S2 family (docs/PHYSICS.md) written as Fourier terms."""
    i2, sx = np.eye(2), np.array([[0, 1], [1, 0]], complex)
    sy, sz = np.array([[0, -1j], [1j, 0]]), np.diag([1., -1.]).astype(complex)
    sin = lambda c, nu, m: (nu, c*m/2j)          # sin = (e^{i}-e^{-i})/(2i); conjugate added below
    cos = lambda c, nu, m: (nu, c*m/2)
    s = p['s']
    pairs = [sin(p['a'], (1, 0), i2), sin(p['b'], (0, 1), i2), sin(p['c'], (1, 1), i2),
             sin(s*p['tx'], (1, 0), sx), sin(s*p['u'], (1, 1), sx),
             sin(s*p['ty'], (0, 1), sy), sin(s*p['v'], (1, -1), sy),
             cos(s*p['zx'], (1, 0), sz), cos(s*p['zy'], (0, 1), sz), cos(s*p['zm'], (1, 1), sz),
             ((0, 0), s*p['m']*sz)]
    return FourierModel(_hermitian_terms(pairs))


def random_model(nb, seed):
    rng = np.random.default_rng(seed)
    pairs = [((0, 0), np.diag(np.linspace(-2.5, 2.5, nb)).astype(complex))]
    for nu in ((1, 0), (0, 1), (1, 1), (1, -1), (2, 0), (0, 2)):
        a = (rng.normal(size=(nb, nb))+1j*rng.normal(size=(nb, nb)))*0.35/(1+abs(nu[0])+abs(nu[1]))
        pairs.append((nu, a))
    terms = _hermitian_terms(pairs)
    terms = [(nu, (m+m.conj().T)/2) if not nu.any() else (nu, m) for nu, m in terms]
    return FourierModel(terms)


def grid(n):
    points = -np.pi+2*np.pi*np.arange(n)/n
    x, y = np.meshgrid(points, points, indexing='ij')
    return np.stack((x, y), axis=-1)


def exact(model, k, order, band=0):
    jets = model_jets(model, k, {}, multi_indices(2, order))
    e, u = np.linalg.eigh(jets[()])
    return projector_jets(e, u, jets, band, multi_indices(2, order)), (e, u, jets)


def scale_error(value, reference):
    return float(np.max(np.abs(value-reference))/max(np.max(np.abs(reference)), 1e-300))


MODELS = [('Q1-H1', q1_family(H1)), ('Q1-Chern', q1_family(dict(H1, m=1.0))),
          ('3-band', random_model(3, 10)), ('4-band', random_model(4, 11))]


class ProjectorJets(unittest.TestCase):
    def setUp(self):
        self.k = np.random.default_rng(1).uniform(-np.pi, np.pi, size=(40, 2))

    def test_projector_identities_every_order(self):
        for name, model in MODELS:
            jets, (e, u, h) = exact(model, self.k, 4)
            p = jets[()]
            for index in multi_indices(2, 4):
                # d^I (P^2 - P) = 0 and d^I [H, P] = 0 by the Leibniz rule.
                idem = sum(jets[a]@jets[b] for a, b in _all_splits(index))-jets[index]
                comm = sum(h[a]@jets[b]-jets[b]@h[a] for a, b in _all_splits(index))
                scale = np.max(np.abs(jets[index]))
                with self.subTest(model=name, index=index):
                    self.assertLess(np.max(np.abs(idem))/scale, 1e-12)
                    self.assertLess(np.max(np.abs(comm))/scale/np.max(np.abs(h[()])), 1e-12)
                    self.assertLess(np.max(np.abs(jets[index]-np.swapaxes(jets[index].conj(), -1, -2))), 1e-12*scale)
            self.assertLess(np.max(np.abs(np.trace(p, axis1=-2, axis2=-1)-1)), 1e-13)

    def test_first_order_matches_existing_backend(self):
        for name, model in MODELS:
            jets, (e, u, h) = exact(model, self.k, 1)
            for axis in (0, 1):
                old = spectral_projector_derivative(e, u, h[(axis,)], 0)
                with self.subTest(model=name, axis=axis):
                    self.assertLess(scale_error(jets[(axis,)], old), 1e-13)
            for i, j in PAIRS:
                g_old = quantum_metric_from_projector_derivatives(jets[(i,)], jets[(j,)])
                o_old = berry_curvature_from_projector_derivatives(jets[()], jets[(i,)], jets[(j,)])
                with self.subTest(model=name, ij=(i, j)):
                    self.assertLess(scale_error(hermitian_form('g', jets, (i, j)), g_old), 1e-14)
                    self.assertLess(np.max(np.abs(hermitian_form('Omega', jets, (i, j))-o_old)), 1e-14*max(1, np.max(np.abs(o_old))))

    def test_against_independent_divided_differences(self):
        """Second exact formulation: residues of products of resolvents (contour form)."""
        for name, model in MODELS:
            jets, (e, u, h) = exact(model, self.k, 3)
            for index in multi_indices(2, 3):
                with self.subTest(model=name, index=index):
                    self.assertLess(scale_error(_divided_differences(e, u, h, 0, index), jets[index]), 1e-13)

    def test_energy_jets_match_velocities_and_hessians(self):
        for name, model in MODELS:
            jets = model_jets(model, self.k, {}, multi_indices(2, 2))
            e, u = np.linalg.eigh(jets[()])
            nb = e.shape[-1]
            second = np.stack([np.stack([jets[tuple(sorted((i, j)))] for j in (0, 1)], axis=-3) for i in (0, 1)], axis=-4)
            ref = band_jet_geometry(BandState(e, u, (jets[(0,)], jets[(1,)])), second)
            for band in range(nb):
                if np.min(np.abs(np.delete(e, band, axis=-1)-e[..., band, None])) < 1e-6:
                    continue
                eps = energy_jets(e, u, jets, band, multi_indices(2, 2))
                with self.subTest(model=name, band=band):
                    for i in (0, 1):
                        self.assertLess(scale_error(eps[(i,)], ref['velocities'][..., band, i]), 1e-12)
                        for j in (0, 1):
                            self.assertLess(scale_error(eps[tuple(sorted((i, j)))], ref['hessians'][..., band, i, j]), 1e-11)

    def test_energy_third_derivative_against_fft(self):
        model = q1_family(H1)
        k = grid(64)
        jets = model_jets(model, k, {}, multi_indices(2, 3))
        e, u = np.linalg.eigh(jets[()])
        eps = energy_jets(e, u, jets, 0, multi_indices(2, 3))
        for index in multi_indices(2, 3):
            fft = periodic_derivative(eps[()], (index.count(0), index.count(1)))
            with self.subTest(index=index):
                self.assertLess(scale_error(fft, eps[index]), 1e-9)


def _all_splits(index):
    n = len(index)
    for mask in range(2**n):
        yield (tuple(index[i] for i in range(n) if mask >> i & 1),
               tuple(index[i] for i in range(n) if not mask >> i & 1))


def _divided_differences(e, u, h, band, index):
    """d^I P_n = sum over ordered set partitions of residues of R H_B1 R ... R at E_n."""
    nb = e.shape[-1]
    ud = np.swapaxes(u.conj(), -1, -2)
    total = 0
    positions = list(range(len(index)))
    for blocks_count in range(1, len(index)+1):
        for labels in itertools.product(range(blocks_count), repeat=len(index)):
            if len(set(labels)) != blocks_count:
                continue
            blocks = [tuple(sorted(index[p] for p in positions if labels[p] == b)) for b in range(blocks_count)]
            mats = [ud@h[b]@u for b in blocks]
            for ms in itertools.product(range(nb), repeat=blocks_count+1):
                count = ms.count(band)
                if not count:
                    continue
                x = [1/(e[..., band]-e[..., m]) for m in ms if m != band]
                f = np.prod(x, axis=0) if x else np.ones(e.shape[:-1])
                hsym = np.ones(e.shape[:-1]) if count == 1 else sum(
                    np.prod([x[c] for c in comb], axis=0) for comb in
                    itertools.combinations_with_replacement(range(len(x)), count-1)) if x else 0
                coef = (-1)**(count-1)*f*hsym
                chain = coef
                for j, mat in enumerate(mats):
                    chain = chain*mat[..., ms[j], ms[j+1]]
                outer = u[..., :, ms[0], None]*ud[..., ms[-1], None, :]
                total = total+chain[..., None, None]*outer
    return total


class HermitianForms(unittest.TestCase):
    def setUp(self):
        self.k = np.random.default_rng(2).uniform(-np.pi, np.pi, size=(40, 2))

    def test_real_imaginary_splits(self):
        for name, model in MODELS:
            jets, _ = exact(model, self.k, 3)
            with self.subTest(model=name):
                for i, j in PAIRS:
                    q2 = hermitian_form('Q2', jets, (i, j))
                    self.assertLess(scale_error(q2, hermitian_form('g', jets, (i, j))-0.5j*hermitian_form('Omega', jets, (i, j))), 1e-14)
                for a, i, j in TRIPLES:
                    q3 = hermitian_form('Q3', jets, (a, i, j))
                    self.assertLess(scale_error(q3.real, hermitian_form('Gamma', jets, (a, i, j))), 1e-13)
                    self.assertLess(scale_error(q3.imag, hermitian_form('ImQ3', jets, (a, i, j))), 1e-13)
                for idx in QUADS:
                    q4 = hermitian_form('Q4', jets, idx)
                    split = hermitian_form('Lambda', jets, idx)-0.5j*hermitian_form('Lambda_tilde', jets, idx)
                    self.assertLess(scale_error(q4, split), 1e-13)

    def test_christoffel_from_metric_derivatives(self):
        for name, model in MODELS:
            jets, _ = exact(model, self.k, 2)
            dg = lambda c, a, b: hermitian_form('g', jets, (a, b), (c,))
            for a, i, j in TRIPLES:
                with self.subTest(model=name, aij=(a, i, j)):
                    gamma = hermitian_form('Gamma', jets, (a, i, j))
                    self.assertLess(scale_error(gamma, 0.5*(dg(i, a, j)+dg(j, a, i)-dg(a, i, j))), 1e-13)

    def test_christoffel_against_fft_metric_derivatives(self):
        model = q1_family(dict(H1, m=1.0))
        k = grid(128)
        jets, _ = exact(model, k, 2)
        g = {(a, b): hermitian_form('g', jets, (a, b)) for a, b in PAIRS}
        dg = lambda c, a, b: periodic_derivative(g[(a, b)], (int(c == 0), int(c == 1)))
        for a, i, j in TRIPLES:
            with self.subTest(aij=(a, i, j)):
                self.assertLess(scale_error(0.5*(dg(i, a, j)+dg(j, a, i)-dg(a, i, j)), hermitian_form('Gamma', jets, (a, i, j))), 1e-10)

    def test_h_eq37_and_symplectic_christoffel(self):
        """[H] Eq. (37): Im Q_{a,ij} = T_aij - (1/6)(d_i Omega_aj + d_j Omega_ai)."""
        for name, model in MODELS:
            jets, _ = exact(model, self.k, 2)
            for a, i, j in TRIPLES:
                imq = hermitian_form('ImQ3', jets, (a, i, j))
                t = hermitian_form('T', jets, (a, i, j))
                dom = hermitian_form('Omega', jets, (a, j), (i,))+hermitian_form('Omega', jets, (a, i), (j,))
                with self.subTest(model=name, aij=(a, i, j)):
                    self.assertLess(np.max(np.abs(imq-t+dom/6)), 1e-13*np.max(np.abs(imq)))
                    self.assertLess(np.max(np.abs(hermitian_form('Gamma_tilde', jets, (a, i, j))-2*(imq-t))), 1e-13*np.max(np.abs(imq)))

    def test_skewness_is_cyclic(self):
        jets, _ = exact(MODELS[2][1], self.k, 2)
        for a, i, j in TRIPLES:
            t = hermitian_form('T', jets, (a, i, j))
            for p in ((i, j, a), (j, a, i)):
                self.assertLess(np.max(np.abs(hermitian_form('T', jets, p)-t)), 1e-14)

    def test_gauge_and_basis_invariance(self):
        rng = np.random.default_rng(3)
        for name, model in MODELS:
            jets = model_jets(model, self.k, {}, multi_indices(2, 3))
            e, u = np.linalg.eigh(jets[()])
            nb = e.shape[-1]
            phases = np.exp(2j*np.pi*rng.uniform(size=e.shape))
            w, _ = np.linalg.qr(rng.normal(size=(nb, nb))+1j*rng.normal(size=(nb, nb)))
            rotated = {a: w@m@w.conj().T for a, m in jets.items()}
            base = projector_jets(e, u, jets, 0, multi_indices(2, 3))
            gauged = projector_jets(e, u*phases[..., None, :], jets, 0, multi_indices(2, 3))
            basis = projector_jets(e, w@u, rotated, 0, multi_indices(2, 3))
            for form, idx in (('g', (0, 1)), ('Omega', (0, 1)), ('Gamma', (0, 0, 1)), ('T', (1, 0, 1)),
                              ('Lambda', (0, 1, 1, 0)), ('Lambda_tilde', (1, 0, 0, 1))):
                ref = hermitian_form(form, base, idx)
                with self.subTest(model=name, form=form):
                    self.assertLess(np.max(np.abs(hermitian_form(form, gauged, idx)-ref)), 1e-13*np.max(np.abs(ref)))
                    self.assertLess(np.max(np.abs(hermitian_form(form, basis, idx)-ref)), 1e-12*np.max(np.abs(ref)))

    def test_q1_metric_derivatives_against_analytic_n_vector(self):
        from qgeom.benchmarks.q1_two_band.q1_discovery_geometry import analytic
        k = grid(64)
        jets, _ = exact(q1_family(H1), k, 2)
        ref = analytic(k[..., 0], k[..., 1], dict(H1, case_id='H1'))
        mine = dict(gxx=hermitian_form('g', jets, 'xx'), gxy=hermitian_form('g', jets, 'xy'),
                    dgxy=hermitian_form('g', jets, 'xy', 'x'), dygxx=hermitian_form('g', jets, 'xx', 'y'))
        for key, value in mine.items():
            with self.subTest(feature=key):
                self.assertLess(np.linalg.norm(value-ref[key])/np.linalg.norm(ref[key]), 1e-14)

    def test_q1_adapter_uses_existing_model_protocol(self):
        from qgeom.benchmarks.q1_two_band.models import Q1Model
        params = dict(H1, case_id='H1')
        need = [(0, 0), (0, 1)]
        from_q1 = model_jets(Q1Model(), self.k, params, need)
        from_fourier = model_jets(q1_family(H1), self.k, {}, need)
        for axes in from_q1:
            self.assertLess(np.max(np.abs(from_q1[axes]-from_fourier[axes])), 1e-14)
        with self.assertRaises(ValueError):
            model_jets(Q1Model(), self.k, params, [(0, 0, 1)])

    def test_fft_converges_to_exact(self):
        for name, p in (('H1', H1), ('Chern', dict(H1, m=1.0))):
            errors = []
            for n in (32, 64, 128):
                k = grid(n)
                jets, _ = exact(q1_family(p), k, 2)
                fft = periodic_projector_jets(jets[()], multi_indices(2, 2))
                errors.append(max(scale_error(fft[i], jets[i]) for i in multi_indices(2, 2)))
            with self.subTest(model=name, errors=errors):
                self.assertLess(errors[1], errors[0])
                self.assertLess(errors[-1], 1e-9)

    def test_fft_derivative_of_trigonometric_samples(self):
        n = 16
        k = grid(n)
        f = np.sin(3*k[..., 0])*np.cos(2*k[..., 1])+np.exp(1j*k[..., 1])
        dxdy2 = periodic_derivative(f, (1, 2))
        self.assertLess(np.max(np.abs(dxdy2-(-12*np.cos(3*k[..., 0])*np.cos(2*k[..., 1])))), 1e-12)
        nyquist = np.cos(n//2*k[..., 0])+0j  # odd derivatives of the Nyquist mode are set to zero
        self.assertLess(np.max(np.abs(periodic_derivative(nyquist, (1, 0)))), 1e-12)
        self.assertLess(np.max(np.abs(periodic_derivative(nyquist, (2, 0))+(n//2)**2*nyquist)), 1e-9)

    def test_contour_trapezoid_converges_to_exact(self):
        model = random_model(3, 10)
        jets, (e, u, h) = exact(model, self.k, 2)
        errors = [scale_error(_contour(e, h, 0, (0, 1), nodes), jets[(0, 1)]) for nodes in (8, 16, 64)]
        self.assertLess(errors[1], errors[0])
        self.assertLess(errors[2], 1e-9)

    def test_projector_order_bookkeeping(self):
        self.assertEqual(projector_order('g'), 1)
        self.assertEqual(projector_order('g', (0,)), 2)
        self.assertEqual(projector_order('Gamma_tilde'), 2)
        self.assertEqual(projector_order('Lambda', (0,)), 4)
        self.assertEqual(closure([(1, 0)]), [(0,), (1,), (0, 1)])


def _contour(e, h, band, index, nodes):
    """Trapezoid rule for (1/2 pi i) oint resolvent products, circle of half the nearest gap."""
    from itertools import product
    h0 = h[()]
    nb = e.shape[-1]
    radius = 0.5*np.min(np.abs(np.delete(e, band, axis=-1)-e[..., band, None]), axis=-1)
    total = 0
    for t in range(nodes):
        w = np.exp(2j*np.pi*t/nodes)
        z = e[..., band]+radius*w
        r = np.linalg.inv(z[..., None, None]*np.eye(nb)-h0)
        # ordered set partitions of a 2-index: {ij}, {i}{j}, {j}{i}
        i, j = index
        term = r@h[tuple(sorted(index))]@r+r@h[(i,)]@r@h[(j,)]@r+r@h[(j,)]@r@h[(i,)]@r
        total = total+term*(radius*w/nodes)[..., None, None]
    return total


class ChannelsAndContracts(unittest.TestCase):
    def test_structural_channels_from_band_state(self):
        model = q1_family(H1)
        k = grid(16)
        state = PointState(k, {}, 'demo', 'TRAIN')
        bands = jet_band_state(model, state, dict(bands=(0,), projector_order=3))
        channels = [form_channel('g', 'xy'), form_channel('g', 'xy', 'x'), form_channel('g', 'xx', 'y'),
                    form_channel('T', 'xxy'), form_channel('Gamma_tilde', 'xxy'), form_channel('Lambda', 'xxyy')]
        self.assertEqual([c.name for c in channels], ['g_xy', 'dx_g_xy', 'dy_g_xx', 'T_xxy', 'Gamma_tilde_xxy', 'Lambda_xxyy'])
        self.assertEqual(channels[1].tensor_signature, ('x', 'x', 'y'))
        self.assertEqual([c.derivative_order for c in channels], [2, 3, 3, 3, 3, 4])
        grammar = StructureGrammar(channels, max_derivative_order=4)
        for c in channels:
            value = c.evaluate(bands, {})
            self.assertEqual(value.shape, (16, 16))
            self.assertTrue(np.isrealobj(value) and np.isfinite(value).all())
        self.assertEqual(len(grammar.names), 6)
        with self.assertRaises(ValueError):
            form_channel('Q3', 'xxy')

    def test_input_contracts(self):
        k = np.zeros((3, 2))
        degenerate = FourierModel([(np.zeros(2, int), np.eye(2, dtype=complex))])
        jets = model_jets(degenerate, k, {}, [(0,)])
        e, u = np.linalg.eigh(jets[()])
        with self.assertRaises(ValueError):
            projector_jets(e, u, jets, 0, [(0,)])
        model = q1_family(H1)
        jets = model_jets(model, k, {}, [(0,)])
        e, u = np.linalg.eigh(jets[()])
        with self.assertRaises(KeyError):
            projector_jets(e, u, jets, 0, [(0, 1)])
        bad = dict(jets)
        bad[(0,)] = bad[(0,)]+np.array([[0, 1], [0, 0]])
        with self.assertRaises(ValueError):
            projector_jets(e, u, bad, 0, [(0,)])
        with self.assertRaises(ValueError):
            hermitian_form('g', projector_jets(e, u, jets, 0, [(0,)]), (0, 0, 0))

    def test_import_boundaries_still_hold(self):
        self.assertEqual(boundary_violations(import_graph(ROOT/'src'/'qgeom')), [])


if __name__ == '__main__':
    unittest.main()
