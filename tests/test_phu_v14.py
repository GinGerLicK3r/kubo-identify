"""Conventions v14 (2026-11-05): scope of the two-state forms and the rank-4 relations, with exact jets.

Run: python -m unittest tests.test_phu_v14 -v
Data: n = 2, 3, 4, 6 in 2D and 3D, three random momenta each. Brackets follow v14 Section 1 (`cyc`: unit-weight cyclic average
of the enclosed indices). The normal contractions are frame free: with O(X) = P X (1 - P) + (1 - P) X P the off-diagonal part
of d_a d_iP, g_bd Γ^b_ai Γ^d_jk + δ_{b'd'} K^{b'}_ai K^{d'}_jk = ½Tr[O(d_a d_iP) O(d_j d_kP)].
"""
import itertools
import sys
import unittest
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'studies'/'phu'/'common'))
from multiband_model import random_parameters, build, grid  # noqa: E402
from qgeom.geometry.multiband_jets import model_band_jets  # noqa: E402
from qgeom.geometry import dipole_loops as dl, multistate_forms as mf, multistate_invariants as mi  # noqa: E402
from qgeom.geometry.hermitian_forms import hermitian_form as hf  # noqa: E402

CASES = [(n, d) for n in (2, 3, 4, 6) for d in (2, 3)]
TOL = 1e-12
CTX = {}


def context(n, d):
    if (n, d) not in CTX:
        rng = np.random.default_rng(20261105+10*n+d)
        model = build(random_parameters(rng, n, d, 3.0, 0.25))
        CTX[n, d] = model_band_jets(model, rng.uniform(-np.pi, np.pi, (3, d)), 4)
    return CTX[n, d]


def rel(a, b, scale=None):
    """Largest difference relative to the size of the tensor it belongs to (components may vanish)."""
    return float(np.abs(np.asarray(a)-np.asarray(b)).max()/max(scale or 0, np.abs(a).max(), np.abs(b).max(), 1e-300))


def cyc(f, idx):
    """Unit-weight cyclic average of f over the enclosed indices."""
    idx = tuple(idx)
    return sum(f(*(idx[r:]+idx[:r])) for r in range(len(idx)))/len(idx)


def comps(d, r):
    return itertools.product(range(d), repeat=r)


def two(ctx, name, a, b, idx):
    return mi.evaluate(ctx, mi.two_state(name, a, b, idx))


def de(ctx, a, b, i, j):
    """d_i e^{ab}_j, e^{ab}_j = i P^a d_jP^b P^b."""
    pa, pb = ctx['P'][a], ctx['P'][b]
    s = tuple(sorted((i, j)))
    return 1j*(pa[(i,)]@pb[(j,)]@pb[()]+pa[()]@pb[s]@pb[()]+pa[()]@pb[(j,)]@pb[(i,)])


def tr(m):
    return np.trace(m, axis1=-2, axis2=-1)


class Band:
    """Rank-4 relations of one band: every form read from the projector jets."""

    def __init__(self, jets, d):
        self.J, self.d = jets, d
        self.g = lambda i, j, dv=(): hf('g', jets, (i, j), dv)
        self.Om = lambda i, j, dv=(): hf('Omega', jets, (i, j), dv)
        self.T = lambda a, i, j, dv=(): hf('T', jets, (a, i, j), dv)
        self.Ga = lambda a, i, j, dv=(): hf('Gamma', jets, (a, i, j), dv)
        self.Q4 = lambda a, i, j, k: hf('Q4', jets, (a, i, j, k))
        self.P = jets[()]
        self.R = self.P*0+np.eye(self.P.shape[-1])-self.P

    def kurtosis(self, a, i, j, k):
        return cyc(lambda p, q, r, s: self.Q4(p, q, r, s).real, (a, i, j, k))

    def second(self, i, j):
        return self.J[tuple(sorted((i, j)))]

    def off(self, i, j):
        x = self.second(i, j)
        return self.P@x@self.R+self.R@x@self.P

    def oo(self, a, i, j, k):
        """½Tr[O(d_a d_iP) O(d_j d_kP)] = g_bd Γ^b_ai Γ^d_jk + δ_{b'd'} K^{b'}_ai K^{d'}_jk."""
        return .5*tr(self.off(a, i)@self.off(j, k)).real

    def r_table(self, a, i, j, k):
        g, O = self.g, self.Om
        return 2*g(a, i)*g(j, k)+g(i, j)*g(a, k)+g(i, k)*g(a, j)-.25*(O(i, j)*O(k, a)+O(i, k)*O(j, a))

    def r_trace(self, a, i, j, k):
        x = self.second(a, i)
        return .5*tr((self.P@x@self.P+self.R@x@self.R)@self.second(j, k)).real

    def ginv(self):
        d = self.d
        G = np.stack([np.stack([self.g(i, j) for j in range(d)], -1) for i in range(d)], -2)
        return np.linalg.inv(G)

    def normal(self, gi, a, i):
        """Normal part of d_a d_iP (the off-diagonal part minus Γ^h_ai d_hP)."""
        out = self.off(a, i)
        for b, h in comps(self.d, 2):
            out = out-(self.Ga(b, a, i)*gi[..., b, h])[..., None, None]*self.J[(h,)]
        return out


class TwoStateScope(unittest.TestCase):
    def each(self):
        for n, d in CASES:
            yield n, d, context(n, d)

    def test_trace_definitions_for_every_pair(self):
        for n, d, c in self.each():
            for a in range(n):
                with self.subTest(n=n, d=d, band=a):
                    for i, j in comps(d, 2):
                        q = hf('Q2', c['P'][a], (i, j))
                        self.assertLess(rel(mf.form(c, 'Q2_ab', (a, a), (i, j)), q), TOL)
                        self.assertLess(rel(two(c, 'Q2_ab', a, a, (i, j)), q), TOL)
                    for x, i, j in comps(d, 3):
                        q = hf('Q3', c['P'][a], (x, i, j))
                        self.assertLess(rel(mf.form(c, 'C_ab', (a, a), (x, i, j)), q), TOL)
                        self.assertLess(rel(two(c, 'C_ab', a, a, (x, i, j)), q), TOL)

    def test_delta_dipole_identities(self):
        for n, d, c in self.each():
            for a, b in comps(n, 2):
                with self.subTest(n=n, d=d, pair=(a, b)):
                    for i, j in comps(d, 2):
                        dip = tr(mf.e_dip(c, b, a, i)@mf.e_dip(c, a, b, j))
                        rhs = (hf('Q2', c['P'][a], (i, j)) if a == b else 0)-dip
                        self.assertLess(rel(mf.form(c, 'Q2_ab', (a, b), (i, j)), rhs), TOL)
                    for x, i, j in comps(d, 3):
                        dip = tr(mf.e_dip(c, b, a, x)@de(c, a, b, i, j))
                        rhs = (hf('Q3', c['P'][a], (x, i, j)) if a == b else 0)-dip
                        self.assertLess(rel(mf.form(c, 'C_ab', (a, b), (x, i, j)), rhs), TOL)

    def test_dipole_vanishes_for_equal_bands(self):
        for n, d, c in self.each():
            for a in range(n):
                self.assertLess(np.abs(mf.e_dip(c, a, a, 0)).max(), 1e-12)

    def test_completeness_over_all_alpha(self):
        for n, d, c in self.each():
            for b in range(n):
                for i, j in comps(d, 2):
                    s = sum(mf.form(c, 'Q2_ab', (a, b), (i, j)) for a in range(n))
                    scale = np.abs(hf('Q2', c['P'][b], (i, j))).max()
                    self.assertLess(np.abs(s).max(), 1e-12*max(scale, 1))
                    off = sum(mf.form(c, 'Q2_ab', (a, b), (i, j)) for a in range(n) if a != b)
                    self.assertLess(rel(off, -hf('Q2', c['P'][b], (i, j))), TOL)

    def test_compatibility_for_every_pair(self):
        for n, d, c in self.each():
            for a, b in comps(n, 2):
                with self.subTest(n=n, d=d, pair=(a, b)):
                    for x, i, j in comps(d, 3):
                        lhs = mf.form(c, 'Q2_ab', (a, b), (x, j), (i,))
                        rhs = mf.form(c, 'C_ab', (a, b), (x, i, j))+np.conj(mf.form(c, 'C_ab', (a, b), (j, i, x)))
                        self.assertLess(rel(lhs, rhs), TOL)

    def test_decompositions_for_every_pair(self):
        for n, d, c in self.each():
            for a, b in comps(n, 2):
                with self.subTest(n=n, d=d, pair=(a, b)):
                    for x, i, j in comps(d, 3):
                        C = two(c, 'C_ab', a, b, (x, i, j))
                        tor = two(c, 'Torsion_ab', a, b, (x, i, j))
                        self.assertLess(rel(C, two(c, 'Xi_ab', a, b, (x, i, j))+.5*tor), TOL)
                        rhs = (two(c, 'Gamma_ab', a, b, (x, i, j))
                               + 1j*(two(c, 'T_ab', a, b, (x, i, j))+.5*two(c, 'Gamma_tilde_ab', a, b, (x, i, j)))
                               + two(c, 'Contorsion_ab', a, b, (x, i, j)))
                        self.assertLess(rel(C, rhs), TOL)

    def test_equal_bands_reduce_to_the_single_band(self):
        for n, d, c in self.each():
            for a in range(n):
                with self.subTest(n=n, d=d, band=a):
                    for x, i, j in comps(d, 3):
                        scale = np.abs(hf('Q3', c['P'][a], (x, i, j))).max()
                        self.assertLess(np.abs(two(c, 'Torsion_ab', a, a, (x, i, j))).max(), 1e-12*max(scale, 1))
                        self.assertLess(np.abs(two(c, 'Contorsion_ab', a, a, (x, i, j))).max(), 1e-12*max(scale, 1))
                        self.assertLess(rel(two(c, 'T_ab', a, a, (x, i, j)), hf('T', c['P'][a], (x, i, j))), TOL)
                        bianchi = cyc(lambda p, q, r: hf('Omega', c['P'][a], (q, r), (p,)), (x, i, j))
                        self.assertLess(np.abs(bianchi).max(), 1e-11)

    def test_band_exchange_for_distinct_bands(self):
        for n, d, c in self.each():
            for a, b in itertools.permutations(range(n), 2):
                with self.subTest(n=n, d=d, pair=(a, b)):
                    for i, j in comps(d, 2):
                        self.assertLess(rel(mi.evaluate(c, mi.exchanged('Q2_ab', a, b, (i, j))),
                                            two(c, 'Q2_ab', b, a, (i, j))), TOL)
                    for name in ('C_ab', 'Xi_ab', 'Torsion_ab', 'Contorsion_ab'):
                        for x, i, j in comps(d, 3):
                            # scale: the size of C, since 𝒯 and 𝒦 vanish for n = 2 and a ratio of roundoff means nothing
                            self.assertLess(rel(mi.evaluate(c, mi.exchanged(name, a, b, (x, i, j))),
                                                two(c, name, b, a, (x, i, j)), np.abs(two(c, 'C_ab', a, b, (x, i, j))).max()), TOL)

    def test_band_exchange_fails_for_equal_bands_by_order_one(self):
        c = context(3, 2)
        worst = max(rel(np.conj(hf('Q2', c['P'][a], (0, 1))), hf('Q2', c['P'][a], (0, 1))) for a in range(3))
        self.assertGreater(worst, 1e-3)

    def test_connection_sum_rule(self):
        for n, d, c in self.each():
            for b in range(n):
                with self.subTest(n=n, d=d, band=b):
                    for i, h, j in comps(d, 3):
                        rest = [a for a in range(n) if a != b]
                        tri = sum(mf.triple(c, b, a, l, i, h, j) for a in rest for l in range(n) if l not in (a, b))
                        off = sum(mf.form(c, 'C_ab', (a, b), (i, h, j)) for a in rest)
                        q = hf('Q3', c['P'][b], (i, h, j))
                        self.assertLess(rel(-off, q+1j*tri), TOL)
                        full = off+mf.form(c, 'C_ab', (b, b), (i, h, j))
                        self.assertLess(np.abs(full+1j*tri).max(), 1e-12*max(np.abs(q).max(), 1))


class Refusals(unittest.TestCase):
    """Covariant, dipole and band-exchange forms refuse α = β; the projector traces do not."""

    def test_refuse(self):
        c = context(3, 2)
        calls = dict(
            exchanged=lambda: mi.exchanged('C_ab', 1, 1, (0, 0, 1)),
            connection=lambda: mf._connection(c, 1, 1, 0),
            cycle=lambda: mf.cycle(c, (1, 1), (0, 1)),
            cycle_closing=lambda: mf.cycle(c, (1, 2, 1), (0, 1, 0)),
            wilson=lambda: mf.wilson(c, c, 1, 1, 0, 1),
            triple=lambda: mf.triple(c, 0, 0, 1, 0, 1, 0),
            three_state=lambda: mi.three_state('triple', 0, 1, 1, (0, 1, 0)),
            e_op=lambda: dl.e_op(1, 1, 0),
            loop2=lambda: dl.loop2(1, 1, 0, 1),
            A_nab2A=lambda: dl.A_nab2A(1, 1, 0, 0, 1, 1),
            nabA_nabA=lambda: dl.nabA_nabA(1, 1, 0, 0, 1, 1),
            AA_nabA=lambda: dl.AA_nabA(1, 1, 2, 0, 1, 0, 1))
        for name, call in calls.items():
            with self.subTest(name):
                with self.assertRaises(ValueError):
                    call()

    def test_traces_do_not_refuse(self):
        c = context(3, 2)
        self.assertTrue(np.isfinite(two(c, 'C_ab', 1, 1, (0, 0, 1))).all())
        self.assertTrue(np.isfinite(mf.e_dip(c, 1, 1, 0)).all())


class RankFour(unittest.TestCase):
    def each(self):
        for n, d in CASES:
            c = context(n, d)
            for a in range(n):
                yield n, d, a, Band(c['P'][a], d)

    def test_decomposition_of_Q4(self):
        for n, d, band, B in self.each():
            g, T, O = B.g, B.T, B.Om
            with self.subTest(n=n, d=d, band=band):
                for a, i, j, k in comps(d, 4):
                    dg1 = cyc(lambda p, q, r: g(r, a, (p, q)), (i, j, k))
                    dg2 = cyc(lambda p, q, r: g(q, r, (a, p)), (i, j, k))
                    re_rhs = B.kurtosis(a, i, j, k)+.75*(dg1-dg2)
                    dT = cyc(lambda p, q, r, s: T(q, r, s, (p,)), (a, i, j, k))
                    dO = cyc(lambda p, q, r: O(r, a, (p, q)), (i, j, k))
                    gO = cyc(lambda p, q, r: g(p, q)*O(r, a), (i, j, k))
                    im_rhs = 2*dT-T(i, j, k, (a,))+.25*dO-3*gO
                    q = B.Q4(a, i, j, k)
                    self.assertLess(rel(q.real, re_rhs, 1e-2), TOL)
                    self.assertLess(rel(q.imag, im_rhs, 1e-2), TOL)

    def test_named_codes(self):
        for n, d, band, B in self.each():
            with self.subTest(n=n, d=d, band=band):
                for a, i, j, k in comps(d, 4):
                    s = (a, i, j, k)
                    q = B.Q4(*s)
                    self.assertLess(rel(hf('ReQ4', B.J, s), q.real, 1e-2), TOL)
                    self.assertLess(rel(hf('ImQ4', B.J, s), q.imag, 1e-2), TOL)
                    self.assertLess(rel(hf('Lambda', B.J, s), q.real, 1e-2), TOL)
                    self.assertLess(rel(hf('Lambda_tilde', B.J, s), -2*q.imag, 1e-2), TOL)
                    self.assertLess(rel(hf('Kurtosis', B.J, s), B.kurtosis(*s), 1e-2), TOL)
                    self.assertLess(rel(hf('R_amb', B.J, s), B.r_table(*s), 1e-2), TOL)

    def test_single_expressions(self):
        c = context(4, 2)
        for s in comps(2, 4):
            for name in ('ReQ4', 'ImQ4', 'Kurtosis', 'R_amb'):
                self.assertLess(rel(mi.evaluate(c, mi.single(name, 1, s)), hf(name, c['P'][1], s), 1e-2), TOL)

    def test_gauss_form_of_ReQ4(self):
        for n, d, band, B in self.each():
            with self.subTest(n=n, d=d, band=band):
                for a, i, j, k in comps(d, 4):
                    q = B.Q4(a, i, j, k).real
                    dG = B.Ga(a, j, k, (i,))
                    first = dG-.5*tr(B.second(a, i)@B.second(j, k)).real
                    self.assertLess(rel(q, first, 1e-2), TOL)
                    self.assertLess(rel(q, dG-B.oo(a, i, j, k)-B.r_trace(a, i, j, k), 1e-2), TOL)

    def test_kurtosis_is_totally_symmetric_with_its_closed_form(self):
        for n, d, band, B in self.each():
            g = B.g
            with self.subTest(n=n, d=d, band=band):
                for a, i, j, k in comps(d, 4):
                    L = B.kurtosis(a, i, j, k)
                    for p in itertools.permutations((a, i, j, k)):
                        self.assertLess(rel(L, B.kurtosis(*p), 1e-2), TOL)
                    d1 = cyc(lambda p, q, r: g(q, r, (a, p)), (i, j, k))
                    d2 = cyc(lambda p, q, r: g(r, a, (p, q)), (i, j, k))
                    oo = cyc(lambda p, q, r: B.oo(a, p, q, r), (i, j, k))
                    gg = cyc(lambda p, q, r: g(a, p)*g(q, r), (i, j, k))
                    self.assertLess(rel(L, .25*(d1+d2)-oo-4*gg, 1e-2), TOL)

    def test_gauss_equation_with_the_riemann_tensor(self):
        for n, d, band, B in self.each():
            if d > 2*(n-1):
                continue            # the metric of a map into CP^{n-1} is singular: no inverse, no Riemann tensor
            gi = B.ginv()
            N = {(x, y): B.normal(gi, x, y) for x, y in comps(d, 2)}
            kk = lambda a, i, j, k: .5*tr(N[a, i]@N[j, k]).real
            G = lambda b, x, y: B.Ga(b, x, y)
            conn = lambda a, i, j, k: sum(G(b, a, i)*gi[..., b, e]*G(e, j, k) for b, e in comps(d, 2))
            with self.subTest(n=n, d=d, band=band):
                for a, x, i, j in comps(d, 4):
                    k = x
                    riem = B.Ga(a, j, k, (i,))-B.Ga(a, i, k, (j,))-conn(a, i, j, k)+conn(a, j, i, k)
                    rhs = kk(a, i, j, k)-kk(a, j, i, k)+B.r_table(a, i, j, k)-B.r_table(a, j, i, k)
                    self.assertLess(rel(riem, rhs, 1e-2), 1e-10)

    def test_ambient_curvature(self):
        for n, d, band, B in self.each():
            g, O = B.g, B.Om
            with self.subTest(n=n, d=d, band=band):
                for a, i, j, k in comps(d, 4):
                    R = B.r_table
                    self.assertLess(rel(R(a, i, j, k), B.r_trace(a, i, j, k), 1e-2), TOL)
                    curv = (g(a, i)*g(j, k)-g(a, k)*g(j, i)
                            + .25*(O(a, i)*O(j, k)-O(a, k)*O(j, i)+2*O(a, j)*O(i, k)))
                    self.assertLess(rel(R(a, i, j, k)-R(a, k, j, i), curv, 1e-2), TOL)
                    lhs = cyc(lambda p, q, r: R(a, p, q, r), (i, j, k))
                    self.assertLess(rel(lhs, 4*cyc(lambda p, q, r: g(a, p)*g(q, r), (i, j, k)), 1e-2), TOL)
                    if n == 2:
                        self.assertLess(rel(R(a, i, j, k), 4*g(a, i)*g(j, k), 1e-2), TOL)

    def test_span_of_the_single_state_columns_is_unchanged(self):
        """Re and Im of Q_{a,ijk} against Λ_aijk, with ∂∂g, ∂∂Ω, ∂T and products in both lists (Phase 4a L0, single-state part)."""
        for n, d in ((4, 2), (4, 3)):
            rng = np.random.default_rng(20261106+d)
            jets = model_band_jets(build(random_parameters(rng, n, d, 3.0, 0.25)), rng.uniform(-np.pi, np.pi, (150, d)), 4)['P'][1]
            B = Band(jets, d)
            s2 = list(itertools.combinations_with_replacement(range(d), 2))
            a2 = list(itertools.combinations(range(d), 2))
            second = [B.g(*s) for s in s2]+[B.Om(*s) for s in a2]
            common = [B.g(*s, dv) for s in s2 for dv in s2]+[B.Om(*s, dv) for s in a2 for dv in s2]
            common += [B.T(*t, (x,)) for t in itertools.combinations_with_replacement(range(d), 3) for x in range(d)]
            common += [u*v for u, v in itertools.combinations_with_replacement(second, 2)]
            quart = [(a,)+t for a in range(d) for t in itertools.combinations_with_replacement(range(d), 3)]
            old = np.stack(common+[B.Q4(*s).real for s in quart]+[B.Q4(*s).imag for s in quart], 1)
            new = np.stack(common+[B.kurtosis(*s) for s in quart], 1)
            rank = lambda m: int((np.linalg.svd(m/np.linalg.norm(m, axis=0), compute_uv=False) > 1e-10).sum())
            self.assertEqual(rank(old), rank(new))
            self.assertEqual(rank(old), rank(np.hstack([old, new])))


class CompactOrbital(unittest.TestCase):
    """One orbital on sites τ_s with weights p_s: u_s(k) = √p_s exp(i sign k·τ_s), so d^I P is exact. g, Ω and Λ do not depend on
    sign. T is odd under k -> −k: T_aij = sign ⟨δr_aδr_iδr_j⟩, so v14's T_aij = ⟨δr_aδr_iδr_j⟩ is the case sign = +1."""

    def jets(self, d, seed, sign):
        rng = np.random.default_rng(seed)
        tau = rng.normal(size=(5, d))
        p = rng.uniform(.2, 1, 5)
        p /= p.sum()
        tau = tau-p@tau
        u = np.sqrt(p)*np.exp(1j*sign*tau@rng.normal(size=d))
        P = np.outer(u, u.conj())
        diff = 1j*sign*(tau[:, None, :]-tau[None, :, :])
        J = {(): P}
        for r in range(1, 5):
            for I in itertools.combinations_with_replacement(range(d), r):
                J[I] = P*np.prod([diff[..., x] for x in I], axis=0)
        return J, tau, p

    def test_values(self):
        for d, sign in itertools.product((2, 3), (1, -1)):
            J, tau, p = self.jets(d, 40+d, sign)
            mom = lambda *ix: float(sum(w*np.prod(t[list(ix)]) for w, t in zip(p, tau)))
            for i, j in comps(d, 2):
                self.assertLess(abs(hf('g', J, (i, j))-mom(i, j)), 1e-13)
                self.assertLess(abs(hf('Omega', J, (i, j))), 1e-13)
            for a, i, j in comps(d, 3):
                self.assertLess(abs(hf('T', J, (a, i, j))-sign*mom(a, i, j)), 1e-13)
            for a, i, j, k in comps(d, 4):
                gg = cyc(lambda x, y, z: mom(a, x)*mom(y, z), (i, j, k))
                self.assertLess(abs(hf('Kurtosis', J, (a, i, j, k))-(-mom(a, i, j, k)-3*gg)), 1e-13)


class FourthCumulant(unittest.TestCase):
    """∫ ln Tr[P(k) P(k + q)] = −q^i q^j ∫g_ij + (1/12) q^a q^i q^j q^k ∫(−Λ_aijk − 6 g_a(i g_jk)) + order six, grid mean."""

    def test_generating_function(self):
        rng = np.random.default_rng(20261107)
        model = build(random_parameters(rng, 3, 2, 3.0, 0.25))
        N = 96
        k = grid(N, 2).reshape(-1, 2)
        c = model_band_jets(model, k, 4)
        J = c['P'][0]
        B = Band(J, 2)
        gg = lambda a, i, j, l: cyc(lambda x, y, z: B.g(a, x)*B.g(y, z), (i, j, l))
        worst = 0
        for u in (np.array([1., 0.]), np.array([.6, .8])):
            t = .05*np.arange(1, 13)
            F = np.array([np.log(tr(J[()]@model_band_jets(model, k+s*u, 1)['P'][0][()]).real).mean() for s in t])
            coef = np.linalg.lstsq(np.stack([t**(2*m) for m in range(1, 9)], 1), F, rcond=None)[0]
            second = -sum(u[i]*u[j]*B.g(i, j).mean() for i, j in comps(2, 2))
            fourth = sum(u[a]*u[i]*u[j]*u[l]*(-hf('Kurtosis', J, (a, i, j, l))-6*gg(a, i, j, l)).mean()
                         for a, i, j, l in comps(2, 4))/12
            print(f'  direction {u}: order two {coef[0]:.12f} against {second:.12f}; order four {coef[1]:.12f} against {fourth:.12f}'
                  f' (relative {abs(coef[1]-fourth)/abs(fourth):.2e})')
            self.assertLess(abs(coef[0]-second)/abs(second), 1e-8)
            worst = max(worst, abs(coef[1]-fourth)/abs(fourth))
        self.assertLess(worst, 1e-5)

    def test_zone_integrals(self):
        rng = np.random.default_rng(20261108)
        model = build(random_parameters(rng, 3, 2, 3.0, 0.25))
        B = Band(model_band_jets(model, grid(96, 2).reshape(-1, 2), 4)['P'][0], 2)
        for a, i, j, k in comps(2, 4):
            q = B.Q4(a, i, j, k).mean()
            self.assertLess(abs(q.real-B.kurtosis(a, i, j, k).mean()), 1e-9)
            gO = cyc(lambda p, x, r: B.g(p, x)*B.Om(r, a), (i, j, k)).mean()
            self.assertLess(abs(q.imag+3*gO), 1e-9)


if __name__ == '__main__':
    unittest.main()
