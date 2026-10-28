"""Phase 3b Task G: the exact word library of Appendix B.4 for the pair-resolved labels at orders q^0 and q^1.

Every term of every Taylor coefficient of F^{nu gamma}_ij is
  (d^S eps^lambda at vertex i) (d^S' eps^lambda' at vertex j) Tr[P^nu d^T P^lambda d^B P^gamma d^T' P^lambda'],
with S + T = {i} + A, S' + T' = {j} + C and A + B + C the q-indices (here none, or h), since
d^m d_iH = sum_lambda sum (binomial) d^a eps^lambda d^b P^lambda. The denominator adds
1/(eps^gamma - eps^nu)^2 at order q^0 and, at order q^1, also v^gamma_h/(eps^gamma - eps^nu)^3 times the order-q^0 words.
Bands lambda, lambda' run over nu, gamma, a third band mu (summed over mu not in {nu, gamma}, one coefficient), and
for the four-state words two distinct third bands mu != lambda (double sum). A column is one such
(energy monomial, word) with Re or Im taken, (anti)symmetrized in ij like the target (antisymmetric at order q^0,
symmetric at order q^1). Energies enter as they are (eps^lambda, not differences); the label is invariant under a
constant shift, so the fit must find shift-invariant combinations. Built by rule; no label is looked at.
"""
from dataclasses import dataclass
import itertools
import numpy as np
from qgeom.geometry import multistate_invariants as mi

SYM = dict(n='ν', g='γ', m='μ', l='λ')
BAND_PAIRS = [(a, b) for a in ('n', 'g', 'm') for b in ('n', 'g', 'm')]+[('m', 'l')]


@dataclass
class WordColumn:
    name: str
    vi: tuple          # (band, energy slots S) at vertex i
    vj: tuple          # (band, energy slots S') at vertex j
    word: tuple        # ((band, slots), ...) four factors
    vel: bool          # extra factor v^gamma_h (denominator term)
    power: int         # power of 1/(eps^gamma - eps^nu)
    part: str          # 'Re' or 'Im'
    bands: tuple       # (lambda, lambda')

    @property
    def content(self):
        labels = {'n', 'g'} | set(self.bands)
        return {2: 'two', 3: 'three', 4: 'four'}[len(labels)]


def subsets(slots):
    return [tuple(c) for r in range(len(slots)+1) for c in itertools.combinations(slots, r)]


def generate(order):
    """Letters: 0 = i, 1 = j, 2 = h (order q^1)."""
    out = []
    q_assign = [((), (), ())] if order == 0 else [((2,), (), ()), ((), (2,), ()), ((), (), (2,))]
    terms = [(qa, False, 2) for qa in q_assign]           # F terms: two energies over (eps^g - eps^n)^2
    if order == 1:
        terms.append((((), (), ()), True, 3))
    for (A, B, C), vel, power in terms:
        Vi, Vj = (0,)+A, (1,)+C
        for S in subsets(Vi):
            T = tuple(s for s in Vi if s not in S)
            for S2 in subsets(Vj):
                T2 = tuple(s for s in Vj if s not in S2)
                for lam, lam2 in BAND_PAIRS:
                    word = (('n', ()), (lam, T), ('g', B), (lam2, T2))
                    for part in ('Re', 'Im'):
                        c = WordColumn('', (lam, S), (lam2, S2), word, vel, power, part, (lam, lam2))
                        c.name = render(c)
                        out.append(c)
    return out


def render(c):
    L = 'ijh'
    e = lambda b, S: (f'ε^{SYM[b]}' if not S else f'∂_{"".join(L[s] for s in S)}ε^{SYM[b]}')
    f = lambda b, T: (f'P^{SYM[b]}' if not T else f'∂_{"".join(L[s] for s in T)}P^{SYM[b]}')
    s = f'{e(*c.vi)} {e(*c.vj)}' + (' v^γ_h' if c.vel else '')
    w = ' '.join(f(b, T) for b, T in c.word)
    summ = {'m': 'Σ_{μ≠ν,γ} ', 'l': ''}
    pre = 'Σ_{μ≠ν,γ} Σ_{λ≠ν,γ,μ} ' if 'l' in c.bands else ('Σ_{μ≠ν,γ} ' if 'm' in c.bands else '')
    return f'{pre}{s} {c.part}[Tr[{w}]] / (ε^γ − ε^ν)^{c.power}'


def _value(ctx, c, bmap, axes):
    eps = ctx['eps']
    ev = lambda b, S: eps[bmap[b]][tuple(sorted(axes[s] for s in S))]
    expr = [(1, tuple((bmap[b], tuple(sorted(axes[s] for s in T))) for b, T in c.word))]
    w = mi.evaluate(ctx, expr)
    w = w.real if c.part == 'Re' else w.imag
    v = ev(*c.vi)*ev(*c.vj)*w
    if c.vel:
        v = v*eps[bmap['g']][(axes[2],)]
    return v/(eps[bmap['g']][()]-eps[bmap['n']][()])**c.power


def value(ctx, c, nu, gamma, axes, order):
    sign = -1 if order == 0 else 1
    swapped = (axes[1], axes[0])+tuple(axes[2:])
    others = [m for m in range(ctx['bands']) if m not in (nu, gamma)]
    total = np.zeros(ctx['energies'].shape[:-1])
    for ax, s in ((tuple(axes), 1), (swapped, sign)):
        if 'l' in c.bands:
            for m in others:
                for l in others:
                    if l != m:
                        total = total+s*_value(ctx, c, dict(n=nu, g=gamma, m=m, l=l), ax)
        elif 'm' in c.bands:
            for m in others:
                total = total+s*_value(ctx, c, dict(n=nu, g=gamma, m=m), ax)
        else:
            total = total+s*_value(ctx, c, dict(n=nu, g=gamma), ax)
    return .5*total
