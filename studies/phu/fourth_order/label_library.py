"""Phase 4a Task G: the B.4 trace library of the pair-resolved label at the order-q² term (rule-generated; no label looked at).

Every term of every Taylor coefficient of F^{νγ}_ij[k, q] = Tr[P^ν[k] ∂_iH[k + q/2] P^γ[k + q] ∂_jH[k + q/2]] is
  (∂^S ε^λ at vertex i) (∂^S′ ε^λ′ at vertex j) Tr[P^ν ∂^T P^λ ∂^B P^γ ∂^T′ P^λ′],
with S + T = {i} + A, S′ + T′ = {j} + C and A + B + C the q-letters (h, l), since ∂^m ∂_iH = Σ_λ Σ (binomial) ∂^a ε^λ ∂^b P^λ.
The denominator (ε^ν − ε^γ[k + q])^{-2} = (ε^ν − ε^γ)^{-2} (1 − r)^{-2}, r = (v^γ_x q^x + ½ ∂_x∂_y ε^γ q^x q^y)/(ε^ν − ε^γ), adds at the
order-q² term:
  (a) F at the order-q² term over (ε^γ − ε^ν)²;
  (b) v^γ_x × F at the order-q¹ term (carrying the other q-letter) over (ε^γ − ε^ν)³;
  (c) ∂_h∂_l ε^γ × F at order q⁰ over (ε^γ − ε^ν)³, and v^γ_h v^γ_l × F at order q⁰ over (ε^γ − ε^ν)⁴.
Bands λ, λ′ run over ν, γ, a third band μ (Σ_{μ∉{ν,γ}}, one tied coefficient) and, for the four-state traces, two distinct
third bands (Σ_{μ∉{ν,γ}} Σ_{λ∉{ν,γ,μ}}). Energies enter as they are (ε^λ, not differences); every column has energy degree
zero and total derivative count 4 (letters i, j, h, l). A column is one (energy monomial, trace) with Re or Im taken,
antisymmetrized in ij and symmetrized in hl like the target (the label's second term is the first with i ↔ j, q → −q, so the
order-q² term is antisymmetric in ij). Powers of 1/(ε^γ − ε^ν) up to 4 appear; no higher power is generated.
"""
from dataclasses import dataclass
import itertools
import sys
import numpy as np
from common import HERE
sys.path.insert(1, str(HERE.parent/'interband'))
from qgeom.geometry import multistate_invariants as mi  # noqa: E402

SYM = dict(n='ν', g='γ', m='μ', l='λ')
BAND_PAIRS = [(a, b) for a in ('n', 'g', 'm') for b in ('n', 'g', 'm')]+[('m', 'l')]
LETTERS = 'ijhl'           # slots 0 = i, 1 = j, 2 = h, 3 = l


@dataclass
class Column:
    name: str
    vi: tuple
    vj: tuple
    word: tuple
    den: tuple          # energy factors of the denominator expansion: ('v', slot) or ('a', (s1, s2)) for ∂∂ε^γ
    power: int
    part: str
    bands: tuple

    @property
    def content(self):
        labels = {'n', 'g'} | set(self.bands)
        return {2: 'two', 3: 'three', 4: 'four'}[len(labels)]


def subsets(slots):
    return [tuple(c) for r in range(len(slots)+1) for c in itertools.combinations(slots, r)]


def assignments(qletters):
    """(A, B, C): distributions of the q-letters over vertex i, the γ projector, vertex j."""
    out = []
    for slots in itertools.product(range(3), repeat=len(qletters)):
        parts = [tuple(q for q, s in zip(qletters, slots) if s == t) for t in range(3)]
        out.append(tuple(parts))
    return out


def generate():
    out = []
    terms = []
    for A, B, C in assignments((2, 3)):
        terms.append(((A, B, C), (), 2))
    for x, y in ((2, 3), (3, 2)):
        for A, B, C in assignments((y,)):
            terms.append(((A, B, C), (('v', x),), 3))
    terms.append((((), (), ()), (('a', (2, 3)),), 3))
    terms.append((((), (), ()), (('v', 2), ('v', 3)), 4))
    seen = set()
    for (A, B, C), den, power in terms:
        Vi, Vj = (0,)+A, (1,)+C
        for S in subsets(Vi):
            T = tuple(s for s in Vi if s not in S)
            for S2 in subsets(Vj):
                T2 = tuple(s for s in Vj if s not in S2)
                for lam, lam2 in BAND_PAIRS:
                    word = (('n', ()), (lam, T), ('g', B), (lam2, T2))
                    key = ((lam, S), (lam2, S2), word, den, power)
                    if key in seen:
                        continue
                    seen.add(key)
                    for part in ('Re', 'Im'):
                        c = Column('', (lam, S), (lam2, S2), word, den, power, part, (lam, lam2))
                        c.name = render(c)
                        out.append(c)
    return out


def render(c):
    e = lambda b, S: (f'ε^{SYM[b]}' if not S else f'∂_{"".join(LETTERS[s] for s in S)}ε^{SYM[b]}')
    f = lambda b, T: (f'P^{SYM[b]}' if not T else f'∂_{"".join(LETTERS[s] for s in T)}P^{SYM[b]}')
    den = ' '.join(f'v^γ_{LETTERS[s]}' if k == 'v' else f'∂_{"".join(LETTERS[t] for t in s)}ε^γ' for k, s in c.den)
    s = f'{e(*c.vi)} {e(*c.vj)}' + (f' {den}' if den else '')
    w = ' '.join(f(b, T) for b, T in c.word)
    pre = 'Σ_{μ∉{ν,γ}} Σ_{λ∉{ν,γ,μ}} ' if 'l' in c.bands else ('Σ_{μ∉{ν,γ}} ' if 'm' in c.bands else '')
    return f'{pre}{s} {c.part}[Tr[{w}]] / (ε^γ − ε^ν)^{c.power}'


def _value(ctx, c, bmap, axes):
    eps = ctx['eps']
    ev = lambda b, S: eps[bmap[b]][tuple(sorted(axes[s] for s in S))]
    expr = [(1, tuple((bmap[b], tuple(sorted(axes[s] for s in T))) for b, T in c.word))]
    w = mi.evaluate(ctx, expr)
    w = w.real if c.part == 'Re' else w.imag
    v = ev(*c.vi)*ev(*c.vj)*w
    for k, s in c.den:
        v = v*(eps[bmap['g']][(axes[s],)] if k == 'v' else eps[bmap['g']][tuple(sorted(axes[t] for t in s))])
    return v/(eps[bmap['g']][()]-eps[bmap['n']][()])**c.power


def value(ctx, c, nu, gamma, axes, order=2, per_band=None):
    """Column value for the pair (ν, γ) at letter axes (i, j, h, l): antisymmetrized in ij (order-q² term), symmetrized in hl.
    per_band (optional): (position, rank) keeps only the summed third band whose rank among the other bands (by energy)
    equals `rank` (universality test with one coefficient per summed band)."""
    others = [m for m in range(ctx['bands']) if m not in (nu, gamma)]
    total = np.zeros(ctx['energies'].shape[:-1])
    i, j, h, l = axes
    for ax, s in (((i, j, h, l), 1), ((j, i, h, l), -1), ((i, j, l, h), 1), ((j, i, l, h), -1)):
        if 'l' in c.bands:
            for r1, m in enumerate(others):
                if per_band is not None and per_band[0] == 'm' and r1 != per_band[1]:
                    continue
                for l2 in others:
                    if l2 != m:
                        total = total+s*_value(ctx, c, dict(n=nu, g=gamma, m=m, l=l2), ax)
        elif 'm' in c.bands:
            for r1, m in enumerate(others):
                if per_band is not None and r1 != per_band[1]:
                    continue
                total = total+s*_value(ctx, c, dict(n=nu, g=gamma, m=m), ax)
        else:
            total = total+s*_value(ctx, c, dict(n=nu, g=gamma), ax)
    return .25*total
