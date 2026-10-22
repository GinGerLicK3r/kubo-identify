"""Index-form candidate libraries for the centred intraband coefficients C_n (Phase 2b).

Target: C_n_{ij,h_1...h_n}, with free current indices i, j and n dummy indices h_1..h_n that are summed
against q^{h_1}...q^{h_n} (so the target is symmetric in the h's). A column is

    (energy factor) x (energy factor) x (product of geometric forms),

whose index slots carry exactly the labels {i, j, h, ..., h}: each label appears once, there is no
other contraction and no Levi-Civita symbol. The column is symmetrized over the h's and then
symmetrized (n even) or antisymmetrized (n odd) in ij:

    column_{ij,alpha} = 1/2 (S_h[pattern](i, j) +- S_h[pattern](j, i)),

where S_h averages over the distinct assignments of the q-index multiset alpha to the h slots. Then
sum_{h's} column_{ij,h...} q^h... = 1/2 (pattern(i, j) +- pattern(j, i)) contracted with the q's.

Energy factors (rule R3 of Phase 2 with eps^V in place of eps^C): d^m Delta (m >= 0) and d^m eps^V
(m >= 1), m <= 5; two per column. Geometric forms (no inverse metric, no normal-frame objects, no
two-band relation): g_ab, Omega_ab, T_abc, Lambda_{a,bcd}, Lambda_tilde_{a,bcd}, Re[Q_{a,bcde}],
Im[Q_{a,bcde}], each with any number of extra derivatives, and products, with total index count
n + 2 (one per momentum derivative; no order-1 form exists). Patterns are deduplicated modulo the
symmetries of each factor (derivatives commute; g, T symmetric; Omega antisymmetric; the last 3 or 4
indices of Lambda, Lambda_tilde, Q_{a,bcde} symmetric), permutations of identical factors and the
ij (anti)symmetrization; patterns that vanish identically by these symmetries are dropped.
The generator never looks at labels or fitted results.
"""
from dataclasses import dataclass
import itertools
import numpy as np
from .hermitian_forms import hermitian_form

MAX_ENERGY_ORDER = 5
ENERGY = ('Delta', 'epsV')
# form -> index groups (size, 's' symmetric or 'a' antisymmetric), after the derivative group
FORMS = {'g': ((2, 's'),), 'Omega': ((2, 'a'),), 'T': ((3, 's'),), 'Lambda': ((1, 's'), (3, 's')),
         'Lambda_tilde': ((1, 's'), (3, 's')), 'ReQ5': ((1, 's'), (4, 's')), 'ImQ5': ((1, 's'), (4, 's'))}
BASE = {f: sum(s for s, _ in g) for f, g in FORMS.items()}
DUMMY = 'hklmnp'
PRETTY = dict(g='g', Omega='Ω', T='T', Lambda='Λ', Lambda_tilde='Λ̃', ReQ5='Re[Q', ImQ5='Im[Q')


def groups(factor):
    kind, d = factor
    if kind in ENERGY:
        return ((d, 's'),)
    return (((d, 's'),) if d else ())+FORMS[kind]


def _canon(factors, labels):
    """Canonical labelled pattern and sign, or None if it vanishes (Omega with equal labels)."""
    pos, sign, out = 0, 1, []
    for f in factors:
        gs = []
        for size, sym in groups(f):
            lab = tuple(labels[pos:pos+size])
            pos += size
            if sym == 'a':
                if lab[0] == lab[1]:
                    return None
                if lab[0] > lab[1]:
                    sign, lab = -sign, lab[::-1]
            else:
                lab = tuple(sorted(lab))
            gs.append(lab)
        out.append((f, tuple(gs)))
    energy = tuple(sorted(x for x in out if x[0][0] in ENERGY))
    geometry = tuple(sorted(x for x in out if x[0][0] not in ENERGY))
    return (energy, geometry), sign


def _swap(labels):
    return tuple({'i': 'j', 'j': 'i'}.get(c, c) for c in labels)


def _flat(pattern):
    """Factor list and slot labels of a canonical pattern."""
    factors, labels = [], []
    for f, gs in pattern[0]+pattern[1]:
        factors.append(f)
        for g in gs:
            labels.extend(g)
    return factors, tuple(labels)


@dataclass(frozen=True)
class IndexColumn:
    pattern: tuple        # canonical ((energy factors), (geometric factors)), each (factor, label groups)
    parity: str           # 'sym' (n even) or 'anti' (n odd)

    @property
    def n(self):
        return sum(g.count('h') for _, gs in self.pattern[0]+self.pattern[1] for g in gs)

    def _letters(self):
        """Readable dummy letters: the h's become h, k, l, m in order of appearance."""
        counter = iter(DUMMY)
        return lambda lab: ''.join(next(counter) if c == 'h' else c for c in lab)

    @property
    def name(self):
        """Readable name in the user's notation, e.g. 'Δ v^V_i ∂_h Λ_{j,klm}'."""
        letter = self._letters()
        parts = []
        for (kind, d), gs in self.pattern[0]+self.pattern[1]:
            if kind == 'Delta':
                lab = letter(gs[0])
                parts.append(''.join(f'∂_{c}' for c in lab)+('Δ' if not lab else ' Δ'))
                continue
            if kind == 'epsV':
                lab = letter(gs[0])
                parts.append(''.join(f'∂_{c}' for c in lab[:-1])+(' ' if len(lab) > 1 else '')+f'v^V_{lab[-1]}')
                continue
            der = letter(gs[0]) if d else ''
            rest = [letter(g) for g in (gs[1:] if d else gs)]
            prefix = ''.join(f'∂_{c}' for c in der)+(' ' if der else '')
            if kind in ('g', 'Omega', 'T'):
                parts.append(f'{prefix}{PRETTY[kind]}_{rest[0]}')
            elif kind in ('Lambda', 'Lambda_tilde'):
                parts.append(f'{prefix}{PRETTY[kind]}_{{{rest[0]},{rest[1]}}}')
            else:
                parts.append(f'{prefix}{PRETTY[kind]}_{{{rest[0]},{rest[1]}}}]')
        sign = '+' if self.parity == 'sym' else '−'
        return ' '.join(parts)+f'  ({sign} i↔j)'

    @property
    def code(self):
        """ASCII identifier, e.g. 'Delta*d_i_epsV | dh_Lambda_j,hhh [anti]'."""
        def one(f, gs):
            kind, d = f
            if kind in ENERGY:
                return (f'd{"".join(gs[0])}_' if gs[0] else '')+kind
            der = ''.join(gs[0]) if d else ''
            rest = [''.join(g) for g in (gs[1:] if d else gs)]
            return (f'd{der}_' if der else '')+f'{kind}_'+','.join(rest)
        energy = '*'.join(one(*x) for x in self.pattern[0])
        geometry = '*'.join(one(*x) for x in self.pattern[1]) or '1'
        return f'{energy} | {geometry} [{self.parity}]'

    @property
    def forms(self):
        return {f[0] for f, _ in self.pattern[1]}

    def evaluate(self, context, i, j, alpha):
        """Column value at one component (i, j, alpha) as an array over points; alpha: sorted q-index tuple."""
        factors, labels = _flat(self.pattern)
        perms = context.setdefault('perms', {})
        if alpha not in perms:
            perms[alpha] = sorted(set(itertools.permutations(alpha)))
        total = 0
        for a, b, s in ((i, j, 1), (j, i, 1 if self.parity == 'sym' else -1)):
            part = 0
            for perm in perms[alpha]:
                hs = iter(perm)
                values = [a if c == 'i' else b if c == 'j' else next(hs) for c in labels]
                part = part+_product(context, factors, values)
            total = total+s*part/len(perms[alpha])
        return total/2


def _product(context, factors, values):
    pos, out = 0, 1.
    for f in factors:
        size = sum(s for s, _ in groups(f))
        out = out*factor_value(context, f, tuple(values[pos:pos+size]))
        pos += size
    return out


def factor_value(context, factor, values):
    """Value of one factor with concrete axis values in slot order (derivative group first)."""
    cache = context.setdefault('cache', {})
    key = (factor, values)
    if key not in cache:
        kind, d = factor
        if kind in ENERGY:
            cache[key] = np.asarray(context[kind](tuple(sorted(values))), dtype=float)
        else:
            der, idx = tuple(sorted(values[:d])), values[d:]
            cache[key] = np.asarray(hermitian_form(kind, context['P'], idx, der), dtype=float)
    return cache[key]


def single_forms(order):
    return [(f, order-b) for f, b in BASE.items() if order >= b]


def geometric_structures(order):
    """Multisets of (form, extra derivatives) with total index count `order`."""
    if order == 0:
        return [()]
    singles = [s for o in range(2, order+1) for s in single_forms(o)]
    size_of = lambda s: BASE[s[0]]+s[1]
    out = []
    for count in range(1, order//2+1):
        for combo in itertools.combinations_with_replacement(singles, count):
            if sum(size_of(s) for s in combo) == order:
                out.append(combo)
    return out


def energy_factors(max_order=MAX_ENERGY_ORDER):
    return [('Delta', m) for m in range(max_order+1)]+[('epsV', m) for m in range(1, max_order+1)]


def generate_index_library(n, max_energy_order=MAX_ENERGY_ORDER):
    """All columns for C_n_{ij,h_1..h_n}: parity 'sym' for even n, 'anti' for odd n."""
    parity = 'sym' if n % 2 == 0 else 'anti'
    total = n+2
    labels = ('i', 'j')+('h',)*n
    perms = sorted(set(itertools.permutations(labels)))
    found = {}
    for e1, e2 in itertools.combinations_with_replacement(energy_factors(max_energy_order), 2):
        rest = total-e1[1]-e2[1]
        if rest < 0 or rest == 1:
            continue
        for g in geometric_structures(rest):
            factors = [e1, e2]+list(g)
            for lab in perms:
                c = _canon(factors, lab)
                if c is None:
                    continue
                pattern, s1 = c
                pattern2, s2 = _canon(factors, _swap(lab))
                if pattern == pattern2 and (s1*s2 == 1) != (parity == 'sym'):
                    continue                     # vanishes under the ij (anti)symmetrization
                key = min(pattern, pattern2)
                found.setdefault(key, None)
    return [IndexColumn(p, parity) for p in sorted(found)]


def components(d, n, parity):
    """(i, j, alpha) rows: i <= j for 'sym', i < j for 'anti'; alpha a sorted q-index multiset."""
    pairs = [(i, j) for i in range(d) for j in range(d) if (i <= j if parity == 'sym' else i < j)]
    return [(i, j, alpha) for i, j in pairs for alpha in itertools.combinations_with_replacement(range(d), n)]


def index_context(model, k, projector_order=5):
    """Exact projector jets of V and the scalar jets of eps^V and Delta for a two-energy model."""
    return dict(P=model.projector_jets(k, projector_order), epsV=lambda a: model.eps_v(k, a),
                Delta=lambda a: model.delta(k, a), cache={}, perms={})


def design_matrix(columns, context, rows):
    """Rows (components x points) by columns."""
    return np.stack([np.concatenate([np.broadcast_to(c.evaluate(context, *r), context['P'][()].shape[:-2]) for r in rows])
                     for c in columns], axis=-1)
