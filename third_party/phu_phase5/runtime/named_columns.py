"""Phase 4b Task C2: the ordered named basis for the geometric coefficient of one energy block.

For a block with fixed band labels F (nu, ga [, mu [, la]]) and free letters L (the letters not carried by its energy
factors; |L| = derivative count 2, 3 or 4), the columns are listed in the preference order of the Phase 4b specification,
C2 (Phase 3b M4 extended). Within an item: object kind in the order written, then bands (in the order of F), then index
placements (sorted), then Re before Im. Index placements related by a symmetry of the object (g, Ω and derivatives in
their own slots, T totally symmetric, Λ and Λ̃ symmetric in their last three slots, 𝒯 antisymmetric in its last two,
J3 symmetric in its two derivatives) are listed once.

  item 1  single-state forms of each band of F: g, Ω | ∂g, ∂Ω, T | ∂∂g, ∂∂Ω, ∂T, Λ, Λ̃   (Γ, Γ̃, Q_{a,ij} are combinations)
  item 2  g^{xy}, Ω^{xy} | ∂g^{xy}, ∂Ω^{xy} | ∂∂g^{xy}, ∂∂Ω^{xy}; then products of two second-order invariants (count 4)
  item 3  parts of C^{xy}: T^{xy}, Re/Im 𝒯^{xy} | their first derivatives      (Γ^{xy}, Γ̃^{xy} are ∂g, ∂Ω combinations;
          C, Ξ, 𝒦 are combinations of the listed columns)
  item 4  the triple Tr[e^{xy}_a e^{yz}_b e^{zx}_c] | its first derivatives
  item 5  fourth-order loop traces: J4 Tr[∂_a e^{yx}_b ∂_c e^{xy}_d], then J3 Tr[e^{yx}_a ∂_b∂_c e^{xy}_d], J6, J7
  item 6  internal band sums over bands outside F (unit weight) of items 3-5 and of products sharing the summed band:
          single sums first, then double sums. The number of summed bands of a term (the monomial's μ, λ included) is at
          most 2 (option C); `cap` gives the number left for the coefficient.
  item 7  velocity-inserted traces: not listed (only if a block is not spanned; then reported).
Inverse-metric and normal-frame columns are not included.

Pairs use one band order (band exchange: Q^{yx} = (Q^{xy})*, 𝒯^{yx} = (𝒯^{xy})*, T^{yx} = −T^{xy}); J4 one order (Hermitian
form), J3 both orders, J6 every order of the three bands (the derivative sits on the third link), J7 every cyclic order.
"""
import itertools
from . import census_tools as ct
from .geometry import multistate_invariants as mi, dipole_loops as dl

S1, S2 = ct.SUMMED[:2]


def lab(x):
    return ct.lab(x)


def placements(letters, groups):
    """Distinct placements of the letters into the slots, modulo permutations inside each symmetric/antisymmetric group."""
    out, seen = [], set()
    for p in itertools.permutations(letters):
        q = list(p)
        for g in groups:
            vals = sorted(q[s] for s in g)
            for s, v in zip(g, vals):
                q[s] = v
        q = tuple(q)
        if q not in seen:
            seen.add(q)
            out.append(q)
    return sorted(out)


def sub(*xs):
    return ''.join(xs)


# --- objects: (kind, arity, slot groups, real?, expression builder, name builder) ------------------------------

def d_(expr, ax):
    return mi.derivative(expr, tuple(ax))


SINGLE = {
    2: [('g', [(0, 1)], True, lambda x, s: mi.single('g', x, s), lambda x, s: f'g^{lab(x)}_{{{sub(*s)}}}'),
        ('Ω', [(0, 1)], True, lambda x, s: mi.single('Omega', x, s), lambda x, s: f'Ω^{lab(x)}_{{{sub(*s)}}}')],
    3: [('∂g', [(1, 2)], True, lambda x, s: d_(mi.single('g', x, s[1:]), s[:1]), lambda x, s: f'∂_{s[0]}g^{lab(x)}_{{{sub(*s[1:])}}}'),
        ('∂Ω', [(1, 2)], True, lambda x, s: d_(mi.single('Omega', x, s[1:]), s[:1]), lambda x, s: f'∂_{s[0]}Ω^{lab(x)}_{{{sub(*s[1:])}}}'),
        ('T', [(0, 1, 2)], True, lambda x, s: mi.single('T', x, s), lambda x, s: f'T^{lab(x)}_{{{sub(*s)}}}')],
    4: [('∂∂g', [(0, 1), (2, 3)], True, lambda x, s: d_(mi.single('g', x, s[2:]), s[:2]),
         lambda x, s: f'∂_{s[0]}∂_{s[1]}g^{lab(x)}_{{{sub(*s[2:])}}}'),
        ('∂∂Ω', [(0, 1), (2, 3)], True, lambda x, s: d_(mi.single('Omega', x, s[2:]), s[:2]),
         lambda x, s: f'∂_{s[0]}∂_{s[1]}Ω^{lab(x)}_{{{sub(*s[2:])}}}'),
        ('∂T', [(1, 2, 3)], True, lambda x, s: d_(mi.single('T', x, s[1:]), s[:1]), lambda x, s: f'∂_{s[0]}T^{lab(x)}_{{{sub(*s[1:])}}}'),
        ('Λ', [(1, 2, 3)], True, lambda x, s: mi.single('Lambda', x, s), lambda x, s: f'Λ^{lab(x)}_{{{s[0]},{sub(*s[1:])}}}'),
        ('Λ̃', [(1, 2, 3)], True, lambda x, s: mi.single('Lambda_tilde', x, s), lambda x, s: f'Λ̃^{lab(x)}_{{{s[0]},{sub(*s[1:])}}}')],
}


def pn(x, y):
    return f'{lab(x)}{lab(y)}'


PAIR2 = {
    2: [('g2', [(0, 1)], True, lambda x, y, s: mi.two_state('g_ab', x, y, s), lambda x, y, s: f'g^{{{pn(x, y)}}}_{{{sub(*s)}}}'),
        ('Ω2', [(0, 1)], True, lambda x, y, s: mi.two_state('Omega_ab', x, y, s), lambda x, y, s: f'Ω^{{{pn(x, y)}}}_{{{sub(*s)}}}')],
    3: [('∂g2', [(1, 2)], True, lambda x, y, s: d_(mi.two_state('g_ab', x, y, s[1:]), s[:1]),
         lambda x, y, s: f'∂_{s[0]}g^{{{pn(x, y)}}}_{{{sub(*s[1:])}}}'),
        ('∂Ω2', [(1, 2)], True, lambda x, y, s: d_(mi.two_state('Omega_ab', x, y, s[1:]), s[:1]),
         lambda x, y, s: f'∂_{s[0]}Ω^{{{pn(x, y)}}}_{{{sub(*s[1:])}}}')],
    4: [('∂∂g2', [(0, 1), (2, 3)], True, lambda x, y, s: d_(mi.two_state('g_ab', x, y, s[2:]), s[:2]),
         lambda x, y, s: f'∂_{s[0]}∂_{s[1]}g^{{{pn(x, y)}}}_{{{sub(*s[2:])}}}'),
        ('∂∂Ω2', [(0, 1), (2, 3)], True, lambda x, y, s: d_(mi.two_state('Omega_ab', x, y, s[2:]), s[:2]),
         lambda x, y, s: f'∂_{s[0]}∂_{s[1]}Ω^{{{pn(x, y)}}}_{{{sub(*s[2:])}}}')],
}

PAIR3 = {   # parts of C^{xy}
    3: [('T2', [(0, 1, 2)], True, lambda x, y, s: mi.two_state('T_ab', x, y, s), lambda x, y, s: f'T^{{{pn(x, y)}}}_{{{sub(*s)}}}'),
        ('𝒯', [(1, 2)], False, lambda x, y, s: mi.two_state('Torsion_ab', x, y, s),
         lambda x, y, s: f'𝒯^{{{pn(x, y)}}}_{{{s[0]},{sub(*s[1:])}}}')],
    4: [('∂T2', [(1, 2, 3)], True, lambda x, y, s: d_(mi.two_state('T_ab', x, y, s[1:]), s[:1]),
         lambda x, y, s: f'∂_{s[0]}T^{{{pn(x, y)}}}_{{{sub(*s[1:])}}}'),
        ('∂𝒯', [(2, 3)], False, lambda x, y, s: d_(mi.two_state('Torsion_ab', x, y, s[1:]), s[:1]),
         lambda x, y, s: f'∂_{s[0]}𝒯^{{{pn(x, y)}}}_{{{s[1]},{sub(*s[2:])}}}')],
}


# --- decomposed variant (Task F1): Christoffel symbols before the plain derivatives --------------------------------------
DEC_SINGLE = {
    3: [('Γ', [(1, 2)], True, lambda x, s: mi.single('Gamma', x, s), lambda x, s: f'Γ^{lab(x)}_{{{s[0]},{sub(*s[1:])}}}'),
        ('Γ̃', [(1, 2)], True, lambda x, s: mi.single('Gamma_tilde', x, s), lambda x, s: f'Γ̃^{lab(x)}_{{{s[0]},{sub(*s[1:])}}}')],
    4: [('∂Γ', [(2, 3)], True, lambda x, s: d_(mi.single('Gamma', x, s[1:]), s[:1]), lambda x, s: f'∂_{s[0]}Γ^{lab(x)}_{{{s[1]},{sub(*s[2:])}}}'),
        ('∂Γ̃', [(2, 3)], True, lambda x, s: d_(mi.single('Gamma_tilde', x, s[1:]), s[:1]),
         lambda x, s: f'∂_{s[0]}Γ̃^{lab(x)}_{{{s[1]},{sub(*s[2:])}}}')],
}
DEC_PAIR = {
    3: [('Γ2', [(1, 2)], True, lambda x, y, s: mi.two_state('Gamma_ab', x, y, s), lambda x, y, s: f'Γ^{{{pn(x, y)}}}_{{{s[0]},{sub(*s[1:])}}}'),
        ('Γ̃2', [(1, 2)], True, lambda x, y, s: mi.two_state('Gamma_tilde_ab', x, y, s),
         lambda x, y, s: f'Γ̃^{{{pn(x, y)}}}_{{{s[0]},{sub(*s[1:])}}}')],
    4: [('∂Γ2', [(2, 3)], True, lambda x, y, s: d_(mi.two_state('Gamma_ab', x, y, s[1:]), s[:1]),
         lambda x, y, s: f'∂_{s[0]}Γ^{{{pn(x, y)}}}_{{{s[1]},{sub(*s[2:])}}}'),
        ('∂Γ̃2', [(2, 3)], True, lambda x, y, s: d_(mi.two_state('Gamma_tilde_ab', x, y, s[1:]), s[:1]),
         lambda x, y, s: f'∂_{s[0]}Γ̃^{{{pn(x, y)}}}_{{{s[1]},{sub(*s[2:])}}}')],
}


def triple_name(x, y, z, s):
    return f'Tr[e^{{{pn(x, y)}}}_{s[0]} e^{{{pn(y, z)}}}_{s[1]} e^{{{pn(z, x)}}}_{s[2]}]'


TRIPLE = {
    3: [('triple', [], False, lambda b, s: mi.three_state('triple', *b, s), lambda b, s: triple_name(*b, s))],
    4: [('∂triple', [], False, lambda b, s: d_(mi.three_state('triple', *b, s[1:]), s[:1]),
         lambda b, s: f'∂_{s[0]}{triple_name(*b, s[1:])}')],
}

LOOPS = [   # count 4; (kind, number of bands, band orders, groups, builder, name)
    ('J4', 2, 'one', [], lambda b, s: dl.loop2_d_d(b[0], b[1], s[0], s[1], s[2], s[3]),
     lambda b, s: f'Tr[∂_{s[0]} e^{{{pn(b[1], b[0])}}}_{s[1]} ∂_{s[2]} e^{{{pn(b[0], b[1])}}}_{s[3]}]'),
    ('J3', 2, 'all', [(1, 2)], lambda b, s: dl.loop2_dd(b[0], b[1], s[0], s[1], s[2], s[3]),
     lambda b, s: f'Tr[e^{{{pn(b[1], b[0])}}}_{s[0]} ∂_{s[1]}∂_{s[2]} e^{{{pn(b[0], b[1])}}}_{s[3]}]'),
    ('J6', 3, 'all', [], lambda b, s: dl.loop3_d(b[0], b[1], b[2], s[0], s[1], s[2], s[3]),
     lambda b, s: f'Tr[e^{{{pn(b[0], b[1])}}}_{s[0]} e^{{{pn(b[1], b[2])}}}_{s[1]} ∂_{s[2]} e^{{{pn(b[2], b[0])}}}_{s[3]}]'),
    ('J7', 4, 'cyclic', [], lambda b, s: dl.loop4(b[0], b[1], b[2], b[3], *s),
     lambda b, s: f'Tr[e^{{{pn(b[0], b[1])}}}_{s[0]} e^{{{pn(b[1], b[2])}}}_{s[1]} e^{{{pn(b[2], b[3])}}}_{s[2]} '
                  f'e^{{{pn(b[3], b[0])}}}_{s[3]}]'),
]


def cyclic_orders(labels):
    first, rest = labels[0], labels[1:]
    return [(first,)+p for p in itertools.permutations(rest)]


def band_orders(bands, mode):
    if mode == 'one':
        return [tuple(bands)]
    if mode == 'cyclic':
        return cyclic_orders(tuple(bands))
    return list(itertools.permutations(bands))


# --- column assembly -----------------------------------------------------------------------------------------------

class Builder:
    def __init__(self, F, letters):
        self.F, self.L, self.cols, self.items = tuple(F), tuple(letters), [], []

    def add(self, item, expr, real, name, summed=()):
        pre = ct.sum_prefix(summed, self.F)
        parts = ('re',) if real else ('re', 'im')
        for p in parts:
            nm = name if real else f'{"Re" if p == "re" else "Im"}[{name}]'
            self.cols.append(ct.expr_col(expr, p, self.F, summed, pre+nm))
            self.items.append(item)

    def add_product(self, item, e1, e2, name, summed=()):
        self.cols.append(ct.product_col(e1, 're', e2, 're', self.F, summed, ct.sum_prefix(summed, self.F)+name))
        self.items.append(item)


def second_order_objects(labels_single, labels_pairs):
    out = []
    for x in labels_single:
        out += [(('g', x), lambda s, x=x: mi.single('g', x, s), lambda s, x=x: f'g^{lab(x)}_{{{sub(*s)}}}'),
                (('Ω', x), lambda s, x=x: mi.single('Omega', x, s), lambda s, x=x: f'Ω^{lab(x)}_{{{sub(*s)}}}')]
    for x, y in labels_pairs:
        out += [(('g2', x, y), lambda s, x=x, y=y: mi.two_state('g_ab', x, y, s), lambda s, x=x, y=y: f'g^{{{pn(x, y)}}}_{{{sub(*s)}}}'),
                (('Ω2', x, y), lambda s, x=x, y=y: mi.two_state('Omega_ab', x, y, s),
                 lambda s, x=x, y=y: f'Ω^{{{pn(x, y)}}}_{{{sub(*s)}}}')]
    return out


def product_placements(L, same):
    out, seen = [], set()
    for p in itertools.permutations(L):
        a, b = tuple(sorted(p[:2])), tuple(sorted(p[2:]))
        key = tuple(sorted((a, b))) if same else (a, b)
        if key not in seen:
            seen.add(key)
            out.append((a, b) if not same else key)
    return sorted(out)


def products(bld, objs, item, keep, summed=()):
    for u, v in itertools.combinations_with_replacement(range(len(objs)), 2):
        (ku, eu, nu_), (kv, ev, nv) = objs[u], objs[v]
        if not keep(ku, kv):
            continue
        for a, b in product_placements(bld.L, u == v):
            bld.add_product(item, eu(a), ev(b), f'{nu_(a)} {nv(b)}', summed)


def has_F(labels, F):
    return any(x in F for x in labels)


def columns(F, letters, n, cap, decomposed=False):
    """Ordered named columns for fixed labels F and free letters `letters`; cap = largest number of summed labels allowed
    in a column (option C budget left after the monomial's own summed bands); n = number of bands (summed labels need
    bands outside F)."""
    F, L = tuple(F), tuple(letters)
    c = len(L)
    bld = Builder(F, L)
    pairs = list(itertools.combinations(F, 2))
    # item 1
    for x in F:
        for kind, groups, real, ex, nm in (DEC_SINGLE.get(c, []) if decomposed else [])+SINGLE[c]:
            for s in placements(L, groups):
                bld.add(1, ex(x, s), real, nm(x, s))
    # item 2
    for x, y in pairs:
        for kind, groups, real, ex, nm in (DEC_PAIR.get(c, []) if decomposed else [])+PAIR2[c]:
            for s in placements(L, groups):
                bld.add(2, ex(x, y, s), real, nm(x, y, s))
    if c == 4:
        products(bld, second_order_objects(F, pairs), 2, lambda ku, kv: True)
    # item 3
    if c >= 3:
        for x, y in pairs:
            for kind, groups, real, ex, nm in PAIR3[c]:
                for s in placements(L, groups):
                    bld.add(3, ex(x, y, s), real, nm(x, y, s))
    # item 4
    if c >= 3:
        for trio in itertools.combinations(F, 3):
            for b in cyclic_orders(trio):
                for kind, groups, real, ex, nm in TRIPLE[c]:
                    for s in placements(L, groups):
                        bld.add(4, ex(b, s), real, nm(b, s))
    # item 5
    if c == 4:
        for kind, nb, mode, groups, ex, nm in LOOPS:
            for bands in itertools.combinations(F, nb):
                for b in band_orders(bands, mode):
                    for s in placements(L, groups):
                        bld.add(5, ex(b, s), False, nm(b, s))
    # item 6: single, then double internal sums
    for k_sum in (1, 2):
        if k_sum > cap or n-len(F) < k_sum:
            continue
        summ = (S1, S2)[:k_sum]
        if c >= 3 and k_sum == 1:
            for x in F:
                for kind, groups, real, ex, nm in PAIR3[c]:
                    for s in placements(L, groups):
                        bld.add(6, ex(x, S1, s), real, nm(x, S1, s), (S1,))
        if c >= 3:
            for trio_F in itertools.combinations(F, 3-k_sum):
                trio = trio_F+summ
                for b in cyclic_orders(trio):
                    for kind, groups, real, ex, nm in TRIPLE[c]:
                        for s in placements(L, groups):
                            bld.add(6, ex(b, s), real, nm(b, s), summ)
        if c == 4:
            for kind, nb, mode, groups, ex, nm in LOOPS:
                if nb <= k_sum:
                    continue
                for bands_F in itertools.combinations(F, nb-k_sum):
                    for b in band_orders(bands_F+summ, mode):
                        for s in placements(L, groups):
                            bld.add(6, ex(b, s), False, nm(b, s), summ)
            if k_sum == 1:
                objs = second_order_objects((S1,), [(x, S1) for x in F])
                products(bld, objs, 6, lambda ku, kv: S1 in ku[1:] and S1 in kv[1:] and has_F(ku[1:]+kv[1:], F), (S1,))
            else:
                objs = second_order_objects((), [(x, S1) for x in F]+[(x, S2) for x in F]+[(S1, S2)])

                def keep(ku, kv):       # both summed bands present, each factor carries one, some band of F present
                    lu, lv = set(ku[1:]), set(kv[1:])
                    return {S1, S2} <= lu | lv and lu & {S1, S2} and lv & {S1, S2} and has_F(lu | lv, F)
                products(bld, objs, 6, keep, (S1, S2))
    return bld.cols, bld.items
