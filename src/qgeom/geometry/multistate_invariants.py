"""Two-state and three-state quantum geometric invariants as exact trace expressions (Phase 3b).

Definitions follow docs/notes/CONVENTIONS.md v10, Sections 2-3 (code names as there). An *expression*
is a list of trace terms (coefficient, factors); a factor is (symbol, axes) with symbol a band index
(d^axes P^band), 'H' (d^axes H) or 'I' (the identity; any derivative of it vanishes). Expressions are
closed under momentum derivatives (Leibniz rule), complex conjugation (Tr[X_1 ... X_m]* = Tr[X_m ... X_1]
for Hermitian X), real and imaginary parts, so every derivative of every object is exact.

Two-state objects of the pair (alpha, beta), indices as subscripts read left to right:
  Q2_ab, g_ab, Omega_ab, C_ab, Torsion_ab   (as in multistate_forms; conventions Section 3)
  Xi_ab          Xi_{a,ij} = 1/2 (C_{a,ij} + C_{a,ji})          (torsionless quantum connection)
  Gamma_ab       Gamma_{a,ij} = 1/2 (d_i g_aj + d_j g_ai - d_a g_ij)
  Gamma_tilde_ab Gamma_tilde_{a,ij} = -1/3 (d_i Omega_aj + d_j Omega_ai)
  T_ab           T_{aij} = 1/3 (Im[Xi_{a,ij}] + Im[Xi_{i,ja}] + Im[Xi_{j,ai}])   (skewness tensor, provisional name)
  Contorsion_ab  K_{a,ij} = 1/2 T_{a,ij} - 1/2 Re[T_{i,ja} + T_{j,ia}] + (i/6) Im[T_{i,ja} + T_{j,ia}]  (T = torsion)
  Torsion_A_ab   (1/6) sum over the six orderings (x, y, z) of (a, i, j), with signs, of T_{x,yz}: the totally
                 antisymmetric part of the torsion (its real part is a named column, user 2026-10-28; zero in 2D)
Three-state objects of (alpha, beta, lambda):
  triple            Tr[e^{ab}_x e^{bl}_y e^{la}_z]                                 (no physical name)
  torsion_resolved  (-i)(Tr[e^{ba}_x e^{al}_y e^{lb}_z] - Tr[e^{ba}_x e^{al}_z e^{lb}_y])  (I11: the lambda term of T^{ab}_{x,yz})
H-inserted words of the pair (nu, gamma) (not invariants; addendum M2, M5):
  vel_word_P   Tr[P^g d_xP^n P^n d_yH d_zP^g P^g]
  vel_word     Tr[P^g d_xP^n d_yH d_zP^g]
  I9_trace     -i Tr[P^n d_xP^g P^g d_yP^g (1 - P^n - P^g) d_zH]  = sum_{mu != n, g} (eps^mu - eps^n) A^{ng}_x A^{gm}_y A^{mn}_z
  vel_torsion  Tr[P^n d_xP^g P^g d_yP^g (1 - P^n - P^g) d_zH] - (y <-> z)   (velocity-dressed torsion)
Single-state forms of one band (single): Q2, g, Omega, Q3, Gamma, ImQ3, T, Gamma_tilde, Q4, ReQ4, ImQ4, Kurtosis, R_amb and the
deprecated Lambda, Lambda_tilde, as in hermitian_forms.
Scope (conventions v14, Section 3): two_state uses the projector traces, which define the forms for every pair, α = β included
(Q^{αα} = Q^α, C^{αα}_{a,ij} = Q^α_{a,ij}, 𝒯^{αα} = 𝒦^{αα} = 0, T^{αα} = T^α). Band exchange (exchanged) and the triple
(three_state) hold only for distinct bands and raise ValueError otherwise.
"""
import itertools
import numpy as np
from .hermitian_forms import FORMS as SINGLE_FORMS

# --- expression algebra ---------------------------------------------------------------------------


def _norm(factors):
    return tuple((s, tuple(sorted(a))) for s, a in factors)


def simplify(expr, tol=1e-15):
    out = {}
    for c, f in expr:
        f = _norm(f)
        out[f] = out.get(f, 0)+c
    return [(c, f) for f, c in out.items() if abs(c) > tol]


def scale(expr, c):
    return [(c*a, f) for a, f in expr]


def add(*exprs):
    return simplify([t for e in exprs for t in e])


def conj(expr):
    return [(np.conj(c), tuple(reversed(f))) for c, f in expr]


def re(expr):
    return add(scale(expr, .5), scale(conj(expr), .5))


def im(expr):
    return add(scale(expr, -.5j), scale(conj(expr), .5j))


def derivative(expr, axes):
    """d^axes of an expression, by the Leibniz rule (derivatives of 'I' vanish)."""
    for axis in axes:
        new = []
        for c, f in expr:
            for s in range(len(f)):
                if f[s][0] == 'I':
                    continue
                g = list(f)
                g[s] = (f[s][0], f[s][1]+(axis,))
                new.append((c, tuple(g)))
        expr = simplify(new)
    return expr


def rest(*bands):
    """1 - sum of P^band, as a list of (coefficient, factor) alternatives for one slot."""
    return [(1, ('I', ()))]+[(-1, (b, ())) for b in bands]


def expand(coef, slots):
    """Expression from a product whose slots are factors or lists of (coefficient, factor) alternatives."""
    slots = [s if isinstance(s, list) else [(1, s)] for s in slots]
    return simplify([(coef*np.prod([a for a, _ in choice]), tuple(f for _, f in choice))
                     for choice in itertools.product(*slots)])


def _factor(ctx, symbol, axes):
    if symbol == 'H':
        return ctx['H'][axes]
    return ctx['P'][symbol][axes]


def evaluate(ctx, expr):
    """Complex value of an expression at every point of a multiband_jets context."""
    total = np.zeros(ctx['energies'].shape[:-1], dtype=complex)
    cache = ctx.setdefault('_trace_cache', {})
    for c, f in expr:
        mats = tuple(x for x in f if x[0] != 'I')
        if mats not in cache:
            if not mats:
                cache[mats] = ctx['bands']*np.ones(ctx['energies'].shape[:-1])
            else:
                m = _factor(ctx, *mats[0])
                for x in mats[1:]:
                    m = m@_factor(ctx, *x)
                cache[mats] = np.trace(m, axis1=-2, axis2=-1)
        total = total+c*cache[mats]
    return total


def clear_cache(ctx):
    ctx.pop('_trace_cache', None)

# --- named objects --------------------------------------------------------------------------------


def single(name, band, indices):
    """Single-state form of one band as an expression (hermitian_forms.FORMS; T and Gamma_tilde composite)."""
    if name == 'T':
        a, i, j = indices
        return scale(add(*(single('ImQ3', band, p) for p in ((a, i, j), (i, j, a), (j, a, i)))), 1/3)
    if name == 'Kurtosis':
        a, i, j, k = indices
        return scale(add(*(single('ReQ4', band, p) for p in ((a, i, j, k), (i, j, k, a), (j, k, a, i), (k, a, i, j)))), 1/4)
    if name == 'Gamma_tilde':
        a, i, j = indices
        return scale(add(derivative(single('Omega', band, (a, j)), (i,)),
                         derivative(single('Omega', band, (a, i)), (j,))), -1/3)
    rank, part, terms = SINGLE_FORMS[name]
    assert len(indices) == rank, name
    expr = simplify([(c, tuple((band, tuple(indices[s] for s in slots)) for slots in factors)) for c, factors in terms])
    return expr if part == 'complex' else re(expr) if part == 'real' else im(expr)


def _C(a, b, x, i, j):
    return simplify([(1, ((b, ()), (a, (x,)), (b, (i, j)))), (1, ((b, ()), (a, (x,)), (a, (i,)), (b, (j,))))])


def _torsion(a, b, x, i, j):
    return add(_C(a, b, x, i, j), scale(_C(a, b, x, j, i), -1))


def _triple(a, b, l, x, y, z):
    return [(-1j, ((a, ()), (b, (x,)), (b, ()), (l, (y,)), (l, ()), (a, (z,)), (a, ())))]


def two_state(name, a, b, idx):
    """Two-state object of the pair (alpha, beta) = (a, b) as an expression (projector traces: every pair, a = b included)."""
    if name == 'Q2_ab':
        i, j = idx
        return [(1, ((b, ()), (a, (i,)), (b, (j,))))]
    if name == 'g_ab':
        i, j = idx
        return [(.5, ((a, (i,)), (b, (j,))))]
    if name == 'Omega_ab':
        i, j = idx
        return simplify([(1j, ((b, ()), (a, (i,)), (b, (j,)))), (-1j, ((b, ()), (b, (j,)), (a, (i,))))])
    x = idx[0]
    if name == 'C_ab':
        return _C(a, b, *idx)
    if name == 'Torsion_ab':
        return _torsion(a, b, *idx)
    if name == 'Xi_ab':
        _, i, j = idx
        return scale(add(_C(a, b, x, i, j), _C(a, b, x, j, i)), .5)
    if name == 'Gamma_ab':
        _, i, j = idx
        g = lambda p, q: two_state('g_ab', a, b, (p, q))
        return add(scale(derivative(g(x, j), (i,)), .5), scale(derivative(g(x, i), (j,)), .5),
                   scale(derivative(g(i, j), (x,)), -.5))
    if name == 'Gamma_tilde_ab':
        _, i, j = idx
        om = lambda p, q: two_state('Omega_ab', a, b, (p, q))
        return scale(add(derivative(om(x, j), (i,)), derivative(om(x, i), (j,))), -1/3)
    if name == 'T_ab':
        _, i, j = idx
        return scale(add(*(im(two_state('Xi_ab', a, b, p)) for p in ((x, i, j), (i, j, x), (j, x, i)))), 1/3)
    if name == 'Torsion_A_ab':
        sign = lambda p: round(np.linalg.det(np.eye(3)[list(p)]))
        return scale(add(*(scale(_torsion(a, b, *(idx[q] for q in p)), sign(p)) for p in itertools.permutations(range(3)))),
                     1/6)
    if name == 'Contorsion_ab':
        _, i, j = idx
        s = add(_torsion(a, b, i, j, x), _torsion(a, b, j, i, x))
        return add(scale(_torsion(a, b, x, i, j), .5), scale(re(s), -.5), scale(im(s), 1j/6))
    raise KeyError(name)


def exchanged(name, a, b, idx):
    """The form of the pair (b, a) from band exchange of the pair (a, b): (X^{ab})*. Only a != b (v14): for a = b it fails by
    order one, because Q^a_ij is Hermitian in ij, not real."""
    if a == b:
        raise ValueError('band exchange holds only for distinct bands')
    if name not in ('Q2_ab', 'C_ab', 'Xi_ab', 'Torsion_ab', 'Contorsion_ab'):
        raise ValueError(f'no band exchange by conjugation for {name}')
    return conj(two_state(name, a, b, idx))


def three_state(name, a, b, l, idx):
    """Three-state object of the bands (alpha, beta, lambda) = (a, b, l), a dipole trace: adjacent bands must differ (v14)."""
    if a == b or b == l or l == a:
        raise ValueError('three-state forms need three distinct bands')
    x, y, z = idx
    if name == 'triple':
        return _triple(a, b, l, x, y, z)
    if name == 'torsion_resolved':
        return scale(add(_triple(b, a, l, x, y, z), scale(_triple(b, a, l, x, z, y), -1)), -1j)
    raise KeyError(name)


def h_inserted(name, n, g, idx):
    """H-inserted words of the pair (nu, gamma) = (n, g); not invariants (addendum M2, M5)."""
    x, y, z = idx
    if name == 'vel_word_P':
        return [(1, ((g, ()), (n, (x,)), (n, ()), ('H', (y,)), (g, (z,)), (g, ())))]
    if name == 'vel_word':
        return [(1, ((g, ()), (n, (x,)), ('H', (y,)), (g, (z,))))]
    if name == 'I9_trace':
        return expand(-1j, [(n, ()), (g, (x,)), (g, ()), (g, (y,)), rest(n, g), ('H', (z,))])
    if name == 'vel_torsion':
        return add(expand(1, [(n, ()), (g, (x,)), (g, ()), (g, (y,)), rest(n, g), ('H', (z,))]),
                   expand(-1, [(n, ()), (g, (x,)), (g, ()), (g, (z,)), rest(n, g), ('H', (y,))]))
    raise KeyError(name)


def max_projector_order(expr):
    return max((len(a) for _, f in expr for s, a in f if s not in ('H', 'I')), default=0)
