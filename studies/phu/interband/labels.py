"""Phase 3b Task F: pair-resolved interband labels Y^{nu gamma}_{ij}, Y^{nu gamma}_{ij,h}, Y^{nu gamma}_{ij,hk} by the exact series.

Label (manuscript Eq. (23), static limit; observables/interband_kernel.py has the literal form):
    Y^{nu gamma}_ij[k, q] = -i (F^{nu gamma}_ij[k, q]/(eps^nu[k] - eps^gamma[k + q])^2
                                - F^{nu gamma}_ji[k, -q]/(eps^nu[k] - eps^gamma[k - q])^2),
    F^{nu gamma}_ij[k, q] = Tr[P^nu[k] d_iH[k + q/2] P^gamma[k + q] d_jH[k + q/2]].
With P^gamma[k + q] = sum_B d^BP^gamma q^B/B! (B a multiset of axes, B! the product of the factorials of its
multiplicities), the coefficient of q^alpha in F is
    sum_{A + B + C = alpha} (1/2)^(|A| + |C|)/(A! B! C!) Tr[P^nu d^A d_iH d^BP^gamma d^C d_jH],
and 1/(eps^nu - eps^gamma[k + q])^2 is the reciprocal series of D = (eps^nu - eps^gamma) - sum_B d^B eps^gamma q^B/B!.
The second term is the first with i <-> j and q -> -q. Tensor components (symmetric q-indices):
    Y_{ij,alpha} = (alpha!/n!) x (coefficient of q^alpha),  so  sum_{h...} Y_{ij,h...} q^h... = series.
Per-band jets: geometry/multiband_jets (P jets to order 2, H jets to order 3 for the order-q^2 term).
Arrays: Y[n] has shape (..., n_pairs, d, d, len(multisets(d, n))), pairs in the order of `pairs(bands)`
(itertools.permutations), multisets in the order of itertools.combinations_with_replacement.
"""
import itertools
import math
import numpy as np
from qgeom.geometry.multiband_jets import model_band_jets

MAX_ORDER = 2


def multisets(d, n):
    return list(itertools.combinations_with_replacement(range(d), n))


def pairs(bands):
    return list(itertools.permutations(range(bands), 2))


def factorial(index):
    return math.prod(math.factorial(index.count(a)) for a in set(index))


def _counts(index, d):
    return tuple(index.count(a) for a in range(d))


def _from_counts(c):
    return tuple(a for a, m in enumerate(c) for _ in range(m))


def decompositions(alpha, parts, d):
    """All ordered tuples of `parts` sorted multisets whose union is alpha."""
    per_axis = [[c for c in itertools.product(range(m+1), repeat=parts) if sum(c) == m] for m in _counts(alpha, d)]
    for choice in itertools.product(*per_axis):
        yield tuple(_from_counts(tuple(choice[a][p] for a in range(d))) for p in range(parts))


def monomials(d, order):
    return [a for n in range(order+1) for a in multisets(d, n)]


def series_mul(a, b, d, order):
    """Product of two series {sorted multiset: array}, truncated at total degree `order`."""
    out = {}
    for alpha in monomials(d, order):
        total = 0
        for x, y in decompositions(alpha, 2, d):
            if x in a and y in b:
                total = total+a[x]*b[y]
        out[alpha] = total
    return out


def inverse_square(D, d, order):
    """Series of 1/D^2 from the series of D (D[()] nonzero)."""
    d0 = D[()]
    r = {a: (v/d0 if a else 0*d0) for a, v in D.items()}
    inv = {a: (1+0*d0 if not a else 0*d0) for a in monomials(d, order)}      # (1 + r)^-2 = sum_m (m + 1)(-r)^m
    power = dict(inv)
    for m in range(1, order+1):
        power = series_mul(power, r, d, order)
        for a in inv:
            inv[a] = inv[a]+(m+1)*(-1)**m*power[a]
    return {a: v/d0**2 for a, v in inv.items()}


def jet_context(model, k, order=MAX_ORDER, vectors=None):
    """Per-band jets with P to `order` and H to order + 1."""
    return model_band_jets(model, k, order, vectors=vectors, h_order=order+1)


def pair_coefficients(ctx, nu, gamma, order=MAX_ORDER):
    """{n: complex array (..., d, d, n_multisets)} of Y^{nu gamma}_{ij,alpha}, n = 0..order."""
    d, hj, P, eps = ctx['dimension'], ctx['H'], ctx['P'], ctx['eps']
    current = lambda i, a: hj[tuple(sorted(a+(i,)))]
    shape = ctx['energies'].shape[:-1]
    F = {}
    for alpha in monomials(d, order):
        arr = np.zeros(shape+(d, d), dtype=complex)
        for A, B, C in decompositions(alpha, 3, d):
            w = .5**(len(A)+len(C))/(factorial(A)*factorial(B)*factorial(C))
            left = P[nu][()]
            for i in range(d):
                li = left@current(i, A)@P[gamma][B]
                for j in range(d):
                    arr[..., i, j] += w*np.trace(li@current(j, C), axis1=-2, axis2=-1)
        F[alpha] = arr
    D = {a: (eps[nu][()]-eps[gamma][()] if not a else -eps[gamma][a]/factorial(a)) for a in monomials(d, order)}
    inv = inverse_square(D, d, order)
    inv = {a: v[..., None, None] for a, v in inv.items()}
    T1 = series_mul(F, inv, d, order)
    out = {}
    for n in range(order+1):
        alphas = multisets(d, n)
        arr = np.zeros(shape+(d, d, len(alphas)), dtype=complex)
        for c, alpha in enumerate(alphas):
            t = T1[alpha]
            arr[..., c] = -1j*(t-(-1)**n*np.swapaxes(t, -1, -2))*factorial(alpha)/math.factorial(n)
        out[n] = arr
    return out


def all_pairs(ctx, order=MAX_ORDER):
    """{n: array (..., n_pairs, d, d, n_multisets)} for every ordered pair of distinct bands."""
    per = [pair_coefficients(ctx, a, b, order) for a, b in pairs(ctx['bands'])]
    return {n: np.stack([p[n] for p in per], axis=-4) for n in range(order+1)}


def directional(Yn, direction, n):
    """sum_{h...} Y_{ij,h...} n^h... from tensor components (..., d, d, n_multisets)."""
    d = len(direction)
    w = np.array([math.factorial(n)/factorial(a)*math.prod(direction[x] for x in a) for a in multisets(d, n)])
    return Yn@w
