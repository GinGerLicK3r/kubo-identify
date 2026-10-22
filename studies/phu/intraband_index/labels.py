"""Phase 2b labels: every component of F^{VV}_{ij,h_1...h_n} and of the centred C_n, by the exact multivariate series.

Built from the jets of H alone (band 0 = V, any n, d = 2 or 3); the decomposition H = eps^C 1 - Delta P
is not used here.
- Uncentred: F^{VV}_ij[k, q] = Tr[P[k] d_iH[k + q/2] P[k + q] d_jH[k + q/2]].
- Centred:   F^{VV}_ij[c - q/2, q] = Tr[P[c - q/2] d_iH[c] P[c + q/2] d_jH[c]]
             = v^V_i v^V_j + C1_{ij,h}q^h + C2_{ij,hk}q^hq^k + C3_{ij,hkl}q^hq^kq^l + C4_{ij,hklm}q^hq^kq^lq^m + ...
With P[k + q] = sum_A d^AP q^A/A! (A a multiset of axes, A! the product of the factorials of its
multiplicities), the coefficient of the monomial q^alpha is
  uncentred: sum_{A + B + C = alpha} (1/2)^(|A| + |C|)/(A! B! C!) Tr[P d^A d_iH d^BP d^C d_jH],
  centred:   sum_{A + B = alpha} (-1/2)^|A| (1/2)^|B|/(A! B!) Tr[d^AP d_iH d^BP d_jH].
The q-indices are symmetric, so the tensor component with index multiset alpha (|alpha| = n) is
  X_{ij,alpha} = (alpha!/n!) x (coefficient of q^alpha).
Arrays: X[n] has shape (..., d, d, len(multisets(d, n))), with multisets in the order of
itertools.combinations_with_replacement.
"""
import itertools
import math
import numpy as np
from qgeom.geometry.projector_jets import model_jets, projector_jets, multi_indices

MAX_ORDER = 4


def multisets(d, n):
    return list(itertools.combinations_with_replacement(range(d), n))


def counts(index, d):
    return tuple(index.count(a) for a in range(d))


def from_counts(c):
    return tuple(a for a, m in enumerate(c) for _ in range(m))


def factorial(index):
    return math.prod(math.factorial(index.count(a)) for a in set(index))


def decompositions(alpha, parts, d):
    """All ordered tuples of `parts` sorted multisets whose union is alpha."""
    per_axis = []
    for m in counts(alpha, d):
        per_axis.append([c for c in itertools.product(range(m+1), repeat=parts) if sum(c) == m])
    for choice in itertools.product(*per_axis):
        yield tuple(from_counts(tuple(choice[a][p] for a in range(d))) for p in range(parts))


def _tr(a):
    return np.trace(a, axis1=-2, axis2=-1)


def jet_context(model, k, order=MAX_ORDER, vectors=None):
    """H jets to order + 1 and the exact projector jets of band 0 of H to `order`.

    `vectors` may replace the eigenvectors of H (e.g. with random phases and a random unitary inside
    the degenerate eps^C block) for the gauge check.
    """
    d = model.metadata.dimensionality
    if hasattr(model, 'projector_jets'):          # warm the model's cache once at the top order
        model.projector_jets(k, order+1)
    hj = model_jets(model, k, {}, multi_indices(d, order+1))
    e, u = np.linalg.eigh(hj[()])
    pj = projector_jets(e, u if vectors is None else vectors, hj, 0, multi_indices(d, order))
    return dict(H=hj, P=pj, d=d, energies=e)


def correlator_coefficients(ctx, order=MAX_ORDER, centred=True):
    """{n: complex array (..., d, d, n_multisets)} of tensor components, n = 0..order."""
    d, hj, pj = ctx['d'], ctx['H'], ctx['P']
    current = lambda i, a: hj[tuple(sorted(a+(i,)))]
    out = {}
    for n in range(order+1):
        alphas = multisets(d, n)
        arr = np.zeros(pj[()].shape[:-2]+(d, d, len(alphas)), dtype=complex)
        for c, alpha in enumerate(alphas):
            weight = factorial(alpha)/math.factorial(n)
            for i, j in itertools.product(range(d), repeat=2):
                total = 0
                if centred:
                    for a, b in decompositions(alpha, 2, d):
                        w = (-.5)**len(a)*.5**len(b)/(factorial(a)*factorial(b))
                        total = total+w*_tr(pj[a]@current(i, ())@pj[b]@current(j, ()))
                else:
                    for a, b, cc in decompositions(alpha, 3, d):
                        w = .5**(len(a)+len(cc))/(factorial(a)*factorial(b)*factorial(cc))
                        total = total+w*_tr(pj[()]@current(i, a)@pj[b]@current(j, cc))
                arr[..., i, j, c] = weight*total
        out[n] = arr
    return out


def contract(tensor, q, n):
    """sum_{h_1..h_n} X_{ij,h_1..h_n} q^{h_1}..q^{h_n} for a direction q: (..., d, d)."""
    d = tensor.shape[-2]
    weights = np.array([math.factorial(n)/factorial(alpha)*math.prod(q[a] for a in alpha) for alpha in multisets(d, n)])
    return tensor@weights
