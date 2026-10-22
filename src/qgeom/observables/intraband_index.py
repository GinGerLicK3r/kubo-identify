"""Intraband correlator in any dimension, uncentred and centred, along directions (Phase 2b), raw labels.

Manuscript Eq. (3) with alpha = beta = V and the midpoint current, manuscript Eq. (4), for band 0 of
an n-band model in d dimensions:
    uncentred: F^{VV}_ij[k, q]       = Tr[P[k] d_iH[k + q/2] P[k + q] d_jH[k + q/2]]
    centred:   F^{VV}_ij[c - q/2, q] = Tr[P[c - q/2] d_iH[c] P[c + q/2] d_jH[c]]
The bands above V may be degenerate: only the gap between V and the rest enters.

Routes along q = t n (used to cross-check the multivariate series of the Phase 2b study):
  directional_series: Rayleigh-Schroedinger series of band 0 at k + s n (q_kernel series code),
      combined by series arithmetic; exact;
  finite_q_coefficients: the literal correlator at t = j h, j = -m..m, interpolated by a
      polynomial of degree 2m.
polarize turns directional coefficients sum_{h's} X_{ij,h_1..h_n} n^{h_1}..n^{h_n} over enough
directions into the symmetric tensor components X_{ij,alpha}.
integrand_laurent gives the exact Laurent coefficients in t of the intraband Kubo integrand
    S_ij[k, t n] = -i (F_ij[k, t n]/(eps^V[k] - eps^V[k + t n])^2 - F_ji[k, -t n]/(eps^V[k] - eps^V[k - t n])^2).
Raw label module: no geometry, structures or learners are imported.
"""
import itertools
import math
import numpy as np
from .q_kernel import _eigensystem, _projector, _directional_series, _band_series, _series_mul, _series_reciprocal


def _dim(model):
    return model.metadata.dimensionality


def _tr(a):
    return np.trace(a, axis1=-2, axis2=-1)


def literal_correlator(model, k, q, centred=False, band=0):
    """F_ij at finite q (uncentred at k, or centred at c = k): array (..., d, d)."""
    k = np.asarray(k, dtype=float)
    q = np.broadcast_to(np.asarray(q, dtype=float), k.shape)
    d = _dim(model)
    if centred:
        lo, hi, mid = k-q/2, k+q/2, k
    else:
        lo, hi, mid = k, k+q, k+q/2
    p_lo = _projector(_eigensystem(model.hamiltonian(lo))[1], band)
    p_hi = _projector(_eigensystem(model.hamiltonian(hi))[1], band)
    j = [model.derivative(mid, a) for a in range(d)]
    return np.stack([np.stack([_tr(p_lo@j[a]@p_hi@j[b]) for b in range(d)], -1) for a in range(d)], -2)


def directional_series(model, k, direction, order=4, centred=False, band=0):
    """Exact coefficients X_m, m <= order, of F_ij[k, t n] (or of the centred F) = sum_m X_m t^m: list of (..., d, d)."""
    k = np.asarray(k, dtype=float)
    n = np.asarray(direction, dtype=float)
    d = _dim(model)
    _, p_s, _ = _band_series(_directional_series(model, k, n, None, order), band, order)   # P[k + s n]
    if centred:
        p_lo = [p*(-.5)**m for m, p in enumerate(p_s)]
        p_hi = [p*.5**m for m, p in enumerate(p_s)]
        currents = [[model.derivative(k, a)]+[0*p_s[0]]*order for a in range(d)]
    else:
        p_lo = [_projector(_eigensystem(model.hamiltonian(k))[1], band)]+[0*p_s[0]]*order
        p_hi = p_s
        currents = [[c*.5**m for m, c in enumerate(_directional_series(model, k, n, None, order, a))] for a in range(d)]
    out = [np.zeros(k.shape[:-1]+(d, d), dtype=complex) for _ in range(order+1)]
    for a, b in itertools.product(range(d), repeat=2):
        chain = _series_mul(_series_mul(_series_mul(p_lo, currents[a], order), p_hi, order), currents[b], order)
        for m in range(order+1):
            out[m][..., a, b] = _tr(chain[m])
    return out


def finite_q_coefficients(model, k, direction, order=4, h=0.04, m=6, centred=False, band=0):
    """Coefficients of t^0..t^order of the literal correlator along t*direction, from 2m + 1 points t = j h."""
    n = np.asarray(direction, dtype=float)
    ts = h*np.arange(-m, m+1)
    samples = np.stack([literal_correlator(model, k, t*n, centred, band) for t in ts], axis=-1)
    inverse = np.linalg.inv(np.vander(ts, 2*m+1, increasing=True))
    coefficients = np.einsum('cj,...j->...c', inverse, samples)
    return [coefficients[..., c] for c in range(order+1)]


def multisets(d, n):
    return list(itertools.combinations_with_replacement(range(d), n))


def _factorial(index):
    return math.prod(math.factorial(index.count(a)) for a in set(index))


def polarization_directions(d, n, oversample=2):
    """Fixed directions for polarizing a rank-n symmetric tensor: n + 1 angles in 2D; a spread set in 3D."""
    if d == 2:
        return [np.array([np.cos(t), np.sin(t)]) for t in np.pi*(np.arange(n+1)+.3)/(n+1)]
    count = oversample*len(multisets(d, n))
    golden = np.pi*(3-np.sqrt(5))
    out = []
    for i in range(count):                      # Fibonacci points on the upper half sphere
        z = 1-(i+.5)/count
        r = np.sqrt(1-z*z)
        out.append(np.array([r*np.cos(golden*i), r*np.sin(golden*i), z]))
    return out


def polarize(values, directions, n):
    """Tensor components X_{ij,alpha} (..., d, d, n_alpha) from directional values [(..., d, d) per direction].

    values[l] = sum_alpha (n!/alpha!) X_alpha prod_{a in alpha} directions[l][a]; least squares when
    there are more directions than components. Also returns the condition number of the system.
    """
    d = len(directions[0])
    alphas = multisets(d, n)
    a = np.array([[math.factorial(n)/_factorial(al)*math.prod(u[x] for x in al) for al in alphas] for u in directions])
    pinv = np.linalg.pinv(a)
    stacked = np.stack(values, axis=-1)
    return np.einsum('cl,...l->...c', pinv, stacked), float(np.linalg.cond(a))


def integrand_laurent(model, k, direction, max_power=2, band=0):
    """Exact Laurent coefficients of S_ij[k, t n] for powers t^-2 .. t^max_power: {power: (..., d, d)}.

    eps^V[k] - eps^V[k + t n] = -t (e_1 + e_2 t + ...), so F/(...)^2 = t^-2 F (e_1 + e_2 t + ...)^-2.
    Undefined where e_1 = v^V.n vanishes.
    """
    k = np.asarray(k, dtype=float)
    n = np.asarray(direction, dtype=float)
    length = max_power+3
    f = directional_series(model, k, n, length, False, band)
    eps, _, _ = _band_series(_directional_series(model, k, n, None, length), band, length)
    inv = _series_reciprocal([eps[m+1] for m in range(length)], length-1)
    inv2 = _series_mul(inv, inv, length-1, matrix=False)
    g = [sum(f[i]*inv2[m-i][..., None, None] for i in range(m+1)) for m in range(length)]
    swap = lambda x: np.swapaxes(x, -1, -2)
    return {m-2: -1j*(g[m]-(-1)**(m-2)*swap(g[m])) for m in range(length)}
