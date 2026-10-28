"""Pair-resolved interband Kubo summand of a non-degenerate multiband model at finite q (Phase 3b), raw labels.

Manuscript Eq. (23) in the static limit (e = hbar = 1), the (nu, gamma) summand at fixed k:
    Y^{nu gamma}_ij[k, q] = -i (F^{nu gamma}_ij[k, q]/(eps^nu[k] - eps^gamma[k + q])^2
                                - F^{nu gamma}_ji[k, -q]/(eps^nu[k] - eps^gamma[k - q])^2),
    F^{alpha beta}_ij[k, q] = Tr[P^alpha[k] d_iH[k + q/2] P^beta[k + q] d_jH[k + q/2]],
so that sigma_ij[q] = (1/S) sum_k sum_{nu occ} sum_{gamma unocc} Y^{nu gamma}_ij[k, q]. Bands are ordered by
energy (code index 0 .. n-1) at every momentum; every band must stay non-degenerate. The prefactor -i is part of
the label. Any ordered pair nu != gamma is allowed (the summand does not depend on which bands are occupied).

finite_q_coefficients interpolates the literal summand along q = t n at 2m + 1 points t = j h (polynomial of
degree 2m); polarization_directions/polarize (from intraband_index) turn directional coefficients into tensor
components Y_{ij,alpha}. Raw label module: no geometry, structures or learners are imported.
"""
import numpy as np
from .intraband_index import multisets, polarization_directions, polarize  # noqa: F401


def _tr(a):
    return np.trace(a, axis1=-2, axis2=-1)


def _bands(model, k):
    e, u = np.linalg.eigh(model.hamiltonian(k))
    return e, u


def _proj(u, b):
    return u[..., :, b, None]*u[..., None, :, b].conj()


def literal_correlator(model, k, q, alpha, beta):
    """F^{alpha beta}_ij[k, q], array (..., d, d)."""
    k = np.asarray(k, dtype=float)
    q = np.broadcast_to(np.asarray(q, dtype=float), k.shape)
    d = model.metadata.dimensionality
    _, u0 = _bands(model, k)
    _, u1 = _bands(model, k+q)
    pa, pb = _proj(u0, alpha), _proj(u1, beta)
    j = [model.derivative(k+q/2, a) for a in range(d)]
    return np.stack([np.stack([_tr(pa@j[a]@pb@j[b]) for b in range(d)], -1) for a in range(d)], -2)


def literal_summand(model, k, q, nu, gamma):
    """Y^{nu gamma}_ij[k, q], array (..., d, d)."""
    k = np.asarray(k, dtype=float)
    q = np.broadcast_to(np.asarray(q, dtype=float), k.shape)
    e0 = _bands(model, k)[0][..., nu]
    ep = _bands(model, k+q)[0][..., gamma]
    em = _bands(model, k-q)[0][..., gamma]
    fp = literal_correlator(model, k, q, nu, gamma)
    fm = np.swapaxes(literal_correlator(model, k, -q, nu, gamma), -1, -2)
    return -1j*(fp/((e0-ep)**2)[..., None, None]-fm/((e0-em)**2)[..., None, None])


def finite_q_coefficients(model, k, direction, nu, gamma, order=2, h=0.02, m=5):
    """Coefficients of t^0 .. t^order of Y^{nu gamma}_ij[k, t n], from 2m + 1 points t = j h: list of (..., d, d)."""
    n = np.asarray(direction, dtype=float)
    ts = h*np.arange(-m, m+1)
    samples = np.stack([literal_summand(model, k, t*n, nu, gamma) for t in ts], axis=-1)
    inverse = np.linalg.inv(np.vander(ts, 2*m+1, increasing=True))
    coefficients = np.einsum('cj,...j->...c', inverse, samples)
    return [coefficients[..., c] for c in range(order+1)]
