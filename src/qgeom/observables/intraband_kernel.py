"""Intraband correlator F^{VV}_ij[k, q] and integrand K^{VV}_ij[k, q] (Phase 2), raw labels.

Manuscript Eq. (3) with alpha = beta = V and the midpoint current, manuscript Eq. (4):

    F^{VV}_ij[k, q] = Tr[P[k] d_iH[k + q/2] P[k + q] d_jH[k + q/2]],   P = |V><V|, V = band 0
    G^{VV}_ij[k, q] = F^{VV}_ij[k, q] / (eps^V[k] - eps^V[k + q])^2
    K^{VV}_ij[k, q] = -i (G^{VV}_ij[k, q] - G^{VV}_ji[k, -q])

Two independent routes to the Taylor coefficients of F along q = t n (any direction n):
  (a) finite_q_coefficients: the literal correlator at t = j h, j = -m..m, interpolated by
      a polynomial of degree 2m;
  (b) taylor_coefficients: Rayleigh-Schroedinger series of the occupied band at k + t n
      from the analytic jets d^A H (shared series code with q_kernel), combined by series
      arithmetic.
The Laurent coefficients of K^{VV} along n follow either exactly from route (b)
(kernel_laurent_series) or from fitting t^2 K at finite t (finite_q_laurent).
Raw label module: no geometry, structures or learners are imported.
"""
import itertools
import numpy as np
from .q_kernel import _eigensystem, _projector, _check, _directional_series, _band_series, _series_mul, _series_reciprocal

AXES = 'xy'


def correlator(model, k, q, params=None, band=0):
    """F^{VV}_ij[k, q] for i, j in {x, y}, keys 'xx', 'xy', 'yx', 'yy'."""
    k = _check(model, k, band, band+1)
    q = np.broadcast_to(np.asarray(q, dtype=float), k.shape)
    _, u0 = _eigensystem(model.hamiltonian(k, params))
    _, uq = _eigensystem(model.hamiltonian(k+q, params))
    p0, pq = _projector(u0, band), _projector(uq, band)
    mid = k+q/2
    j = [model.derivative(mid, a, params) for a in range(2)]
    return {AXES[a]+AXES[b]: np.trace(p0@j[a]@pq@j[b], axis1=-2, axis2=-1) for a, b in itertools.product(range(2), repeat=2)}


def kernel(model, k, q, params=None, band=0):
    """K^{VV}_ij[k, q] at finite q (keys as in correlator, plus 'S' and 'A')."""
    k = _check(model, k, band, band+1)
    q = np.broadcast_to(np.asarray(q, dtype=float), k.shape)
    e0 = _eigensystem(model.hamiltonian(k, params))[0][..., band]
    out = {}
    plus, minus = correlator(model, k, q, params, band), correlator(model, k, -q, params, band)
    ep = _eigensystem(model.hamiltonian(k+q, params))[0][..., band]
    em = _eigensystem(model.hamiltonian(k-q, params))[0][..., band]
    for key in plus:
        out[key] = -1j*(plus[key]/(e0-ep)**2-minus[key[::-1]]/(e0-em)**2)
    out['S'] = (out['xy']+out['yx'])/2
    out['A'] = (out['xy']-out['yx'])/2
    return out


def finite_q_coefficients(model, k, direction, params=None, h=0.05, m=6, order=4, band=0):
    """Route (a): F^{(n)} along q = t*direction for n <= order, from 2m + 1 points t = j h."""
    n = np.asarray(direction, dtype=float)
    ts = h*np.arange(-m, m+1)
    samples = [correlator(model, k, t*n, params, band) for t in ts]
    vander = np.vander(ts, 2*m+1, increasing=True)
    inverse = np.linalg.inv(vander)
    out = {}
    for key in samples[0]:
        stacked = np.stack([s[key] for s in samples], axis=-1)
        coefficients = np.einsum('cj,...j->...c', inverse, stacked)
        out[key] = [coefficients[..., c] for c in range(order+1)]
    return out


def taylor_coefficients(model, k, direction, params=None, order=4, band=0):
    """Route (b): coefficients F_m, m <= order, of F^{VV}_ij[k, t*direction] = sum_m F_m t^m.

    Needs model.hamiltonian_jet(k, axes, params) up to order+1. Also returns the series of
    eps^V[k + t n] ('epsV') for the energy denominators.
    """
    k = _check(model, k, band, band+1)
    if not hasattr(model, 'hamiltonian_jet'):
        raise ValueError('Taylor route needs model.hamiltonian_jet')
    n = np.asarray(direction, dtype=float)
    _, u0 = _eigensystem(model.hamiltonian(k, params))
    p0 = _projector(u0, band)
    eps_v, p_t, _ = _band_series(_directional_series(model, k, n, params, order), band, order)
    currents = [[c*0.5**m for m, c in enumerate(_directional_series(model, k, n, params, order, axis))]
                for axis in range(2)]
    out = {}
    for a, b in itertools.product(range(2), repeat=2):
        chain = _series_mul(_series_mul([p0]+[0*p0]*order, currents[a], order), p_t, order)
        chain = _series_mul(chain, currents[b], order)
        out[AXES[a]+AXES[b]] = [np.trace(c, axis1=-2, axis2=-1) for c in chain]
    out['epsV'] = eps_v
    return out


def kernel_laurent_series(model, k, direction, params=None, max_power=2, band=0):
    """Exact Laurent coefficients of K^{VV}_ij[k, t n] for powers t^-2 .. t^max_power.

    eps^V[k] - eps^V[k + t n] = -t (e_1 + e_2 t + ...), so G = t^-2 F (e_1 + e_2 t + ...)^-2.
    Power p needs F up to t^(p+2) and eps^V up to t^(p+3). Undefined where e_1 = v^V.n
    vanishes. Returns {key: {power: array}} for 'xx', 'xy', 'yx', 'yy', 'S', 'A'.
    """
    length = max_power+3                                         # g_0 .. g_{max_power+2}
    series = taylor_coefficients(model, k, direction, params, length, band)
    eps = series['epsV']
    shifted = [eps[m+1] for m in range(length)]                 # e_1, e_2, ... (t^0 coefficient first)
    inv = _series_reciprocal(shifted, length-1)
    inv2 = _series_mul(inv, inv, length-1, matrix=False)
    g = {key: _series_mul(series[key][:length], inv2, length-1, matrix=False) for key in ('xx', 'xy', 'yx', 'yy')}
    out = {}
    for key in g:
        rev = key[::-1]
        # G_ij(t) = sum_m g_m t^(m-2);  G_ji(-t) = sum_m g'_m (-t)^(m-2)
        out[key] = {m-2: -1j*(g[key][m]-(-1)**(m-2)*g[rev][m]) for m in range(length)}
    out['S'] = {p: (out['xy'][p]+out['yx'][p])/2 for p in out['xy']}
    out['A'] = {p: (out['xy'][p]-out['yx'][p])/2 for p in out['xy']}
    return out


def finite_q_laurent(model, k, direction, params=None, h=0.02, m=6, band=0):
    """Laurent coefficients of K^{VV} (powers -2 .. 2) from t^2 K at t = j h_k, j = +-1..+-m.

    The step is scaled per point, h_k = h |e_1|/median|e_1| (at most h), with e_1 = v^V.n from
    Hellmann-Feynman, because t^2 K is analytic only for |t| below a radius ~ |v^V.n|.
    """
    k = _check(model, k, band, band+1)
    n = np.asarray(direction, dtype=float)
    _, u0 = _eigensystem(model.hamiltonian(k, params))
    v = u0[..., :, band]
    dn = sum(n[a]*model.derivative(k, a, params) for a in range(len(n)) if n[a])
    e1 = np.abs(np.einsum('...i,...ij,...j->...', v.conj(), dn, v).real)
    hk = h*np.minimum(1., e1/np.median(e1))
    js = np.concatenate((-np.arange(m, 0, -1), np.arange(1, m+1))).astype(float)
    vander = np.vander(js, 2*m, increasing=True)
    inverse = np.linalg.inv(vander)
    samples = [kernel(model, k, (j*hk)[..., None]*n, params, band) for j in js]
    out = {}
    for key in samples[0]:
        stacked = np.stack([(j*hk)**2*s[key] for j, s in zip(js, samples)], axis=-1)
        coefficients = np.einsum('cj,...j->...c', inverse, stacked)
        out[key] = {c-2: coefficients[..., c]/hk**c for c in range(5)}
    return out


class IntrabandObservable:
    """RawObservable adapter: Re or Im of F^{(n)}_{ij, n...n} along a direction."""

    def __init__(self, component='xy', order=2, part='real', direction=(1., 0.)):
        self.component, self.order, self.part, self.direction = component, order, part, tuple(direction)

    def evaluate_pointwise(self, model, state, config):
        value = taylor_coefficients(model, state.k, self.direction, state.params, self.order)[self.component][self.order]
        return value.real if self.part == 'real' else value.imag

    def tensor_metadata(self):
        return dict(kernel='intraband correlator F^VV_ij[k,q], manuscript Eqs. (3), (4) with alpha = beta = V',
                    tensor=['x', 'y'], component=self.component, part=self.part,
                    momentum_limit=f'coefficient of t^{self.order}, q = t*{self.direction}',
                    routing='P[k], currents at k+q/2, P[k+q]', occupation='band 0', broadening=None,
                    temperature=0, units='e=hbar=a=1', target_extraction='Taylor series from analytic jets')
