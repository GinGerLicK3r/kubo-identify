"""Reduced static interband kernel K_ij(k, q) at finite q, and its Taylor coefficients in q.

[M] Eqs. (3), (4), (12), with the occupied state at k, the empty state at k+q and
the midpoint currents J_i = d_i H at k+q/2 (the routing is part of the definition):

    F_ij(k,q) = Tr[P_V(k) J_i(k+q/2) P_C(k+q) J_j(k+q/2)]
    G_ij(k,q) = F_ij(k,q) / [eps_V(k) - eps_C(k+q)]^2
    K_ij(k,q) = -i [G_ij(k,q) - G_ji(k,-q)],   K_S = (K_xy+K_yx)/2,  K_A = (K_xy-K_yx)/2

Two independent routes to the coefficients of K along q = t n:
  (a) finite_q_coefficients: the literal kernel at several small t, Richardson in t^2;
  (b) taylor_coefficients: Rayleigh-Schroedinger perturbation series of the empty
      band at k + t n from the analytic jets d^A H, combined by series arithmetic.
Raw label module: it imports no geometry, structures or learners.
"""
import itertools
import math
import numpy as np

AXES = 'xy'


def _eigensystem(h):
    """Single point of diagonalization (tests patch it to apply random gauges)."""
    return np.linalg.eigh(h)


def _dagger(a):
    return np.swapaxes(a.conj(), -1, -2)


def _projector(vectors, band):
    v = vectors[..., :, band]
    return v[..., :, None]*v.conj()[..., None, :]


def _check(model, k, occupied, empty):
    k = np.asarray(k, dtype=float)
    if k.ndim < 1 or k.shape[-1] != model.metadata.dimensionality:
        raise ValueError('k must end in the model dimensionality')
    if occupied == empty:
        raise ValueError('Interband kernel needs distinct occupied and empty bands')
    return k


def _g(model, params, k, q, i, j, occupied, empty):
    """G_ij(k, q) of the literal formula."""
    e0, u0 = _eigensystem(model.hamiltonian(k, params))
    eq, uq = _eigensystem(model.hamiltonian(k+q, params))
    mid = k+q/2
    ji, jj = model.derivative(mid, i, params), model.derivative(mid, j, params)
    f = np.trace(_projector(u0, occupied)@ji@_projector(uq, empty)@jj, axis1=-2, axis2=-1)
    return f/(e0[..., occupied]-eq[..., empty])**2


def kernel(model, k, q, params=None, occupied=0, empty=1):
    """Return K_ij (keys 'xy', 'yx', 'xx', 'yy'), K_S and K_A at momenta k for one q vector."""
    k = _check(model, k, occupied, empty)
    q = np.broadcast_to(np.asarray(q, dtype=float), k.shape)
    out = {}
    for i, j in itertools.product(range(2), repeat=2):
        out[AXES[i]+AXES[j]] = -1j*(_g(model, params, k, q, i, j, occupied, empty)
                                    -_g(model, params, k, -q, j, i, occupied, empty))
    out['S'] = (out['xy']+out['yx'])/2
    out['A'] = (out['xy']-out['yx'])/2
    return out


def finite_q_coefficients(model, k, direction, params=None, steps=(0.02, 0.01, 0.005), occupied=0, empty=1):
    """Route (a): K_A^(0), K_A^(2) and K_S^(1) along q = t*direction from the literal kernel.

    K_A is even and K_S odd in t, so D(t) = (K_A(t)-K_A(0))/t^2 and E(t) = K_S(t)/t are
    even series; Richardson extrapolation in t^2 removes successive powers. Steps must
    halve. Also returns every tableau level for convergence checks.
    """
    steps = tuple(float(s) for s in steps)
    if any(abs(steps[n+1]-steps[n]/2) > 1e-15 for n in range(len(steps)-1)):
        raise ValueError('Richardson steps must halve successively')
    n = np.asarray(direction, dtype=float)
    zero = kernel(model, k, 0*n, params, occupied, empty)
    rows_a, rows_s = [], []
    for t in steps:
        at = kernel(model, k, t*n, params, occupied, empty)
        rows_a.append((at['A']-zero['A'])/t**2)
        rows_s.append(at['S']/t)
    levels_a, levels_s = [rows_a[-1]], [rows_s[-1]]
    for order in range(1, len(steps)):
        factor = 4.**order
        rows_a = [(factor*rows_a[m+1]-rows_a[m])/(factor-1) for m in range(len(rows_a)-1)]
        rows_s = [(factor*rows_s[m+1]-rows_s[m])/(factor-1) for m in range(len(rows_s)-1)]
        levels_a.append(rows_a[-1])
        levels_s.append(rows_s[-1])
    return dict(KA0=zero['A'], KA2=rows_a[0], KS1=rows_s[0], KA2_levels=levels_a, KS1_levels=levels_s,
                KS0=zero['S'], steps=steps)


# ---------------------------------------------------------------- route (b)

def _series_mul(a, b, order, matrix=True):
    out = []
    for m in range(order+1):
        terms = [a[i]@b[m-i] if matrix else a[i]*b[m-i] for i in range(m+1)]
        out.append(sum(terms[1:], terms[0]))
    return out


def _series_reciprocal(a, order):
    """1/a for a scalar series with a[0] != 0."""
    out = [1/a[0]]
    for m in range(1, order+1):
        out.append(-sum(a[i]*out[m-i] for i in range(1, m+1))/a[0])
    return out


def _directional_series(model, k, n, params, order, extra_axis=None):
    """Taylor coefficients in s of H(k+s n) (extra_axis=None) or of d_axis H(k+s n)."""
    out = []
    for m in range(order+1):
        total = 0
        for index in itertools.combinations_with_replacement(range(len(n)), m):
            weight = np.prod([n[a] for a in index])/np.prod([math.factorial(index.count(a)) for a in set(index)])
            if weight == 0:
                continue
            axes = tuple(sorted(index+((extra_axis,) if extra_axis is not None else ())))
            total = total+weight*model.hamiltonian_jet(k, axes, params)
        if np.isscalar(total):
            total = np.zeros_like(model.hamiltonian(k, params))
        out.append(total)
    return out


def _band_series(h_series, band, order):
    """Rayleigh-Schroedinger series of eps_band and P_band for H(t) = sum h_m t^m."""
    e, u = _eigensystem(h_series[0])
    ud = _dagger(u)
    h = [ud@hm@u for hm in h_series]          # eigenbasis of H(0)
    nb = e.shape[-1]
    other = np.arange(nb) != band
    denom = np.where(other, e-e[..., band, None], 1.)
    vec = [np.zeros(e.shape, dtype=complex)]
    vec[0][..., band] = 1
    energy = [e[..., band]]
    for m in range(1, order+1):
        energy.append(sum(np.einsum('...j,...j->...', h[j][..., band, :], vec[m-j]) for j in range(1, m+1)))
        rhs = sum(energy[j][..., None]*vec[m-j]-np.einsum('...ab,...b->...a', h[j], vec[m-j]) for j in range(1, m+1))
        vec.append(np.where(other, rhs/denom, 0))
    outer = [sum(vec[i][..., :, None]*vec[m-i].conj()[..., None, :] for i in range(m+1)) for m in range(order+1)]
    norm = [sum(np.einsum('...a,...a->...', vec[m-i].conj(), vec[i]) for i in range(m+1)) for m in range(order+1)]
    inv = _series_reciprocal(norm, order)
    projector = [sum(outer[i]*inv[m-i][..., None, None] for i in range(m+1)) for m in range(order+1)]
    return [x.real for x in energy], [u@p@ud for p in projector], e


def taylor_coefficients(model, k, direction, params=None, order=2, occupied=0, empty=1):
    """Route (b): coefficients K_m of K(k, t*direction) = sum_m K_m t^m, m <= order.

    Needs model.hamiltonian_jet(k, axes, params) up to order+1. Returns per-component
    lists ('xy', 'yx', 'xx', 'yy', 'S', 'A'), each of length order+1.
    """
    k = _check(model, k, occupied, empty)
    if not hasattr(model, 'hamiltonian_jet'):
        raise ValueError('Taylor route needs model.hamiltonian_jet')
    n = np.asarray(direction, dtype=float)
    e0, u0 = _eigensystem(model.hamiltonian(k, params))
    p_v = _projector(u0, occupied)
    eps_c, p_c, _ = _band_series(_directional_series(model, k, n, params, order), empty, order)
    gap = [e0[..., occupied]-eps_c[0]]+[-x for x in eps_c[1:]]
    inv_gap = _series_reciprocal(gap, order)
    inv_gap2 = _series_mul(inv_gap, inv_gap, order, matrix=False)
    # Currents at k + (t/2) n: coefficient m picks up (1/2)^m.
    currents = [[c*0.5**m for m, c in enumerate(_directional_series(model, k, n, params, order, axis))]
                for axis in range(2)]
    g = {}
    for i, j in itertools.product(range(2), repeat=2):
        chain = _series_mul(_series_mul([p_v]+[0*p_v]*order, currents[i], order), p_c, order)
        chain = _series_mul(chain, currents[j], order)
        f = [np.trace(c, axis1=-2, axis2=-1) for c in chain]
        g[(i, j)] = _series_mul(f, inv_gap2, order, matrix=False)
    out = {}
    for i, j in itertools.product(range(2), repeat=2):
        # G_ji(k, -q) has coefficients (-1)^m g_ji,m.
        out[AXES[i]+AXES[j]] = [-1j*(g[(i, j)][m]-(-1)**m*g[(j, i)][m]) for m in range(order+1)]
    out['S'] = [(a+b)/2 for a, b in zip(out['xy'], out['yx'])]
    out['A'] = [(a-b)/2 for a, b in zip(out['xy'], out['yx'])]
    return out


class QKernelObservable:
    """RawObservable adapter: Re of the t^order coefficient of K_A or K_S along a direction."""

    def __init__(self, channel='A', order=2, direction=(1., 0.)):
        self.channel, self.order, self.direction = channel, order, tuple(direction)

    def evaluate_pointwise(self, model, state, config):
        return taylor_coefficients(model, state.k, self.direction, state.params, self.order)[self.channel][self.order]

    def tensor_metadata(self):
        return dict(kernel='Nguyen-Kozii reduced static interband kernel K_ij(k,q), [M] Eqs. (3), (4), (12)',
                    tensor=['x', 'y'], symmetrization='A: (xy-yx)/2; S: (xy+yx)/2', channel=self.channel,
                    momentum_limit=f'coefficient of t^{self.order}, q = t*{self.direction}',
                    frequency_limit='static reduced', occupation='band 0 full; band 1 empty',
                    routing='occupied k, empty k+q, currents k+q/2', broadening=None, temperature=0,
                    units='e=hbar=a=1', target_extraction='Taylor series (perturbation theory) from analytic jets')
