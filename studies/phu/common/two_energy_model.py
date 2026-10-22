"""Two-energy Bloch Hamiltonians H[k] = eps^C[k] 1 - Delta[k] P[k] with exact jets of any order (Phase 2b).

The model class of the Phase 2b specification (the user's intraband form, handwritten notes p. 12):
- P = |V><V| is the lowest-band projector of a random smooth n x n Fourier Hamiltonian H0[k] with a
  gap (fourier_model.random_model); only P is used, the energies of H0 are discarded;
- eps^V[k] and Delta[k] > 0 are independent random smooth periodic scalars (Fourier series over
  HARMONICS[d]), and eps^C = eps^V + Delta.
So H has exactly two energies: eps^V (band 0, the occupied band V) and eps^C (n - 1 degenerate
states). For n >= 3 the shape tensor K^{a'}_ij and the mixed Berry curvature Omega_tilde_{aa'} of P
are generic; for n = 2 they are absent.

Jets: d^A H = d^A eps^C 1 - sum_{B + C = A} d^B Delta d^C P (Leibniz over derivative positions), with
d^C P from the exact projector recursion applied to H0 (geometry.projector_jets) and the scalar jets
d^A cos(nu.k + phase) = prod_{a in A} nu_a cos(nu.k + phase + |A| pi/2). Study code.
"""
import itertools
import numpy as np
from qgeom.core.model import ModelMetadata
from qgeom.geometry.projector_jets import model_jets, projector_jets, multi_indices
from fourier_model import FourierModel, random_model

HARMONICS = {2: ((1, 0), (0, 1), (1, 1), (1, -1), (2, 0), (0, 2)),
             3: ((1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 0), (1, -1, 0), (0, 1, 1), (0, 1, -1), (1, 0, 1), (1, 0, -1),
                 (2, 0, 0), (0, 2, 0), (0, 0, 2))}
HALF_PI = np.pi/2
DEFAULT_ORDER = 5


def random_scalar(rng, dimension, scale, second_scale=0.45):
    """[[nu, c_nu, s_nu], ...]: f[k] = sum_nu c_nu cos(nu.k) + s_nu sin(nu.k), second harmonics scaled down."""
    return [[list(nu), *(float(scale*(second_scale if max(map(abs, nu)) == 2 else 1.)*rng.normal()) for _ in range(2))]
            for nu in HARMONICS[dimension]]


def scalar_jet(series, offset, k, axes):
    k = np.asarray(k, dtype=float)
    total = np.full(k.shape[:-1], float(offset) if not axes else 0.)
    for nu, c, s in series:
        factor = np.prod([nu[a] for a in axes]) if axes else 1.
        if factor == 0:
            continue
        phase = k@np.asarray(nu, dtype=float)+len(axes)*HALF_PI
        total = total+factor*(c*np.cos(phase)+s*np.sin(phase))
    return total


def h0_terms(model):
    """Serializable Fourier terms of a FourierModel: [[nu, Re[M_nu], Im[M_nu]], ...]."""
    return [[np.asarray(nu).tolist(), m.real.tolist(), m.imag.tolist()] for nu, m in model.terms]


def h0_model(terms):
    return FourierModel([(np.array(nu), np.array(re)+1j*np.array(im)) for nu, re, im in terms])


def random_parameters(rng, bands, dimension, h0_seed, h0_spread, delta_min, eps_scale=0.8, delta_scale=0.4, grid_n=None):
    """Draw eps^V, Delta (shifted so that its grid minimum equals delta_min) and H0 = random_model(bands, h0_seed)."""
    eps = random_scalar(rng, dimension, eps_scale)
    delta = random_scalar(rng, dimension, delta_scale)
    grid_n = grid_n or (128 if dimension == 2 else 32)
    k = grid(grid_n, dimension).reshape(-1, dimension)
    offset = float(delta_min-scalar_jet(delta, 0., k, ()).min())
    h0 = random_model(bands, h0_seed, spread=h0_spread, dimension=dimension)
    return dict(family='two_energy', dimension=dimension, bands=bands, epsV=eps, Delta=delta, Delta_offset=offset,
                h0_seed=int(h0_seed), h0_spread=float(h0_spread), h0_terms=h0_terms(h0))


def grid(n, dimension=2):
    points = -np.pi+2*np.pi*np.arange(n)/n
    return np.stack(np.meshgrid(*(dimension*[points]), indexing='ij'), axis=-1)


def _splits(index):
    """All (B, C) splitting the positions of a sorted multi-index (both may be empty)."""
    n = len(index)
    for mask in range(2**n):
        yield (tuple(index[i] for i in range(n) if mask >> i & 1),
               tuple(index[i] for i in range(n) if not mask >> i & 1))


class TwoEnergyModel:
    """H = eps^C 1 - Delta P; band 0 is V (energy eps^V), bands 1..n-1 are degenerate at eps^C."""

    def __init__(self, params):
        self.params = params
        self.dimension, self.bands = params['dimension'], params['bands']
        self.h0 = h0_model(params['h0_terms'])
        self.metadata = ModelMetadata(self.dimension, ((-np.pi, np.pi),)*self.dimension, {}, self.bands,
                                      {'band 0': 'V (occupied)', 'bands 1..n-1': 'degenerate at eps^C'})
        self._cache = (None, -1, None)

    # Scalars --------------------------------------------------------------------------------
    def eps_v(self, k, axes=()):
        return scalar_jet(self.params['epsV'], 0., k, tuple(axes))

    def delta(self, k, axes=()):
        return scalar_jet(self.params['Delta'], self.params['Delta_offset'], k, tuple(axes))

    def eps_c(self, k, axes=()):
        return self.eps_v(k, axes)+self.delta(k, axes)

    # Projector ------------------------------------------------------------------------------
    def projector_jets(self, k, order=DEFAULT_ORDER):
        """{(): P, A: d^A P} for |A| <= order, exact (projector recursion on H0), cached for the last k."""
        k = np.asarray(k, dtype=float)
        key = (k.shape, hash(k.tobytes()))
        if self._cache[0] != key or self._cache[1] < order:
            indices = multi_indices(self.dimension, order)
            jets = model_jets(self.h0, k, {}, indices)
            e, u = np.linalg.eigh(jets[()])
            self._cache = (key, order, projector_jets(e, u, jets, 0, indices))
        return self._cache[2]

    # Hamiltonian protocol -------------------------------------------------------------------
    def hamiltonian_jet(self, k, axes, params=None):
        axes = tuple(sorted(axes))
        pj = self.projector_jets(k, max(DEFAULT_ORDER, len(axes)))
        out = self.eps_c(k, axes)[..., None, None]*np.eye(self.bands)
        for b, c in _splits(axes):
            out = out-self.delta(k, b)[..., None, None]*pj[c]
        return out

    def hamiltonian(self, k, params=None):
        return self.hamiltonian_jet(k, ())

    def derivative(self, k, axis, params=None):
        return self.hamiltonian_jet(k, (axis,))


def p_gap(params, n=None):
    """Minimum gap of H0 between its band 0 and band 1 on a grid (sets how fast P varies)."""
    d = params['dimension']
    k = grid(n or (64 if d == 2 else 20), d).reshape(-1, d)
    e = np.linalg.eigvalsh(h0_model(params['h0_terms']).hamiltonian(k))
    return float((e[:, 1]-e[:, 0]).min())


def characterize(params):
    d = params['dimension']
    model = TwoEnergyModel(params)
    k = grid(128 if d == 2 else 32, d).reshape(-1, d)
    delta = model.delta(k)
    v = np.stack([model.eps_v(k, (a,)) for a in range(d)], -1)
    return dict(delta_min=float(delta.min()), delta_max=float(delta.max()), p_gap=p_gap(params),
                velocity_rms=float(np.sqrt(np.mean(v**2))))
