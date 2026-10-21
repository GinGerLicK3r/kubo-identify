"""The Q1 S2 two-band family (docs/PHYSICS.md) with exact Hamiltonian jets of any order.

H(k) = d0 I + d.sigma with
  d0 = a sin x + b sin y + c sin(x+y)
  dx = s [tx sin x + u sin(x+y)],  dy = s [ty sin y + v sin(x-y)]
  dz = s [m + zx cos x + zy cos y + zm cos(x+y)]
Every term is coef * sin(nu.k + phase), so d^A of it is
coef * prod_{a in A} nu_a * sin(nu.k + phase + |A| pi/2). Same formula as the
collaborator's q1_discovery_model.matrices (checked in tests), but without its
H1-H6 restriction. Study code in the user's lane, not library code.
"""
import numpy as np
from qgeom.core.model import ModelMetadata
from qgeom.core.two_band import matrix

KEYS = ('s', 'tx', 'ty', 'u', 'v', 'm', 'zx', 'zy', 'zm', 'a', 'b', 'c')
HALF_PI = np.pi/2


def _terms(p):
    """(component, coefficient, nu, phase) for every trigonometric term."""
    s = p['s']
    return [('d0', p['a'], (1, 0), 0.), ('d0', p['b'], (0, 1), 0.), ('d0', p['c'], (1, 1), 0.),
            ('dx', s*p['tx'], (1, 0), 0.), ('dx', s*p['u'], (1, 1), 0.),
            ('dy', s*p['ty'], (0, 1), 0.), ('dy', s*p['v'], (1, -1), 0.),
            ('dz', s*p['zx'], (1, 0), HALF_PI), ('dz', s*p['zy'], (0, 1), HALF_PI),
            ('dz', s*p['zm'], (1, 1), HALF_PI)]


def jet(k, axes, p):
    """d^axes H at momenta k (..., 2); axes is a tuple of 0/1, () gives H."""
    k = np.asarray(k, dtype=float)
    comp = {name: np.zeros(k.shape[:-1]) for name in ('d0', 'dx', 'dy', 'dz')}
    if not axes:
        comp['dz'] = comp['dz']+p['s']*p['m']
    for name, coef, nu, phase in _terms(p):
        factor = coef*np.prod([nu[a] for a in axes]) if axes else coef
        if factor != 0:
            comp[name] = comp[name]+factor*np.sin(k[..., 0]*nu[0]+k[..., 1]*nu[1]+phase+len(axes)*HALF_PI)
    return matrix(comp['d0'], comp['dx'], comp['dy'], comp['dz'])


class S2Model:
    """HamiltonianModel with the optional hamiltonian_jet capability (any order)."""

    def __init__(self, params):
        self.params = {k: float(params[k]) for k in KEYS}
        self.metadata = ModelMetadata(2, ((-np.pi, np.pi), (-np.pi, np.pi)), dict(self.params), 2,
                                      {'lower': 'occupied', 'upper': 'empty'})

    def hamiltonian(self, k, params=None):
        return jet(k, (), self.params)

    def derivative(self, k, axis, params=None):
        return jet(k, (axis,), self.params)

    def hamiltonian_jet(self, k, axes, params=None):
        return jet(k, tuple(axes), self.params)


def grid(n):
    """k with shape (n, n, 2): axis 0 = kx, axis 1 = ky, k[j] = -pi + 2 pi j/n."""
    points = -np.pi+2*np.pi*np.arange(n)/n
    x, y = np.meshgrid(points, points, indexing='ij')
    return np.stack((x, y), axis=-1)
