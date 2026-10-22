"""General two-band Bloch Hamiltonians with first- and second-neighbour harmonics (Phase 2).

H[k] = d0[k] I + dx[k] sigma_x + dy[k] sigma_y + (m + dz[k]) sigma_z, where every component is
a real Fourier series c_nu cos(nu.k) + s_nu sin(nu.k) over
nu in {(1,0), (0,1), (1,1), (1,-1), (2,0), (0,2)}.
Unlike the S2 family (where d_x^3 H = -d_x H and d_y^3 H = -d_y H identically), the second
harmonics make the momentum derivatives of H generic. Exact jets of any order:
d^A cos(nu.k + phase) = prod_{a in A} nu_a cos(nu.k + phase + |A| pi/2). Study code.
"""
import numpy as np
from qgeom.core.model import ModelMetadata
from qgeom.core.two_band import matrix

NUS = ((1, 0), (0, 1), (1, 1), (1, -1), (2, 0), (0, 2))
COMPONENTS = ('d0', 'dx', 'dy', 'dz')
HALF_PI = np.pi/2


def random_coefficients(rng, d0_scale=0.3, second_scale=0.45):
    """{component: [[c_nu, s_nu] for nu in NUS]}; second-neighbour terms scaled down."""
    out = {}
    for comp in COMPONENTS:
        scale = d0_scale if comp == 'd0' else 1.
        out[comp] = [[float(scale*(second_scale if max(abs(x) for x in nu) == 2 else 1.)*rng.normal()) for _ in range(2)]
                     for nu in NUS]
    return out


def jet(k, axes, params):
    k = np.asarray(k, dtype=float)
    comp = {}
    for name in COMPONENTS:
        total = np.zeros(k.shape[:-1])
        for nu, (c, s) in zip(NUS, params['coefficients'][name]):
            factor = np.prod([nu[a] for a in axes]) if axes else 1.
            if factor == 0:
                continue
            phase = k[..., 0]*nu[0]+k[..., 1]*nu[1]+len(axes)*HALF_PI
            total = total+factor*(c*np.cos(phase)+s*np.sin(phase))
        comp[name] = total
    if not axes:
        comp['dz'] = comp['dz']+params['m']
    return matrix(comp['d0'], comp['dx'], comp['dy'], comp['dz'])


class GeneralTwoBand:
    def __init__(self, params):
        self.params = params
        self.metadata = ModelMetadata(2, ((-np.pi, np.pi), (-np.pi, np.pi)), {}, 2, {'lower': 'occupied', 'upper': 'empty'})

    def hamiltonian(self, k, params=None):
        return jet(k, (), self.params)

    def derivative(self, k, axis, params=None):
        return jet(k, (axis,), self.params)

    def hamiltonian_jet(self, k, axes, params=None):
        return jet(k, tuple(axes), self.params)


def lattice_chern(model, n=64):
    """Fukui-Hatsugai-Suzuki Chern number of band 0 (sign as in Omega = iTr[P(d_xP d_yP - d_yP d_xP)])."""
    points = -np.pi+2*np.pi*np.arange(n)/n
    k = np.stack(np.meshgrid(points, points, indexing='ij'), axis=-1)
    _, u = np.linalg.eigh(model.hamiltonian(k))
    v = u[..., :, 0]
    link = lambda axis: (lambda x: x/np.abs(x))(np.sum(v.conj()*np.roll(v, -1, axis=axis), axis=-1))
    ux, uy = link(0), link(1)
    phase = np.angle(ux*np.roll(uy, -1, axis=0)*np.conj(np.roll(ux, -1, axis=1))*np.conj(uy))
    return float(-phase.sum()/(2*np.pi))


def min_gap(model, n=128):
    points = -np.pi+2*np.pi*np.arange(n)/n
    k = np.stack(np.meshgrid(points, points, indexing='ij'), axis=-1)
    e = np.linalg.eigvalsh(model.hamiltonian(k))
    return float((e[..., 1]-e[..., 0]).min())
