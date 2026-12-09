"""Generic Fourier-series Hamiltonians H[k] = sum_nu M_nu exp(i nu.k) with exact jets of any order.

Used for embedding checks (the lowest band of random n x n Hamiltonians), for the
Qi-Wu-Zhang model and for random 3D two-band models. Study code in the user's lane
(a core/ version needs the collaborator's agreement).
"""
import numpy as np
from qgeom.core.model import ModelMetadata


class FourierModel:
    def __init__(self, terms):
        self.terms = terms
        dimension = len(terms[0][0])
        self.metadata = ModelMetadata(dimension, ((-np.pi, np.pi),)*dimension, {}, terms[0][1].shape[0])

    def hamiltonian_jet(self, k, axes, params=None):
        k = np.asarray(k)
        out = np.zeros(k.shape[:-1]+self.terms[0][1].shape, dtype=complex)
        for nu, matrix in self.terms:
            factor = np.prod([1j*nu[a] for a in axes]) if axes else 1.
            if factor != 0:
                out = out+(factor*np.exp(1j*(k@np.asarray(nu, dtype=float))))[..., None, None]*matrix
        return out

    def hamiltonian(self, k, params=None):
        return self.hamiltonian_jet(k, ())

    def derivative(self, k, axis, params=None):
        return self.hamiltonian_jet(k, (axis,))


NEIGHBOURS = {2: ((1, 0), (0, 1), (1, 1), (1, -1), (2, 0), (0, 2)),
              3: ((1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 0), (0, 1, 1), (1, 0, 1), (1, -1, 0), (0, 1, -1))}


def random_model(nb, seed, spread=2.5, dimension=2):
    """Random Hermitian lattice model; band 0 is usually well isolated."""
    rng = np.random.default_rng(seed)
    terms = {(0,)*dimension: np.diag(np.linspace(-spread, spread, nb)).astype(complex)}
    for nu in NEIGHBOURS[dimension]:
        a = (rng.normal(size=(nb, nb))+1j*rng.normal(size=(nb, nb)))*0.35/(1+sum(abs(x) for x in nu))
        terms[nu] = a
        terms[tuple(-x for x in nu)] = a.conj().T
    return FourierModel([(np.array(nu), m) for nu, m in terms.items()])


def qwz_model(m):
    """Qi-Wu-Zhang: H = sin kx sigma_x + sin ky sigma_y + (m + cos kx + cos ky) sigma_z."""
    sx = np.array([[0, 1], [1, 0]], complex)
    sy = np.array([[0, -1j], [1j, 0]])
    sz = np.diag([1., -1.]).astype(complex)
    terms = {(0, 0): m*sz}
    for nu, sin_matrix in (((1, 0), sx), ((0, 1), sy)):
        minus = (-nu[0], -nu[1])
        terms[nu] = terms.get(nu, 0)+sin_matrix/(2j)+sz/2
        terms[minus] = terms.get(minus, 0)-sin_matrix/(2j)+sz/2
    return FourierModel([(np.array(nu), mat) for nu, mat in terms.items()])


def grid(n, dimension=2):
    points = -np.pi+2*np.pi*np.arange(n)/n
    return np.stack(np.meshgrid(*(dimension*[points]), indexing='ij'), axis=-1)
