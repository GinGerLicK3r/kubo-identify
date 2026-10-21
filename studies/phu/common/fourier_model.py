"""Generic Fourier-series Hamiltonians H(k) = sum_nu M_nu exp(i nu.k) with exact jets of any order.

Used only to test whether geometric identities are specific to two bands.
Study code in the user's lane (a core/ version needs the collaborator's agreement).
"""
import numpy as np
from qgeom.core.model import ModelMetadata


class FourierModel:
    def __init__(self, terms):
        self.terms = terms
        self.metadata = ModelMetadata(2, ((-np.pi, np.pi), (-np.pi, np.pi)), {}, terms[0][1].shape[0])

    def hamiltonian_jet(self, k, axes, params=None):
        k = np.asarray(k)
        out = np.zeros(k.shape[:-1]+self.terms[0][1].shape, dtype=complex)
        for nu, matrix in self.terms:
            factor = np.prod([1j*nu[a] for a in axes]) if axes else 1.
            if factor != 0:
                out = out+(factor*np.exp(1j*(k[..., 0]*nu[0]+k[..., 1]*nu[1])))[..., None, None]*matrix
        return out

    def hamiltonian(self, k, params=None):
        return self.hamiltonian_jet(k, ())

    def derivative(self, k, axis, params=None):
        return self.hamiltonian_jet(k, (axis,))


def random_model(nb, seed, spread=2.5):
    """Random Hermitian lattice model; band 0 is usually well isolated."""
    rng = np.random.default_rng(seed)
    terms = {(0, 0): np.diag(np.linspace(-spread, spread, nb)).astype(complex)}
    for nu in ((1, 0), (0, 1), (1, 1), (1, -1), (2, 0), (0, 2)):
        a = (rng.normal(size=(nb, nb))+1j*rng.normal(size=(nb, nb)))*0.35/(1+abs(nu[0])+abs(nu[1]))
        terms[nu] = a
        terms[(-nu[0], -nu[1])] = a.conj().T
    return FourierModel([(np.array(nu), m) for nu, m in terms.items()])
