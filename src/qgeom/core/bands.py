"""Hermitian eigensystems shared by structural adapters, without observables."""
from dataclasses import dataclass, field
import numpy as np


@dataclass
class BandState:
    energies: np.ndarray
    vectors: np.ndarray
    derivatives: tuple
    context: dict = field(default_factory=dict)

    @property
    def projectors(self):
        return np.einsum('...in,...jn->...nij',self.vectors,self.vectors.conj())


def diagonalize_state(model, state, config):
    matrix = np.asarray(model.hamiltonian(state.k,state.params))
    if matrix.ndim < 2 or matrix.shape[-1] != matrix.shape[-2] or not np.isfinite(matrix).all():
        raise ValueError('Require finite square Hamiltonian')
    if not np.allclose(matrix,matrix.swapaxes(-1,-2).conj(),rtol=1e-12,atol=1e-12):
        raise ValueError('Hamiltonian is not Hermitian')
    if model.metadata.band_count is not None and matrix.shape[-1] != model.metadata.band_count:
        raise ValueError('Band count disagrees with model metadata')
    energy,vectors = np.linalg.eigh(matrix)
    derivatives = tuple(model.derivative(state.k,a,state.params) for a in range(model.metadata.dimensionality))
    return BandState(energy,vectors,derivatives)
