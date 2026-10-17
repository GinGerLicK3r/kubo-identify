"""Model contracts: no fixed band count or response definition."""
from dataclasses import dataclass, field
from typing import Mapping, Protocol
import numpy as np


@dataclass(frozen=True)
class ModelMetadata:
    dimensionality: int
    domain: tuple
    parameter_metadata: Mapping = field(default_factory=dict)
    band_count: int | None = None
    occupation_metadata: Mapping = field(default_factory=dict)


class HamiltonianModel(Protocol):
    metadata: ModelMetadata

    def hamiltonian(self, k, params) -> np.ndarray: ...

    def derivative(self, k, axis, params) -> np.ndarray: ...


@dataclass(frozen=True)
class PointState:
    k: np.ndarray
    params: Mapping
    group_id: str
    split: str
    spectral_coordinates: Mapping = field(default_factory=dict)


@dataclass
class MatrixJetModel:
    """Finite local Hamiltonian/derivative samples, indexed by k[..., 0]."""
    matrices: np.ndarray
    derivatives: tuple
    metadata: ModelMetadata

    def hamiltonian(self, k, params):
        return self.matrices[np.asarray(k)[..., 0].astype(int)]

    def derivative(self, k, axis, params):
        return self.derivatives[axis][np.asarray(k)[..., 0].astype(int)]
