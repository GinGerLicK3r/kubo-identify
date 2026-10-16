"""User-supplied Hamiltonians and separately evaluated matrix/spectral contexts."""
from __future__ import annotations

from dataclasses import dataclass, field
from types import MappingProxyType
from typing import Callable, Mapping
import numpy as np


class InputError(ValueError):
    """Invalid scientific input, rather than a failed fit."""


class GapError(InputError):
    """A requested band/subspace is not isolated at the stated gap tolerance."""


def readonly(value, dtype=None):
    value = np.array(value, dtype=dtype, copy=True)
    value.setflags(write=False)
    return value


def scalar(value, name="value") -> complex:
    arr = np.asarray(value)
    if arr.ndim != 0 or not np.isfinite(arr):
        raise InputError(f"{name} must be a finite scalar, received {value!r}")
    return complex(arr)


def hermitian(value, name):
    matrix = np.asarray(value, dtype=complex)
    if matrix.ndim != 2 or matrix.shape[0] != matrix.shape[1] or not matrix.size:
        raise InputError(f"{name} must be a nonempty square matrix")
    if not np.all(np.isfinite(matrix)):
        raise InputError(f"{name} contains nonfinite entries")
    if not np.allclose(matrix, matrix.conj().T, atol=1e-11, rtol=1e-10):
        raise InputError(f"{name} is not Hermitian; no silent symmetrization is performed")
    return readonly(matrix)


@dataclass(frozen=True)
class MatrixContext:
    """Only matrices, momentum and external parameters; no candidate features."""
    k: np.ndarray
    h: np.ndarray
    dh: np.ndarray
    parameters: Mapping[str, float]


@dataclass(frozen=True)
class Hamiltonian:
    """Finite-dimensional, Hermitian H(k); matrices use the user's energy units.

    dh(k), if supplied, has shape (momentum_dimension, bands, bands).
    Otherwise a five-point central matrix derivative is used. Callbacks must be
    deterministic, side-effect free, and defined at the derivative stencil.
    """
    name: str
    matrix: Callable[[np.ndarray], np.ndarray]
    dimension: int
    derivative: Callable[[np.ndarray], np.ndarray] | None = None
    difference_step: float = 1e-4
    metadata: Mapping = field(default_factory=dict)

    def __post_init__(self):
        if not self.name.strip() or not isinstance(self.dimension, int) or self.dimension < 1:
            raise InputError("Hamiltonian needs a name and positive integer momentum dimension")
        if not np.isfinite(self.difference_step) or self.difference_step <= 0:
            raise InputError("difference_step must be positive and finite")
        object.__setattr__(self, "metadata", MappingProxyType(dict(self.metadata)))

    def context(self, k, parameters=None):
        k = readonly(k, float)
        if k.shape != (self.dimension,) or not np.all(np.isfinite(k)):
            raise InputError(f"{self.name}: k must have shape ({self.dimension},) and be finite")
        h = hermitian(self.matrix(k), f"{self.name}.H")
        if self.derivative is None:
            derivatives = []
            for axis in range(self.dimension):
                shift = np.eye(self.dimension)[axis] * self.difference_step
                samples = [hermitian(self.matrix(k + factor * shift), f"{self.name}.H(stencil)")
                           for factor in (-2, -1, 1, 2)]
                if any(x.shape != h.shape for x in samples):
                    raise InputError("Hamiltonian matrix size changed on the derivative stencil")
                derivatives.append((samples[0] - 8*samples[1] + 8*samples[2] - samples[3]) /
                                   (12*self.difference_step))
            dh = np.asarray(derivatives)
        else:
            dh = np.asarray(self.derivative(k), dtype=complex)
        if dh.shape != (self.dimension, *h.shape):
            raise InputError(f"{self.name}: dH must have shape {(self.dimension, *h.shape)}")
        for i, derivative in enumerate(dh):
            hermitian(derivative, f"{self.name}.dH[{i}]")
        return MatrixContext(k, h, readonly(dh), MappingProxyType(dict(parameters or {})))


@dataclass(frozen=True)
class SpectralContext:
    """Label-free eigensystem and gauge-invariant geometric building blocks.

    T[n,m,i,j] = <n|d_i H|m><m|d_j H|n> / (E_m-E_n)^2.
    g = Re sum_m T; Berry curvature = -2 Im sum_m T for A=i<u|du>.
    No division across a gap smaller than gap_tolerance is permitted.
    """
    matrix: MatrixContext
    energies: np.ndarray
    vectors: np.ndarray
    velocities: np.ndarray
    gap_tolerance: float = 1e-8

    @property
    def k(self):
        return self.matrix.k

    @property
    def parameters(self):
        return self.matrix.parameters

    def _band(self, n):
        if not isinstance(n, (int, np.integer)) or not 0 <= n < len(self.energies):
            raise InputError(f"Band {n!r} is out of range")

    def _axis(self, i):
        if not isinstance(i, (int, np.integer)) or not 0 <= i < len(self.velocities):
            raise InputError(f"Momentum axis {i!r} is out of range")

    def gap(self, n, m):
        self._band(n)
        self._band(m)
        gap = float(self.energies[m] - self.energies[n])
        if abs(gap) <= self.gap_tolerance:
            raise GapError(f"Bands {n},{m}: |gap|={abs(gap):.3g} <= {self.gap_tolerance:.3g}")
        return gap

    def pair_tensor(self, n, m, i, j):
        self._axis(i)
        self._axis(j)
        gap = self.gap(n, m)
        return self.velocities[i, n, m] * self.velocities[j, m, n] / gap**2

    def qgt(self, n, i, j):
        self._band(n)
        self._axis(i)
        self._axis(j)
        return sum(self.pair_tensor(n, m, i, j)
                   for m in range(len(self.energies)) if m != n)

    def subspace_qgt(self, bands, i, j):
        """Trace QGT of an isolated subspace; internal degeneracies are allowed."""
        bands = tuple(bands)
        if not bands or len(set(bands)) != len(bands):
            raise InputError("Subspace bands must be nonempty and unique")
        for n in bands:
            self._band(n)
        self._axis(i)
        self._axis(j)
        outside = [m for m in range(len(self.energies)) if m not in bands]
        return sum(self.pair_tensor(n, m, i, j) for n in bands for m in outside)


def spectral_context(model: Hamiltonian, k, parameters=None, *, gap_tolerance=1e-8):
    if not np.isfinite(gap_tolerance) or gap_tolerance <= 0:
        raise InputError("gap_tolerance must be positive and finite")
    # Fresh matrix evaluation: never derived from response labels or their caches.
    ctx = model.context(k, parameters)
    energies, vectors = np.linalg.eigh(ctx.h)
    velocities = np.asarray([vectors.conj().T @ derivative @ vectors for derivative in ctx.dh])
    return SpectralContext(ctx, readonly(energies), readonly(vectors), readonly(velocities), gap_tolerance)


@dataclass(frozen=True)
class Grid:
    points: np.ndarray
    weights: np.ndarray | None = None

    def __post_init__(self):
        points = readonly(self.points, float)
        if points.ndim != 2 or not len(points) or not np.all(np.isfinite(points)):
            raise InputError("Grid points must be a nonempty finite (samples, dimension) array")
        object.__setattr__(self, "points", points)
        if self.weights is not None:
            weights = readonly(self.weights, float)
            if weights.shape != (len(points),) or not np.all(np.isfinite(weights)):
                raise InputError("Grid weights must be finite, one per point")
            if not np.any(weights):
                raise InputError("Quadrature weights cannot all be zero")
            object.__setattr__(self, "weights", weights)

    @classmethod
    def periodic(cls, shape, *, bounds=None, normalized=True):
        """Endpoint-free tensor mesh; weights average if normalized, integrate otherwise."""
        shape = tuple(shape)
        if not shape or any(not isinstance(n, int) or n < 2 for n in shape):
            raise InputError("Periodic mesh sizes must be integers >= 2")
        bounds = bounds or [(-np.pi, np.pi)] * len(shape)
        if len(bounds) != len(shape) or any(not np.isfinite([lo, hi]).all() or hi <= lo
                                          for lo, hi in bounds):
            raise InputError("One finite increasing bound pair is required per dimension")
        axes = [np.linspace(lo, hi, n, endpoint=False) for n, (lo, hi) in zip(shape, bounds)]
        points = np.stack(np.meshgrid(*axes, indexing="ij"), axis=-1).reshape(-1, len(shape))
        volume = 1.0 if normalized else np.prod([hi-lo for lo, hi in bounds])
        return cls(points, np.full(len(points), volume/len(points)))


@dataclass(frozen=True)
class Case:
    model: Hamiltonian
    grid: Grid
    parameters: Mapping[str, float] = field(default_factory=dict)
    name: str = ""

    def __post_init__(self):
        if self.grid.points.shape[1] != self.model.dimension:
            raise InputError("Grid dimension does not match Hamiltonian")
        object.__setattr__(self, "parameters", MappingProxyType(dict(self.parameters)))
        if not self.name:
            object.__setattr__(self, "name", self.model.name)
