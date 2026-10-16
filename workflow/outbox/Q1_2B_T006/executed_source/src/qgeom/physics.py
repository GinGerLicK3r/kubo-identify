"""Direct Hamiltonian and velocity path; no geometry or diagnostic imports."""

from dataclasses import dataclass
import numpy as np


@dataclass(frozen=True)
class Parameters:
    tx: float
    ty: float
    tz: float
    m: float
    s: float

    def __post_init__(self):
        if self.s <= 0:
            raise ValueError("The spectral scale s must be positive.")


def periodic_grid(n):
    """Return kx, ky with axis 0 = kx, axis 1 = ky; endpoint excluded."""
    points = -np.pi + 2 * np.pi * np.arange(n) / n
    return np.meshgrid(points, points, indexing="ij")


def hamiltonian_and_dx(p, kx, ky):
    """Build the 2x2 matrices directly, including s in H and dH/dkx."""
    h = np.empty(kx.shape + (2, 2), dtype=np.complex128)
    h[..., 0, 0] = p.s * (p.m + p.tz * np.cos(kx) + p.tz * np.cos(ky))
    h[..., 1, 1] = -h[..., 0, 0]
    h[..., 0, 1] = p.s * (p.tx * np.sin(kx) - 1j * p.ty * np.sin(ky))
    h[..., 1, 0] = h[..., 0, 1].conj()
    dx = np.empty_like(h)
    dx[..., 0, 0] = -p.s * p.tz * np.sin(kx)
    dx[..., 1, 1] = -dx[..., 0, 0]
    dx[..., 0, 1] = p.s * p.tx * np.cos(kx)
    dx[..., 1, 0] = dx[..., 0, 1]
    return h, dx


def velocity_x(dx, eigenvectors):
    """Eigenvectors are columns, sorted from lower to upper band by eigh."""
    lower, upper = eigenvectors[..., :, 0], eigenvectors[..., :, 1]
    return np.einsum("...i,...ij,...j->...", lower.conj(), dx, upper)


def solve(p, n):
    kx, ky = periodic_grid(n)
    h, dx = hamiltonian_and_dx(p, kx, ky)
    energies, eigenvectors = np.linalg.eigh(h)
    return dict(kx=kx, ky=ky, h=h, dx=dx, energies=energies,
                eigenvectors=eigenvectors, gap=energies[..., 1] - energies[..., 0],
                velocity=velocity_x(dx, eigenvectors))
