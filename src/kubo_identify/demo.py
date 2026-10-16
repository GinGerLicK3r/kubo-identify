"""Dense-resolvent susceptibility example; reference never calls feature code."""
from __future__ import annotations
import numpy as np
from .core import Hamiltonian, Case, Grid
from .features import Library, spectral_geometry, metric, berry_curvature, constant
from .identify import FitOptions
from .pipeline import Reference, Problem
from .targets import Derivative


def two_band(name, mass, ax, ay, harmonic=0.0):
    sx = np.array([[0, 1], [1, 0]], complex)
    sy = np.array([[0, -1j], [1j, 0]], complex)
    sz = np.diag([1., -1.])
    def matrix(k):
        x, y = k
        return ((ax*np.sin(x)+0.15*np.sin(y))*sx + ay*np.sin(y)*sy +
                (mass+0.45*np.cos(x)+0.30*np.cos(y)+harmonic*np.cos(2*x))*sz +
                0.13*np.cos(x)*np.eye(2))
    def derivative(k):
        x, y = k
        return np.asarray([ax*np.cos(x)*sx + (-0.45*np.sin(x)-2*harmonic*np.sin(2*x))*sz -
                           0.13*np.sin(x)*np.eye(2),
                           0.15*np.cos(y)*sx + ay*np.cos(y)*sy - 0.30*np.sin(y)*sz])
    return Hamiltonian(name, matrix, 2, derivative,
                       metadata={"family": "anisotropic two-band", "mass": mass,
                                 "ax": ax, "ay": ay, "harmonic": harmonic})


def three_band(name="three_band_holdout"):
    base = two_band("base", 1.6, 0.9, 1.3, 0.12)
    def matrix(k):
        x, y = k
        h = np.zeros((3, 3), complex)
        h[:2, :2] = base.matrix(k)
        h[2, 2] = 4.5+0.2*np.cos(x-y)
        h[0, 2] = 0.23*(np.sin(x)+1j*np.cos(y))
        h[1, 2] = 0.31*np.cos(x+y)+0.17j*np.sin(y)
        h[2, :2] = h[:2, 2].conj()
        return h
    def derivative(k):
        x, y = k
        dh = np.zeros((2, 3, 3), complex)
        dh[:, :2, :2] = base.derivative(k)
        dh[:, 2, 2] = [-0.2*np.sin(x-y), 0.2*np.sin(x-y)]
        dh[:, 0, 2] = [0.23*np.cos(x), -0.23j*np.sin(y)]
        dh[:, 1, 2] = [-0.31*np.sin(x+y), -0.31*np.sin(x+y)+0.17j*np.cos(y)]
        dh[:, 2, :2] = dh[:, :2, 2].conj()
        return dh
    return Hamiltonian(name, matrix, 2, derivative,
                       metadata={"family": "coupled three-band", "spectator_energy": 4.5})


def resolvent_susceptibility(context, omega):
    """chi_xx(omega)+0.35 chi_yy(omega); hbar=1, ground state, no broadening.

    chi_ii = <0|d_iH Q[(H-E0-omega)^-1+(H-E0+omega)^-1]Q d_iH|0>.
    The ground projector regularizes only the excluded ground sector.
    """
    energies, vectors = np.linalg.eigh(context.h)
    ground = vectors[:, 0]
    p = np.outer(ground, ground.conj())
    q = np.eye(len(ground))-p
    delta = context.h-energies[0]*np.eye(len(ground))
    result = 0j
    for i, weight in ((0, 1.0), (1, 0.35)):
        rhs = q @ context.dh[i] @ ground
        for sign in (-1, 1):
            solution = np.linalg.solve(delta + sign*omega*q + p, rhs)
            result += weight*np.vdot(rhs, solution)
    return result


def build_problem(*, mode="pointwise"):
    train_grid = Grid.periodic((7, 7))
    held_grid = Grid.periodic((8, 9))
    library = Library((spectral_geometry(0, 0, 0, -1),
                       spectral_geometry(0, 1, 1, -1),
                       spectral_geometry(0, 0, 1, -1),
                       metric(0, 0, 0), berry_curvature(0, 0, 1), constant()))
    models = [two_band("train_A", 1.4, 1.0, 0.8),
              two_band("train_B", 1.9, 0.7, 1.1, 0.08),
              two_band("train_C", 1.6, 1.2, 0.65, -0.07)]
    if mode == "integrated":
        # At least as many independent integrated rows as candidates are needed.
        models += [two_band(f"train_extra_{j}", 1.3+0.16*j, 0.7+0.12*j,
                            1.2-0.09*j, 0.04*(-1)**j) for j in range(5)]
    return Problem(
        reference=Reference("Ground-state symmetric resolvent susceptibility", resolvent_susceptibility,
                            "inverse energy for the omega^2 coefficient with dimensionless k",
                            "hbar=1; omega is an energy; chi_xx + 0.35 chi_yy; ground state; no broadening"),
        target=Derivative(order=2, taylor_coefficient=True, steps=(0.06, 0.03, 0.015),
                          radius=3, atol=2e-7, rtol=2e-5),
        library=library,
        training=tuple(Case(m, train_grid) for m in models),
        validation=(Case(two_band("held_second_harmonic", 1.75, 0.85, 1.2, 0.24), held_grid),
                    Case(three_band(), held_grid)),
        mode=mode, fit_options=FitOptions(method="stlsq", threshold=2e-3),
        validation_atol=2e-7, validation_rtol=5e-5,
        name="Recover the omega^2 coefficient of a matrix-resolvent response")
