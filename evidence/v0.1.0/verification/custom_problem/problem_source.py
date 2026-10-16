"""Editable starting point: independent dense resolvent and manual candidate list.

Run: kubo-identify run examples/custom_problem.py --output artifacts/custom
"""
import numpy as np
from kubo_identify import (Hamiltonian, Case, Grid, Reference, Derivative,
                           Library, spectral_geometry, metric, constant,
                           FitOptions, Problem)


def model(name, mass, hopping):
    def h(k):
        return np.array([[mass, hopping*np.exp(-1j*k[0])],
                         [hopping*np.exp(1j*k[0]), -mass]])
    # Omitting derivative uses a five-point derivative of the matrix H(k).
    return Hamiltonian(name, h, dimension=1, metadata={"mass": mass, "hopping": hopping})


def reference(context, frequency):
    energies, states = np.linalg.eigh(context.h)
    ground = states[:, 0]
    p = np.outer(ground, ground.conj())
    q = np.eye(len(ground))-p
    shifted = context.h-energies[0]*np.eye(len(ground))
    v = q @ context.dh[0] @ ground
    return sum(np.vdot(v, np.linalg.solve(shifted + sign*frequency*q + p, v)) for sign in (-1, 1))


def build_problem():
    grid = Grid.periodic((12,))
    return Problem(
        name="Custom one-dimensional susceptibility",
        reference=Reference("Symmetric ground-state susceptibility", reference,
                            "inverse energy", "hbar=1; frequency in energy units"),
        target=Derivative(order=2, taylor_coefficient=True),
        library=Library((spectral_geometry(0, 0, 0, -1), metric(0, 0, 0), constant())),
        training=tuple(Case(model(f"train_{i}", mass, hopping), grid)
                       for i, (mass, hopping) in enumerate(((0.8, 0.6), (1.3, 0.9), (1.8, 0.7), (1.1, 1.2)))),
        validation=(Case(model("held_out", 1.5, 1.1), Grid.periodic((17,))),),
        fit_options=FitOptions(threshold=1e-3), validation_atol=1e-7, validation_rtol=1e-4)
