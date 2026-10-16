"""Numerical projector geometry, with no access to velocity or analytic metric."""

import numpy as np


def occupied_projector(eigenvectors):
    lower = eigenvectors[..., :, 0]
    return lower[..., :, None] * lower.conj()[..., None, :]


def centered_dx(projector, spacing):
    return (np.roll(projector, -1, axis=0) - np.roll(projector, 1, axis=0)) / (2 * spacing)


def metric_xx(projector, spacing):
    derivative = centered_dx(projector, spacing)
    # Matrix square, not an elementwise square. Retain complex residuals.
    return 0.5 * np.trace(derivative @ derivative, axis1=-2, axis2=-1)
