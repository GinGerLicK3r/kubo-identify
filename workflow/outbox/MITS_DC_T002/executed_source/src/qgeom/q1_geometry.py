"""Projector finite differences only; no Kubo or analytic geometry inputs."""
import numpy as np
from .geometry import occupied_projector


def difference(a, h, axis):
    return (np.roll(a, -1, axis=axis)-np.roll(a, 1, axis=axis))/(2*h)


def evaluate(vectors, h):
    p = occupied_projector(vectors)
    px, py = difference(p, h, 0), difference(p, h, 1)
    tr = lambda a: np.trace(a, axis1=-2, axis2=-1)
    gxx = 0.5*tr(px@px)
    gxy = 0.5*tr(px@py)
    omega = 1j*tr(p@(px@py-py@px))
    return dict(P=p, gxx=gxx, gxy=gxy, dgxy=difference(gxy, h, 0), Omega=omega)


def features(geometry, gap, sx, sy):
    """Spectral factors are supplied separately, after residual checks."""
    return np.stack((sx/gap*geometry['gxy'].real,
                     sy/gap*geometry['gxx'].real, geometry['dgxy'].real), axis=-1)
