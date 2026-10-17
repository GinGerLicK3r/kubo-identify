"""Analytic normalized-d diagnostics; never used by the Kubo reference."""
import numpy as np


def evaluate(x, y):
    z = np.zeros_like(x)
    d = np.stack((np.sin(x), np.sin(y), 3+np.cos(x)+np.cos(y)), axis=-1)
    dx = np.stack((np.cos(x), z, -np.sin(x)), axis=-1)
    dy = np.stack((z, np.cos(y), -np.sin(y)), axis=-1)
    dxx = np.stack((-np.sin(x), z, -np.cos(x)), axis=-1)
    dxy = np.zeros_like(d)
    dot = lambda a, b: np.sum(a*b, axis=-1, keepdims=True)
    r = np.sqrt(dot(d, d))
    rx, ry = dot(d, dx)/r, dot(d, dy)/r
    rxx = (dot(dx, dx)+dot(d, dxx)-rx*rx)/r
    rxy = (dot(dx, dy)+dot(d, dxy)-rx*ry)/r
    n = d/r
    nx, ny = dx/r-d*rx/r**2, dy/r-d*ry/r**2
    nxx = dxx/r-(2*dx*rx+d*rxx)/r**2+2*d*rx*rx/r**3
    nxy = dxy/r-(dx*ry+dy*rx+d*rxy)/r**2+2*d*rx*ry/r**3
    return dict(gxx=(dot(nx, nx)/4)[..., 0], gxy=(dot(nx, ny)/4)[..., 0],
                dgxy=((dot(nxx, ny)+dot(nx, nxy))/4)[..., 0],
                Omega=(dot(n, np.cross(nx, ny))/2)[..., 0], radius=r[..., 0])
