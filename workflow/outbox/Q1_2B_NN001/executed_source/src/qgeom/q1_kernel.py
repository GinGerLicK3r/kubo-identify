"""Literal reduced static interband kernel; no geometry/diagnostic imports.

Occupied momentum is anchored at k, empty momentum at k+q, currents at k+q/2.
All matrix elements below use numerical eigenvectors. Units e=hbar=a=1.
"""
import numpy as np


def trace(a):
    return np.trace(a, axis1=-2, axis2=-1)


def dagger(a):
    return np.swapaxes(a.conj(), -1, -2)


def matrices(kx, ky, a, b):
    sx, sy, cx, cy = np.sin(kx), np.sin(ky), np.cos(kx), np.cos(ky)
    h = np.empty(kx.shape + (2, 2), dtype=np.complex128)
    h[..., 0, 0] = a*sx + b*sy + 3 + cx + cy
    h[..., 1, 1] = a*sx + b*sy - 3 - cx - cy
    h[..., 0, 1] = sx - 1j*sy
    h[..., 1, 0] = sx + 1j*sy
    jx, jy, hxx, hxy = (np.zeros_like(h) for _ in range(4))
    jx[..., 0, 0], jx[..., 1, 1] = a*cx-sx, a*cx+sx
    jx[..., 0, 1] = jx[..., 1, 0] = cx
    jy[..., 0, 0], jy[..., 1, 1] = b*cy-sy, b*cy+sy
    jy[..., 0, 1], jy[..., 1, 0] = -1j*cy, 1j*cy
    hxx[..., 0, 0], hxx[..., 1, 1] = -a*sx-cx, -a*sx+cx
    hxx[..., 0, 1] = hxx[..., 1, 0] = -sx
    return dict(H=h, Jx=jx, Jy=jy, Hxx=hxx, Hxy=hxy)


def solve(kx, ky, a, b):
    result = matrices(kx, ky, a, b)
    result['energies'], result['vectors'] = np.linalg.eigh(result['H'])
    return result


def projector(v):
    return v[..., :, None] * v.conj()[..., None, :]


def element(left, operator, right):
    return np.einsum('...i,...ij,...j->...', left.conj(), operator, right)


def contractions(base_vectors, shifted_vectors, jx, jy):
    v, c = base_vectors[..., :, 0], shifted_vectors[..., :, 1]
    p, q = projector(v), projector(c)
    # Evaluate both ordered products, including each reverse amplitude.
    fxy = element(v, jx, c) * element(c, jy, v)
    fyx = element(v, jy, c) * element(c, jx, v)
    return dict(Fxy=fxy, Fyx=fyx, Txy=trace(p@jx@q@jy), Tyx=trace(p@jy@q@jx))


def direct_derivative(base):
    u, e = base['vectors'], base['energies']
    p, q = projector(u[..., :, 0]), projector(u[..., :, 1])
    jx, jy, hxx, hxy = (base[k] for k in ('Jx', 'Jy', 'Hxx', 'Hxy'))
    gap = e[..., 1] - e[..., 0]
    qx = (p@jx@q + q@jx@p)/gap[..., None, None]
    cx = element(u[..., :, 1], jx, u[..., :, 1])
    f = contractions(u, u, jx, jy)
    fp_xy = trace(p@(0.5*hxx@q@jy + jx@qx@jy + 0.5*jx@q@hxy))
    fp_yx = trace(p@(0.5*hxy@q@jx + jy@qx@jx + 0.5*jy@q@hxx))
    gp_xy = fp_xy/gap**2 - 2*cx*f['Fxy']/gap**3
    gp_yx = fp_yx/gap**2 - 2*cx*f['Fyx']/gap**3
    kpxy = -1j*(gp_xy+gp_yx)
    kpyx = -1j*(gp_yx+gp_xy)
    return dict(P=p, Q=q, Qx=qx, gap=gap, Fpxy=fp_xy, Fpyx=fp_yx,
                Gpxy=gp_xy, Gpyx=gp_yx, Y_K=-(gp_xy+gp_yx),
                Kpxy=kpxy, Kpyx=kpyx, **f)


def spectral_sums(base):
    u = base['vectors']
    return {name: sum(element(u[..., :, band], base[j], u[..., :, band])
                      for band in (0, 1))
            for name, j in (('Sx', 'Jx'), ('Sy', 'Jy'))}


def kernel(gq, gminus):
    xy = -1j*(gq['Gxy']-gminus['Gyx'])
    yx = -1j*(gq['Gyx']-gminus['Gxy'])
    return dict(Kxy=xy, Kyx=yx, KA=(xy-yx)/2, KS=(xy+yx)/2)
