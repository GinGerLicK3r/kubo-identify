"""T003 Hamiltonian and its explicit derivatives; no geometry inputs."""
import numpy as np


def matrices(x, y, p):
    sx, sy, cx, cy = np.sin(x), np.sin(y), np.cos(x), np.cos(y)
    su, cu = np.sin(x+y), np.cos(x+y)
    tx, ty, tz, m, a, b, c = (p[k] for k in ('tx','ty','tz','m','a','b','c'))
    h = np.zeros(x.shape+(2,2), dtype=np.complex128)
    scalar, dz = a*sx+b*sy+c*su, m+tz*cx+tz*cy
    h[...,0,0], h[...,1,1] = scalar+dz, scalar-dz
    h[...,0,1], h[...,1,0] = tx*sx-1j*ty*sy, tx*sx+1j*ty*sy
    jx, jy, hxx, hxy = (np.zeros_like(h) for _ in range(4))
    jx[...,0,0], jx[...,1,1] = a*cx+c*cu-tz*sx, a*cx+c*cu+tz*sx
    jx[...,0,1] = jx[...,1,0] = tx*cx
    jy[...,0,0], jy[...,1,1] = b*cy+c*cu-tz*sy, b*cy+c*cu+tz*sy
    jy[...,0,1], jy[...,1,0] = -1j*ty*cy, 1j*ty*cy
    hxx[...,0,0], hxx[...,1,1] = -a*sx-c*su-tz*cx, -a*sx-c*su+tz*cx
    hxx[...,0,1] = hxx[...,1,0] = -tx*sx
    hxy[...,0,0] = hxy[...,1,1] = -c*su
    return dict(H=h, Jx=jx, Jy=jy, Hxx=hxx, Hxy=hxy)
