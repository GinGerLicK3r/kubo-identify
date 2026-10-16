"""Independent normalized-d geometry; scalar dispersion never enters."""
import numpy as np


def evaluate(x, y, p):
    tx, ty, tz, m = (p[k] for k in ('tx','ty','tz','m'))
    z = np.zeros_like(x)
    d = np.stack((tx*np.sin(x), ty*np.sin(y), m+tz*np.cos(x)+tz*np.cos(y)), axis=-1)
    dx = np.stack((tx*np.cos(x), z, -tz*np.sin(x)), axis=-1)
    dy = np.stack((z, ty*np.cos(y), -tz*np.sin(y)), axis=-1)
    dxx = np.stack((-tx*np.sin(x), z, -tz*np.cos(x)), axis=-1)
    dxy = np.zeros_like(d)
    dot = lambda a,b: np.sum(a*b, axis=-1, keepdims=True)
    r = np.sqrt(dot(d,d))
    rx, ry = dot(d,dx)/r, dot(d,dy)/r
    rxx = (dot(dx,dx)+dot(d,dxx)-rx*rx)/r
    rxy = (dot(dx,dy)+dot(d,dxy)-rx*ry)/r
    n = d/r
    nx, ny = dx/r-d*rx/r**2, dy/r-d*ry/r**2
    nxx = dxx/r-(2*dx*rx+d*rxx)/r**2+2*d*rx*rx/r**3
    nxy = dxy/r-(dx*ry+dy*rx+d*rxy)/r**2+2*d*rx*ry/r**3
    return dict(gxx=(dot(nx,nx)/4)[...,0],gxy=(dot(nx,ny)/4)[...,0],
                dgxy=((dot(nxx,ny)+dot(nx,nxy))/4)[...,0],
                Omega=(dot(n,np.cross(nx,ny))/2)[...,0], radius=r[...,0])
