"""Smooth periodic isospectral Hamiltonians and exact matrix derivatives.

No Kubo-to-geometry identity or coefficient target is used in this module.
Angular textures are globally smooth and topologically trivial; this finite
pilot does not cover all two-band projectors or all noncrossing Hamiltonians.
"""
import numpy as np
from .q1_discovery_model import matrix


def texture(x, y, p):
    """Return n, n_x, n_y, n_xx, n_xy from elementary angular derivatives."""
    tx = np.full_like(x, p['theta0']); ph = p['phi0']+p['winding'][0]*x+p['winding'][1]*y
    ax = np.zeros_like(x); ay = np.zeros_like(x); axx = np.zeros_like(x); axy = np.zeros_like(x)
    bx = np.full_like(x,float(p['winding'][0])); by = np.full_like(x,float(p['winding'][1]))
    bxx = np.zeros_like(x); bxy = np.zeros_like(x)
    modes = [(1,0),(0,1),(1,1),(1,-1)]
    for i,(mx,my) in enumerate(modes):
        a=p['theta'][i]; b=p['phi'][i]
        u=mx*x+my*y+p['phases'][i]; v=mx*x+my*y+p['phases'][i+4]
        tx += a*np.sin(u); ax += a*mx*np.cos(u); ay += a*my*np.cos(u)
        axx -= a*mx*mx*np.sin(u); axy -= a*mx*my*np.sin(u)
        ph += b*np.sin(v); bx += b*mx*np.cos(v); by += b*my*np.cos(v)
        bxx -= b*mx*mx*np.sin(v); bxy -= b*mx*my*np.sin(v)
    st,ct,sp,cp = np.sin(tx),np.cos(tx),np.sin(ph),np.cos(ph)
    z=np.zeros_like(x)
    n=np.stack((st*cp,st*sp,ct),axis=-1)
    nt=np.stack((ct*cp,ct*sp,-st),axis=-1)
    nf=np.stack((-st*sp,st*cp,z),axis=-1)
    ntf=np.stack((-ct*sp,ct*cp,z),axis=-1)
    nff=np.stack((-st*cp,-st*sp,z),axis=-1)
    nx=nt*ax[...,None]+nf*bx[...,None]
    ny=nt*ay[...,None]+nf*by[...,None]
    nxx=-n*(ax*ax)[...,None]+2*ntf*(ax*bx)[...,None]+nff*(bx*bx)[...,None]+nt*axx[...,None]+nf*bxx[...,None]
    nxy=-n*(ax*ay)[...,None]+ntf*(ax*by+ay*bx)[...,None]+nff*(bx*by)[...,None]+nt*axy[...,None]+nf*bxy[...,None]
    return dict(n=n,nx=nx,ny=ny,nxx=nxx,nxy=nxy)


def spectral(x, y, p, r_coefficients):
    r0,rx,ry,rm=r_coefficients; s=p['scale']; a,b,c=p['tilt']
    sx,sy,sm=np.sin(x),np.sin(y),np.sin(x+y)
    cx,cy,cm=np.cos(x),np.cos(y),np.cos(x+y)
    return dict(d0=a*sx+b*sy+c*sm,d0x=a*cx+c*cm,d0y=b*cy+c*cm,
        d0xx=-a*sx-c*sm,d0xy=-c*sm,
        r=s*(r0+rx*cx+ry*cy+rm*cm),rx=s*(-rx*sx-rm*sm),
        ry=s*(-ry*sy-rm*sm),rxx=s*(-rx*cx-rm*cm),rxy=-s*rm*cm)


def matrices(x, y, p, spectrum, r_coefficients, jets=None):
    j=texture(x,y,p) if jets is None else jets
    s=spectral(x,y,spectrum,r_coefficients)
    def mul(k,v): return s[k][...,None]*j[v]
    d=mul('r','n'); dx=mul('rx','n')+mul('r','nx'); dy=mul('ry','n')+mul('r','ny')
    dxx=mul('rxx','n')+2*mul('rx','nx')+mul('r','nxx')
    dxy=mul('rxy','n')+mul('rx','ny')+mul('ry','nx')+mul('r','nxy')
    def mat(a,v): return matrix(s[a],v[...,0],v[...,1],v[...,2])
    return dict(H=mat('d0',d),Jx=mat('d0x',dx),Jy=mat('d0y',dy),Hxx=mat('d0xx',dxx),Hxy=mat('d0xy',dxy))


def analytic_geometry(j):
    """Continuum diagnostic only, never a reconstruction design matrix."""
    dot=lambda a,b: np.sum(j[a]*j[b],axis=-1)
    return np.stack((.25*dot('nx','ny'),.25*dot('nx','nx'),
        .25*(dot('nxx','ny')+dot('nx','nxy')),.5*dot('nx','nxy')),axis=-1)
