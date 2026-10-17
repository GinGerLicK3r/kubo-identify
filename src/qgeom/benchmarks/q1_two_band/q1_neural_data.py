"""Numerical neural-pilot data, retaining the accepted Q1 matrix/geometry paths.

The two new case IDs use the same explicit Hamiltonian family. No historical
evaluator or its whitelist is modified. Analytical metric quantities are QA only.
"""
import numpy as np
from qgeom.core.two_band import matrix
import qgeom.benchmarks.q1_two_band.q1_kernel as kernel; import qgeom.benchmarks.q1_two_band.q1_geometry as geometry
from qgeom.core.domain import periodic_grid

ALLOWED=('H1','H2','H3','H4','H5','H6','NN_H9','NN_H10')


def matrices(x,y,p):
    assert p['case_id'] in ALLOWED
    s,tx,ty,u,v,m,zx,zy,zm,a,b,c=(p[k] for k in ('s','tx','ty','u','v','m','zx','zy','zm','a','b','c'))
    sx,sy,sp,sm=np.sin(x),np.sin(y),np.sin(x+y),np.sin(x-y)
    cx,cy,cp,cm=np.cos(x),np.cos(y),np.cos(x+y),np.cos(x-y)
    return dict(
        H=matrix(a*sx+b*sy+c*sp,s*(tx*sx+u*sp),s*(ty*sy+v*sm),s*(m+zx*cx+zy*cy+zm*cp)),
        Jx=matrix(a*cx+c*cp,s*(tx*cx+u*cp),s*v*cm,s*(-zx*sx-zm*sp)),
        Jy=matrix(b*cy+c*cp,s*u*cp,s*(ty*cy-v*cm),s*(-zy*sy-zm*sp)),
        Hxx=matrix(-a*sx-c*sp,s*(-tx*sx-u*sp),-s*v*sm,s*(-zx*cx-zm*cp)),
        Hxy=matrix(-c*sp,-s*u*sp,s*v*sm,-s*zm*cp))


def analytic_geometry(x,y,p):
    """Same normalized-d diagnostic as T005, extended to the two new IDs."""
    s,tx,ty,u,v,m,zx,zy,zm=(p[k] for k in ('s','tx','ty','u','v','m','zx','zy','zm'))
    d=s*np.stack((tx*np.sin(x)+u*np.sin(x+y),ty*np.sin(y)+v*np.sin(x-y),m+zx*np.cos(x)+zy*np.cos(y)+zm*np.cos(x+y)),axis=-1)
    dx=s*np.stack((tx*np.cos(x)+u*np.cos(x+y),v*np.cos(x-y),-zx*np.sin(x)-zm*np.sin(x+y)),axis=-1)
    dy=s*np.stack((u*np.cos(x+y),ty*np.cos(y)-v*np.cos(x-y),-zy*np.sin(y)-zm*np.sin(x+y)),axis=-1)
    dxx=s*np.stack((-tx*np.sin(x)-u*np.sin(x+y),-v*np.sin(x-y),-zx*np.cos(x)-zm*np.cos(x+y)),axis=-1)
    dxy=s*np.stack((-u*np.sin(x+y),v*np.sin(x-y),-zm*np.cos(x+y)),axis=-1)
    dot=lambda a,b:np.sum(a*b,axis=-1,keepdims=True)
    r=np.sqrt(dot(d,d));rx,ry=dot(d,dx)/r,dot(d,dy)/r
    rxx=(dot(dx,dx)+dot(d,dxx)-rx*rx)/r;rxy=(dot(dx,dy)+dot(d,dxy)-rx*ry)/r
    nx,ny=dx/r-d*rx/r**2,dy/r-d*ry/r**2
    nxx=dxx/r-(2*dx*rx+d*rxx)/r**2+2*d*rx*rx/r**3
    nxy=dxy/r-(dx*ry+dy*rx+d*rxy)/r**2+2*d*rx*ry/r**3
    return dict(gxx=(dot(nx,nx)/4)[...,0],gxy=(dot(nx,ny)/4)[...,0],
                dgxy=((dot(nxx,ny)+dot(nx,nxy))/4)[...,0],dygxx=(dot(nx,nxy)/2)[...,0])


def generate(p,check):
    """Exactly one eigensolve; check callbacks stop on any quality failure."""
    assert p['case_id'] in ALLOWED
    x,y=periodic_grid(256);base=matrices(x,y,p)
    e,u=np.linalg.eigh(base['H']);base.update(energies=e,vectors=u)
    gap=e[...,1]-e[...,0]
    def compare(name,a,b):
        denom=max(1.,float(np.max(np.abs(a))),float(np.max(np.abs(b))))
        check(name,float(np.max(np.abs(a-b)))/denom,1e-10)
    for k,v in base.items():check(k+'_finite',float(not np.all(np.isfinite(v))),0)
    check('safe_gap',0.5-float(gap.min()),0)
    check('occupied_below_mu',float(e[...,0].max()),0,strict=True)
    check('empty_above_mu',-float(e[...,1].min()),0,strict=True)
    for k in ('H','Jx','Jy','Hxx','Hxy'):compare(k+'_hermitian',base[k],kernel.dagger(base[k]))
    compare('eigenpair',base['H']@u,u*e[...,None,:]);compare('orthonormal',kernel.dagger(u)@u,np.eye(2))
    pp,qq=(kernel.projector(u[..., :,b]) for b in (0,1))
    for label,a in (('P',pp),('Q',qq)):
        compare(label+'_idempotent',a@a,a);compare(label+'_trace',kernel.trace(a),1);compare(label+'_hermitian',a,kernel.dagger(a))
    compare('completeness',pp+qq,np.eye(2));compare('orthogonality',pp@qq,0)
    direct=kernel.direct_derivative(base);ss=kernel.spectral_sums(base)
    compare('Fxy_trace',direct['Fxy'],direct['Txy']);compare('Fyx_trace',direct['Fyx'],direct['Tyx'])
    compare('F_conjugacy',direct['Fyx'],direct['Fxy'].conj())
    fd=geometry.evaluate(u,2*np.pi/256)
    fd['dygxx']=geometry.difference(fd['gxx'],2*np.pi/256,1)
    for name,a in dict(Y_K=direct['Y_K'],**ss,**{k:fd[k] for k in ('gxx','gxy','dgxy','dygxx')}).items():
        compare(name+'_imaginary',a,a.real)
    diagnostic=analytic_geometry(x,y,p)
    geometry_errors={}
    for k in diagnostic:
        diff=fd[k]-diagnostic[k];norm=float(np.linalg.norm(diagnostic[k]));rms=norm/256
        err=float(np.linalg.norm(diff)/norm) if norm else None
        geometry_errors[k]=dict(relative_l2=err,analytic_rms=rms,absolute_rms=float(np.sqrt(np.mean(np.abs(diff)**2))))
        if rms<=1e-12:
            check(k+'_absolute_rms',geometry_errors[k]['absolute_rms'],1e-10)
            check(k+'_absolute_max',float(np.max(np.abs(diff))),1e-10)
        else:check(k+'_relative',err,0.0075,strict=True)
    # No reciprocal or energy/geometric products occur in these NN inputs.
    raw=np.stack((gap,ss['Sx'].real,ss['Sy'].real),axis=-1).reshape(-1,3)
    basis=np.stack([fd[k].real for k in ('gxy','gxx','dgxy','dygxx')],axis=-1).reshape(-1,4)
    labels=direct['Y_K'].reshape(-1)
    arrays=dict(raw=raw,geometry=basis,label=labels)
    for k,v in arrays.items():check(k+'_finite',float(not np.all(np.isfinite(v))),0)
    check('label_nonzero',-float(np.linalg.norm(labels)),0,strict=True)
    return arrays,dict(min_gap=float(gap.min()),occupied_max=float(e[...,0].max()),empty_min=float(e[...,1].min()),geometry_errors=geometry_errors)
