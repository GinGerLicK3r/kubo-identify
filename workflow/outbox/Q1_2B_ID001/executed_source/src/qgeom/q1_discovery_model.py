"""T005 explicit Hamiltonian/current matrices, restricted to H1-H6."""
import numpy as np

ALLOWED=('H1','H2','H3','H4','H5','H6')


def matrix(scalar,dx,dy,dz):
    h=np.empty(scalar.shape+(2,2),dtype=np.complex128)
    h[...,0,0],h[...,1,1]=scalar+dz,scalar-dz
    h[...,0,1],h[...,1,0]=dx-1j*dy,dx+1j*dy
    return h


def matrices(x,y,p):
    assert p['case_id'] in ALLOWED,'Reserved/unprescribed case forbidden'
    s,tx,ty,u,v,m,zx,zy,zm,a,b,c=(p[k] for k in ('s','tx','ty','u','v','m','zx','zy','zm','a','b','c'))
    sx,sy,sp,sm=np.sin(x),np.sin(y),np.sin(x+y),np.sin(x-y)
    cx,cy,cp,cm=np.cos(x),np.cos(y),np.cos(x+y),np.cos(x-y)
    return dict(
        H=matrix(a*sx+b*sy+c*sp,s*(tx*sx+u*sp),s*(ty*sy+v*sm),s*(m+zx*cx+zy*cy+zm*cp)),
        Jx=matrix(a*cx+c*cp,s*(tx*cx+u*cp),s*v*cm,s*(-zx*sx-zm*sp)),
        Jy=matrix(b*cy+c*cp,s*u*cp,s*(ty*cy-v*cm),s*(-zy*sy-zm*sp)),
        Hxx=matrix(-a*sx-c*sp,s*(-tx*sx-u*sp),-s*v*sm,s*(-zx*cx-zm*cp)),
        Hxy=matrix(-c*sp,-s*u*sp,s*v*sm,-s*zm*cp))
