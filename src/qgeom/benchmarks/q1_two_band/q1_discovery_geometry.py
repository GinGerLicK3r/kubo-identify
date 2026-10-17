"""Independent normalized-d diagnostic and fixed numerical 12-column assembly."""
import numpy as np
from qgeom.core.derivatives import difference
from qgeom.benchmarks.q1_two_band.q1_discovery_model import ALLOWED


def analytic(x,y,p):
    assert p['case_id'] in ALLOWED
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
        dgxy=((dot(nxx,ny)+dot(nx,nxy))/4)[...,0],dygxx=(dot(nx,nxy)/2)[...,0],radius=r[...,0])


def add_dy(fd,h,case_id):
    assert case_id in ALLOWED
    return dict(fd,dygxx=difference(fd['gxx'],h,1))


def features(g,gap,sx,sy,case_id):
    assert case_id in ALLOWED
    # E0=1; ordering is block-major and weight-minor, fixed before outcomes.
    blocks=(sx*g['gxy'].real,sy*g['gxx'].real,g['dgxy'].real,g['dygxx'].real)
    return np.stack([v*w for v in blocks for w in (1/gap,np.ones_like(gap),gap)],axis=-1)
