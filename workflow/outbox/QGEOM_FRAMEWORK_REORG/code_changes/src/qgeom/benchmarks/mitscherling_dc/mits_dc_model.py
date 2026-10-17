"""Prescribed internal-pseudospin Hamiltonians; no intracell displacement."""
import numpy as np
from qgeom.core.two_band import matrix

def matrices(x,y,p):
    sx,sy,cx,cy=np.sin(x),np.sin(y),np.cos(x),np.cos(y)
    z=np.zeros_like(x)
    return dict(H=matrix(p['cx']*cx+p['cy']*cy,p['ax']*sx,p['ay']*sy,p['m']-p['bx']*cx-p['by']*cy),
        vx=matrix(-p['cx']*sx,p['ax']*cx,z,p['bx']*sx),
        vy=matrix(-p['cy']*sy,z,p['ay']*cy,p['by']*sy))

def analytic_metric_diagnostic(x,y,p):
    d=np.stack((p['ax']*np.sin(x),p['ay']*np.sin(y),p['m']-p['bx']*np.cos(x)-p['by']*np.cos(y)),axis=-1)
    z=np.zeros_like(x)
    dx=np.stack((p['ax']*np.cos(x),z,p['bx']*np.sin(x)),axis=-1)
    dy=np.stack((z,p['ay']*np.cos(y),p['by']*np.sin(y)),axis=-1)
    norm=np.linalg.norm(d,axis=-1,keepdims=True);n=d/norm
    nx=(dx-n*np.sum(n*dx,axis=-1,keepdims=True))/norm
    ny=(dy-n*np.sum(n*dy,axis=-1,keepdims=True))/norm
    return dict(gxx=.25*np.sum(nx*nx,axis=-1),gyy=.25*np.sum(ny*ny,axis=-1),gxy=.25*np.sum(nx*ny,axis=-1))
