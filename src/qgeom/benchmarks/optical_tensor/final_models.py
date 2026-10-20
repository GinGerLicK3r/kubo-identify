"""Two predeclared periodic families; evaluated only after functional freeze."""
import numpy as np
from qgeom.core.model import ModelMetadata
from qgeom.core.two_band import matrix


class OpticalFinalModel:
    metadata=ModelMetadata(2,((-np.pi,np.pi),(-np.pi,np.pi)),band_count=2,
                           occupation_metadata={'mu':0,'filled_lower':True})

    def hamiltonian(self,k,p):
        x,y=k[...,0],k[...,1]
        return matrix(p['a']*np.sin(x)+p['b']*np.sin(y),p['tx']*np.sin(x)+p['u']*np.sin(x+y),
                      p['ty']*np.sin(y)+p['v']*np.sin(x-y),p['m']+p['zx']*np.cos(x)+p['zy']*np.cos(y)+p['zm']*np.cos(x+y))

    def derivative(self,k,axis,p):
        x,y=k[...,0],k[...,1]
        if axis==0:
            return matrix(p['a']*np.cos(x),p['tx']*np.cos(x)+p['u']*np.cos(x+y),p['v']*np.cos(x-y),
                          -p['zx']*np.sin(x)-p['zm']*np.sin(x+y))
        if axis==1:
            return matrix(p['b']*np.cos(y),p['u']*np.cos(x+y),p['ty']*np.cos(y)-p['v']*np.cos(x-y),
                          -p['zy']*np.sin(y)-p['zm']*np.sin(x+y))
        raise ValueError('Two-dimensional model')


def analytic_bounds(p):
    lower=2*(p['m']-abs(p['zx'])-abs(p['zy'])-abs(p['zm']))
    upper=2*np.sqrt((abs(p['tx'])+abs(p['u']))**2+(abs(p['ty'])+abs(p['v']))**2+
                    (abs(p['m'])+abs(p['zx'])+abs(p['zy'])+abs(p['zm']))**2)
    return dict(gap_lower=float(lower),gap_upper=float(upper),tilt_bound=abs(p['a'])+abs(p['b']),
                globally_insulating=bool(abs(p['a'])+abs(p['b'])<lower/2))
