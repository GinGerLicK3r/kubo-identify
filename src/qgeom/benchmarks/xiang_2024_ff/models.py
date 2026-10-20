"""Fixed insulating Fourier-Pauli controls, with analytic current vertices."""
import numpy as np
from qgeom.core.model import ModelMetadata
from qgeom.core.two_band import matrix


class XiangCalibrationModel:
    metadata=ModelMetadata(2,((-np.pi,np.pi),(-np.pi,np.pi)),
        {'parameters':['a','b','c','tx','ty','u','v','m','zx','zy','zm']},2,
        {'mu':0.,'temperature':0.,'lower':1.,'upper':0.})

    def hamiltonian(self,k,params):
        x,y=np.asarray(k)[...,0],np.asarray(k)[...,1];p=params
        return matrix(p['a']*np.sin(x)+p['b']*np.sin(y)+p['c']*np.sin(x+y),
            p['tx']*np.sin(x)+p['u']*np.sin(x+y),p['ty']*np.sin(y)+p['v']*np.sin(x-y),
            p['m']+p['zx']*np.cos(x)+p['zy']*np.cos(y)+p['zm']*np.cos(x+y))

    def derivative(self,k,axis,params):
        x,y=np.asarray(k)[...,0],np.asarray(k)[...,1];p=params
        if axis==0:
            return matrix(p['a']*np.cos(x)+p['c']*np.cos(x+y),p['tx']*np.cos(x)+p['u']*np.cos(x+y),
                          p['v']*np.cos(x-y),-p['zx']*np.sin(x)-p['zm']*np.sin(x+y))
        if axis==1:
            return matrix(p['b']*np.cos(y)+p['c']*np.cos(x+y),p['u']*np.cos(x+y),
                          p['ty']*np.cos(y)-p['v']*np.cos(x-y),-p['zy']*np.sin(y)-p['zm']*np.sin(x+y))
        raise ValueError('Only spatial axes x and y are defined')
