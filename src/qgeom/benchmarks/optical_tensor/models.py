"""The two prescribed periodic controls and fixed local current jets."""
import numpy as np
from qgeom.core.model import ModelMetadata,MatrixJetModel,PointState
from qgeom.core.two_band import matrix


class PeriodicOpticalModel:
    metadata=ModelMetadata(2,((-np.pi,np.pi),(-np.pi,np.pi)),band_count=2,
                           occupation_metadata={'mu':0,'filled_lower':True})

    def hamiltonian(self,k,params):
        x,y=k[...,0],k[...,1]
        return matrix(np.zeros_like(x),params['tx']*np.sin(x),params['ty']*np.sin(y),
                      params['m']+np.cos(x)+np.cos(y))

    def derivative(self,k,axis,params):
        x,y=k[...,0],k[...,1];zero=np.zeros_like(x)
        if axis==0: values=(params['tx']*np.cos(x),zero,-np.sin(x))
        elif axis==1: values=(zero,params['ty']*np.cos(y),-np.sin(y))
        else: raise ValueError('Two-dimensional model')
        return matrix(zero,*values)


def local_model(coordinates,bank):
    count=len(bank);h=np.zeros((count,2,2),complex)
    h[:,0,0]=coordinates['E_lower'];h[:,1,1]=coordinates['E_upper']
    model=MatrixJetModel(h,(bank[:,0],bank[:,1]),ModelMetadata(2,((0,count),(0,1)),
                         {'local_Taylor_jets':True},2,{'mu':0,'occupations':[1,0]}))
    state=PointState(np.column_stack((np.arange(count),np.zeros(count))),{},
                     'optical_'+str(coordinates),'calibration',coordinates)
    return model,state
