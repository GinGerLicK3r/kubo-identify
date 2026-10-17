"""Local Hamiltonian jets and their structural design, without label evaluation."""
import numpy as np
from qgeom import geometry

def local_jets(points,templates):
    """Gap-scaled off-diagonal jets condition measurements, not learner inputs."""
    coords=np.asarray(points); template=np.asarray(templates)
    h=np.zeros((len(coords),len(template),2,2),complex); v=np.zeros_like(h)
    h[...,0,0]=coords[:,0,None]; h[...,1,1]=coords[:,1,None]
    v[...,0,0]=template[:,0]; v[...,1,1]=template[:,1]
    v[...,0,1]=(coords[:,0]-coords[:,1])[:,None]*(template[:,2]+1j*template[:,3])
    v[...,1,0]=v[...,0,1].conj()
    return h,v


def local_structures(h,v):
    e,u=np.linalg.eigh(h)
    dp=geometry.spectral_projector_derivative(e,u,v,0)
    metric=geometry.quantum_metric_from_projector_derivatives(dp,dp)
    return np.stack((v[...,0,0].real**2,v[...,1,1].real**2,metric),axis=-1)
