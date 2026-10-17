"""Mitscherling benchmark Hamiltonian adapter; no learner or geometry imports."""
import numpy as np
from qgeom.core.model import ModelMetadata
from .mits_dc_model import matrices


class MitscherlingModel:
    metadata=ModelMetadata(2,((-np.pi,np.pi),(-np.pi,np.pi)),{'parameters':['cx','cy','ax','ay','m','bx','by']},2)
    def hamiltonian(self,k,params): return matrices(k[...,0],k[...,1],params)['H']
    def derivative(self,k,axis,params):
        if axis not in (0,1): raise ValueError('Only x and y axes')
        return matrices(k[...,0],k[...,1],params)[('vx','vy')[axis]]
