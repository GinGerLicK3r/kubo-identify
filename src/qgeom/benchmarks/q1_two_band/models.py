"""Preserved Q1 training Hamiltonians exposed through the model protocol."""
from qgeom.core.model import ModelMetadata
from .q1_discovery_model import matrices
import numpy as np


class Q1Model:
    metadata=ModelMetadata(2,((-np.pi,np.pi),(-np.pi,np.pi)),{'families':'H1-H6 prescribed training/validation'},2,
                           {'lower':'occupied','upper':'empty'})

    def hamiltonian(self,k,params): return matrices(k[...,0],k[...,1],params)['H']
    def derivative(self,k,axis,params):
        if axis not in (0,1): raise ValueError('Only x and y axes')
        return matrices(k[...,0],k[...,1],params)[('Jx','Jy')[axis]]
    def second_derivative(self,k,axes,params):
        key={(0,0):'Hxx',(0,1):'Hxy',(1,0):'Hxy'}[tuple(axes)]
        return matrices(k[...,0],k[...,1],params)[key]
