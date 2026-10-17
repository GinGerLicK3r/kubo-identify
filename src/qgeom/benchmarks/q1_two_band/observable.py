"""Reduced static interband q_x kernel; independent of structural adapters."""
import numpy as np
from .q1_kernel import direct_derivative


class Q1Observable:
    def evaluate_pointwise(self,model,state,config):
        matrix=model.hamiltonian(state.k,state.params)
        energy,vectors=np.linalg.eigh(matrix)
        base=dict(energies=energy,vectors=vectors,Jx=model.derivative(state.k,0,state.params),
                  Jy=model.derivative(state.k,1,state.params),Hxx=model.second_derivative(state.k,(0,0),state.params),
                  Hxy=model.second_derivative(state.k,(0,1),state.params))
        return direct_derivative(base)['Y_K']

    def tensor_metadata(self):
        return dict(kernel='Nguyen-Kozii reduced static interband paramagnetic kernel',
                    tensor=['x','y'],symmetrization='xy+yx',momentum_limit='first derivative q_x at zero',
                    frequency_limit='static reduced',occupation='lower full; upper empty',
                    broadening=None,temperature=0,units='e=hbar=a=1',target_extraction='Y_K=-(Gpxy+Gpyx)')
