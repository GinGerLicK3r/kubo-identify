"""Thin filled-band adapter around the raw optical-current backend."""
from dataclasses import dataclass
import numpy as np
from qgeom.observables.base import RawObservable
from qgeom.observables.optical import optical_tensor,absorptive_target


@dataclass
class OpticalTensorObservable(RawObservable):
    omega: float
    eta: float
    target: str
    last_response: dict | None = None

    def evaluate_pointwise(self,model,state,config):
        for name in ('omega','eta'):
            if not np.all(np.asarray(state.spectral_coordinates[name])==getattr(self,name)):
                raise ValueError('Raw spectral coordinate mismatch')
        h=model.hamiltonian(state.k,state.params)
        j=np.stack([model.derivative(state.k,a,state.params) for a in (0,1)],axis=-3)
        result=optical_tensor(h,j,self.omega,self.eta,[1,0])
        if np.any(result['energies'][...,0]>=0) or np.any(result['energies'][...,1]<=0):
            raise ValueError('mu=0 must lie in the global insulating gap')
        self.last_response=result
        return absorptive_target(result['sigma'],self.target)

    def tensor_metadata(self):
        return dict(source='OPTICAL_T001 supplied microscopic ordered-pair current formula',
                    backend='interband_optical_current_current',prefactor='+i',time_convention='exp(-i omega t)',
                    z='omega+i eta',omega=self.omega,eta=self.eta,q=[0,0],target=self.target,
                    occupations=[1,0],mu=0,temperature=0,units='e=hbar=a=1',
                    contact_scope='no intraband/diamagnetic/contact/Drude term in this specified kernel',
                    geometry_used_for_labels=False)
