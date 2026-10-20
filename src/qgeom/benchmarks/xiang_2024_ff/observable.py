"""Microscopic Xiang Eqs. (5)-(7), without any geometric response formula.

Indices m,n refer to the row/column of rho. Eq. (6) source per field
harmonic is (f_n-f_m) r_mn + i delta_mn partial_k f_m. The latter vanishes
in this globally insulating, completely filled/empty-band sector.
Thus S=[r,rho0] with a PLUS sign; i d_t rho=[H,rho]+E(t) S.
J is the bare velocity vertex in the supplied e=hbar=1 convention.
L1 sums explicit band harmonics. L2 solves in the original orbital basis.
Only eigensystems and bare dipole conversion are shared between routes.
"""
from dataclasses import dataclass
import numpy as np
from qgeom.observables.liouville import solve_liouville
from qgeom.observables.harmonics import extract_harmonics


def bare_band_data(h,currents,vectors=None):
    h=np.asarray(h);currents=np.asarray(currents)
    if h.shape[-2:]!=(2,2) or currents.shape[-3:]!=(2,2,2): raise ValueError('This adapter requires two bands/two currents')
    if not np.isfinite(h).all() or not np.isfinite(currents).all(): raise ValueError('Nonfinite matrix')
    if not np.allclose(h,h.swapaxes(-1,-2).conj(),rtol=0,atol=1e-12): raise ValueError('Non-Hermitian Hamiltonian')
    if not np.allclose(currents,currents.swapaxes(-1,-2).conj(),rtol=0,atol=1e-12): raise ValueError('Non-Hermitian current')
    energies,u=np.linalg.eigh(h)
    if np.any(energies[...,0]>=0) or np.any(energies[...,1]<=0): raise ValueError('mu=0 must be in the insulating gap')
    if np.any(energies[...,1]-energies[...,0]<2.): raise ValueError('Gap below frozen safe minimum')
    if vectors is not None:
        u=np.asarray(vectors)
        if not np.allclose(h@u,u*energies[...,None,:],rtol=0,atol=1e-12): raise ValueError('Invalid supplied eigensystem')
        if not np.allclose(u.swapaxes(-1,-2).conj()@u,np.eye(2),rtol=0,atol=1e-12): raise ValueError('Nonorthonormal eigenvectors')
    j=u.swapaxes(-1,-2).conj()[...,None,:,:]@currents@u[...,None,:,:]
    differences=energies[..., :,None]-energies[...,None,:]
    off=~np.eye(2,dtype=bool)
    dipoles=np.zeros_like(j)
    np.divide(j,1j*differences[...,None,:,:],out=dipoles,where=off)
    return dict(hamiltonian=h,currents=currents,energies=energies,vectors=u,band_currents=j,dipoles=dipoles,
                energy_differences=differences,occupations=np.array([1.,0.]))


def validate_frequency(data,frequency,eta):
    frequency=float(frequency)
    if not np.isfinite(frequency) or frequency==0 or not np.isfinite(eta) or eta<0: raise ValueError('Invalid signed frequency/regulator')
    minimum=float(np.min(data['energies'][...,1]-data['energies'][...,0]))
    if abs(frequency)>0.60*minimum*(1+1e-14): raise ValueError('Frequency exceeds the frozen subgap sector')
    denominators=frequency-data['energy_differences']
    if np.any(np.abs(denominators)<=1e-12): raise ValueError('Resonant denominator')
    return frequency


def band_harmonic_response(data,frequency,eta=0.):
    """Eq. (6) per unit complex field amplitude; no orbital solver call."""
    frequency=validate_frequency(data,frequency,eta)
    f=data['occupations'];numerator=data['dipoles']*(f[None,:]-f[:,None])
    density=numerator/(frequency-data['energy_differences'][...,None,:,:]+1j*eta)
    chi=np.einsum('...bij,...aji->...ba',data['band_currents'],density)
    return dict(chi=chi,density=density,route='L1_band_harmonics')


def orbital_liouville_response(data,frequency,eta=0.):
    """Eq. (5) orbital commutator and dense superoperator; never calls L1."""
    frequency=validate_frequency(data,frequency,eta)
    u=data['vectors'];adj=u.swapaxes(-1,-2).conj()
    rho0=(u*data['occupations'][...,None,:])@adj
    dipoles=u[...,None,:,:]@data['dipoles']@adj[...,None,:,:]
    source=dipoles@rho0[...,None,:,:]-rho0[...,None,:,:]@dipoles
    solution=solve_liouville(data['hamiltonian'][...,None,:,:],source,frequency,eta)
    chi=np.einsum('...bij,...aji->...ba',data['currents'],solution['density'])
    return dict(chi=chi,density=solution['density'],source=source,route='L2_orbital_superoperator',
                solve_residual_max=float(np.max(solution['relative_residual'])))


def project_tensor(chi,component):
    if component=='xx': return chi[...,0,0]
    if component=='sym_xy': return (chi[...,0,1]+chi[...,1,0])/2
    raise ValueError('Only the two frozen tensor projections are authorized')


@dataclass
class XiangFiniteFrequencyObservable:
    omega: float
    component: str
    route: str = 'L1'
    eta: float = 0.
    last_response: dict | None = None

    def evaluate_pointwise(self,model,state,config):
        coordinate=np.asarray(state.spectral_coordinates['omega'],dtype=float)
        if not np.all(coordinate==self.omega): raise ValueError('Declared frequency differs from PointState spectral coordinate')
        if self.omega<=0: raise ValueError('The target is defined for positive frequency')
        h=model.hamiltonian(state.k,state.params)
        currents=np.stack([model.derivative(state.k,a,state.params) for a in (0,1)],axis=-3)
        data=bare_band_data(h,currents)
        if self.route not in ('L1','L2'): raise ValueError('Unknown raw response route')
        response=(band_harmonic_response if self.route=='L1' else orbital_liouville_response)(data,self.omega,self.eta)
        self.last_response=response
        return extract_harmonics(project_tensor(response['chi'],self.component),omega=self.omega)['sine_div_omega']

    def tensor_metadata(self):
        return dict(source='Xiang et al., arXiv:2307.07145v3, microscopic Eqs. (5)-(7)',
            backend='liouville_linear_response',route=self.route,component=self.component,q=[0.,0.],omega=self.omega,
            frequency_coordinate='PointState.spectral_coordinates[omega]',time_convention='Re[chi exp(-i omega t)]',
            field='E0 cos(omega t); each signed field harmonic E0/2',target='sine/omega',
            source_operator='[r_alpha,rho0], plus sign',current_contraction='Tr[J_beta rho]',
            filling='lower=1, upper=0, globally insulating',occupation_gradient='zero in this sector only',
            chemical_potential=0.,temperature=0.,eta=self.eta,units='e=hbar=k_B=a=1')
