"""Clean, off-resonant order-two density hierarchy for a gapped projector.

No full zero-frequency Liouvillian inverse. Equal-occupation blocks are fixed
by adiabatic projector idempotency, not discarded or damped.
"""
import numpy as np
from qgeom.observables.liouville import solve_liouville


def commutator(a,b): return a@b-b@a


def occupied_projector(hamiltonian, chemical_potential=0.):
    h=np.asarray(hamiltonian,dtype=complex)
    if h.ndim!=2 or h.shape[0]!=h.shape[1] or not np.isfinite(h).all():
        raise ValueError('Require a finite square Hamiltonian')
    if not np.allclose(h,h.conj().T,rtol=0,atol=1e-12):raise ValueError('Non-Hermitian Hamiltonian')
    e,u=np.linalg.eigh(h);occupied=e<chemical_potential
    if occupied.all() or not occupied.any() or np.any(e==chemical_potential):
        raise ValueError('Require occupied and empty subspaces separated from mu')
    p=u[:,occupied]@u[:,occupied].conj().T
    return dict(projector=p,energies=e,eigenvectors=u,occupied=occupied,
                gap=float(e[~occupied].min()-e[occupied].max()))


def _projected_solve(h,source,p,frequency):
    n=len(h);q=np.eye(n)-p
    cross=np.kron(p,q.T)+np.kron(q,p.T)
    ad=np.kron(h,np.eye(n))-np.kron(np.eye(n),h.T)
    operator=frequency*cross-cross@ad@cross+np.eye(n*n)-cross
    return np.linalg.solve(operator,cross@source.ravel()).reshape(n,n)


def second_order_density(hamiltonian, vplus, frequency, chemical_potential=0.):
    """Primary operator solves; returns unmodified complex arrays and diagnostics."""
    h=np.asarray(hamiltonian,dtype=complex);v=np.asarray(vplus,dtype=complex)
    if v.shape!=h.shape or not np.isfinite(v).all():raise ValueError('Invalid drive')
    if not np.isfinite(frequency) or frequency<=0:raise ValueError('Positive input frequency required')
    occ=occupied_projector(h,chemical_potential);p=occ['projector'];q=np.eye(len(h))-p
    if 2*frequency>=occ['gap']:raise ValueError('Require below both one- and two-photon cross-gap thresholds')
    e=occ['energies'];delta=e[:,None]-e[None,:]
    densities=[];routes=[];minima=[]
    for sign,vertex in [(1,v),(-1,v.conj().T)]:
        source=commutator(vertex,p);w=sign*frequency
        minimum=float(np.min(abs(w-delta)));minima.append(minimum)
        if minimum <= 1e-10*max(np.linalg.norm(h),1):
            r=_projected_solve(h,source,p,w);routes.append('projected_same_occupation_resonance')
        else:
            r=solve_liouville(h,source,w,eta=0.)['density'];routes.append('existing_solve_liouville')
        densities.append(p@r@q+q@r@p)
    rp,rm=densities
    source=commutator(v,rm)+commutator(v.conj().T,rp)
    k=rp@rm+rm@rp
    r20=_projected_solve(h,source,p,0.)-p@k@p+q@k@q
    return dict(projector=p,rho_plus=rp,rho_minus=rm,rho20=r20,source0=source,
                purity_source=k,gap=occ['gap'],first_order_routes=routes,
                minimum_full_denominators=minima,
                preparation='adiabatically_continued_gapped_occupied_projector')


def lehmann_density(hamiltonian,vplus,frequency,chemical_potential=0.):
    """Independent entrywise evaluation; no primary density or coefficient input."""
    occ=occupied_projector(hamiltonian,chemical_potential)
    if not np.isfinite(frequency) or frequency<=0 or 2*frequency>=occ['gap']:
        raise ValueError('Require positive off-resonant frequency below half the gap')
    e,u,f=occ['energies'],occ['eigenvectors'],occ['occupied'].astype(float)
    v=u.conj().T@np.asarray(vplus)@u
    delta=e[:,None]-e[None,:];cross=f[:,None]!=f[None,:]
    rho=[]
    for sign,vertex in [(1,v),(-1,v.conj().T)]:
        r=np.zeros_like(v);source=vertex*(f[None,:]-f[:,None])
        r[cross]=source[cross]/(sign*frequency-delta[cross]);rho.append(r)
    rp,rm=rho
    s=v@rm-rm@v+v.conj().T@rp-rp@v.conj().T
    k=rp@rm+rm@rp;r20=np.zeros_like(v)
    r20[cross]=-s[cross]/delta[cross]
    filled=(f[:,None]==1)&(f[None,:]==1);empty=(f[:,None]==0)&(f[None,:]==0)
    r20[filled]=-k[filled];r20[empty]=k[empty]
    return dict(rho_plus=u@rp@u.conj().T,rho_minus=u@rm@u.conj().T,
                rho20=u@r20@u.conj().T,projector=occ['projector'])
