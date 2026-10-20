"""Raw interband current-current optical tensor, without geometric features.

sigma_ab(z) = i sum_{n!=m} (f_n-f_m)/(E_m-E_n)
              J_a[n,m] J_b[m,n] / (E_n-E_m+z).
Conventions: exp(-i omega t), z=omega+i eta, e=hbar=1, prefactor +i.
Both ordered pairs are retained. No intraband, diamagnetic/contact or Drude
piece is added to this explicitly supplied interband kernel.
"""
import numpy as np


def optical_tensor(hamiltonian,currents,omega,eta,occupations,eigenvectors=None):
    h=np.asarray(hamiltonian,dtype=complex);j=np.asarray(currents,dtype=complex)
    if h.ndim<2 or h.shape[-1]!=h.shape[-2] or h.shape[-1]<2:
        raise ValueError('Require a square multiband Hamiltonian')
    n=h.shape[-1]
    if j.ndim<3 or j.shape[-2:]!=(n,n): raise ValueError('Current matrices need a vertex axis')
    if not np.isfinite(h).all() or not np.isfinite(j).all(): raise ValueError('Nonfinite bare matrices')
    h_defect=np.linalg.norm(h-h.swapaxes(-1,-2).conj(),axis=(-2,-1))
    j_defect=np.linalg.norm(j-j.swapaxes(-1,-2).conj(),axis=(-2,-1))
    if np.max(h_defect)>1e-11 or np.max(j_defect)>1e-11: raise ValueError('Non-Hermitian bare matrix')
    omega=float(omega);eta=float(eta)
    if not np.isfinite(omega) or omega<=0 or not np.isfinite(eta) or eta<=0:
        raise ValueError('Require positive finite frequency and retarded eta')
    energies,u=np.linalg.eigh(h)
    if np.any(np.diff(energies,axis=-1)<=1e-10): raise ValueError('Degenerate bands')
    if eigenvectors is not None: u=np.asarray(eigenvectors,dtype=complex)
    if u.shape!=h.shape: raise ValueError('Eigensystem shape differs')
    residual=np.linalg.norm(h@u-u*energies[...,None,:],axis=(-2,-1))
    orthogonal=np.linalg.norm(u.swapaxes(-1,-2).conj()@u-np.eye(n),axis=(-2,-1))
    if np.max(residual)>1e-11 or np.max(orthogonal)>1e-11: raise ValueError('Invalid eigensystem')
    f=np.broadcast_to(np.asarray(occupations,dtype=float),energies.shape)
    if not np.isfinite(f).all() or np.any((f<0)|(f>1)): raise ValueError('Invalid occupations')
    band_j=u.swapaxes(-1,-2).conj()[...,None,:,:]@j@u[...,None,:,:]
    vertices=band_j.shape[-3]
    terms=np.zeros(band_j.shape[:-3]+(n,n,vertices,vertices),complex)
    for lower in range(n):
        for upper in range(n):
            if lower==upper: continue
            gap=energies[...,upper]-energies[...,lower]
            weight=1j*(f[...,lower]-f[...,upper])/gap/(omega-gap+1j*eta)
            product=np.einsum('...a,...b->...ab',band_j[..., :,lower,upper],band_j[..., :,upper,lower])
            terms[...,lower,upper,:,:]=weight[...,None,None]*product
    sigma=terms.sum(axis=(-4,-3))
    return dict(sigma=sigma,ordered_terms=terms,energies=energies,vectors=u,occupations=f,
                qa=dict(H_hermiticity=float(np.max(h_defect)),J_hermiticity=float(np.max(j_defect)),
                        eigensystem_residual=float(np.max(residual)),orthogonality=float(np.max(orthogonal)),
                        ordered_pair_count=n*(n-1)))


def hermitian_absorptive(sigma):
    """(sigma+sigma^dagger)/2 on the two current-vertex axes."""
    value=np.asarray(sigma,dtype=complex)
    if value.ndim<2 or value.shape[-1]!=value.shape[-2] or not np.isfinite(value).all():
        raise ValueError('Require a finite square optical tensor')
    return .5*(value+value.swapaxes(-1,-2).conj())


def absorptive_target(sigma,target):
    value=hermitian_absorptive(sigma)
    if target=='real_absorptive_xx': return value[...,0,0].real
    if target=='imag_absorptive_xy': return value[...,0,1].imag
    raise ValueError('Unknown absorptive tensor projection')
