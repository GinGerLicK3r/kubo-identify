"""Orbital-basis finite-frequency linear matrix response, independent of geometry.

For exp(-i*frequency*t), solve (frequency+i*eta) rho - [H,rho] = source.
The caller supplies the microscopic source, including its physical sign and
field normalization. No eigensystem, band denominator, or benchmark is used.
Vectorization is C order: ad_H = H (x) I - I (x) H.T.
"""
import numpy as np


def solve_liouville(hamiltonian,source,frequency,eta=0.):
    h=np.asarray(hamiltonian,dtype=complex);s=np.asarray(source,dtype=complex)
    if h.ndim<2 or h.shape[-1]!=h.shape[-2] or s.shape[-2:]!=h.shape[-2:]:
        raise ValueError('Hamiltonian and source must end in equal square matrices')
    if not np.isfinite(h).all() or not np.isfinite(s).all(): raise ValueError('Nonfinite operator')
    if not np.allclose(h,h.swapaxes(-1,-2).conj(),rtol=0,atol=1e-12): raise ValueError('Non-Hermitian Hamiltonian')
    w=np.asarray(frequency,dtype=float)
    if not np.isfinite(w).all() or np.any(w==0) or not np.isfinite(eta) or eta<0:
        raise ValueError('Require finite nonzero signed frequency and nonnegative eta')
    h,s=np.broadcast_arrays(h,s)
    n=h.shape[-1];eye=np.eye(n)
    commutator=np.einsum('...ik,jl->...ijkl',h,eye)-np.einsum('ik,...lj->...ijkl',eye,h)
    operator=(w+1j*eta)[...,None,None]*np.eye(n*n)-commutator.reshape(h.shape[:-2]+(n*n,n*n))
    rhs=s.reshape(s.shape[:-2]+(n*n,))
    density=np.linalg.solve(operator,rhs[...,None])[...,0]
    residual=np.einsum('...ij,...j->...i',operator,density)-rhs
    source_norm=np.linalg.norm(rhs,axis=-1)
    return dict(density=density.reshape(density.shape[:-1]+(n,n)),
                residual_norm=np.linalg.norm(residual,axis=-1),source_norm=source_norm,
                relative_residual=np.linalg.norm(residual,axis=-1)/np.maximum(source_norm,1e-12))


def contract_current(current,density):
    """Tr[J rho], retaining the full complex response amplitude."""
    return np.einsum('...ij,...ji->...',np.asarray(current),np.asarray(density))
