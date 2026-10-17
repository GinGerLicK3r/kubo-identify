"""Raw matrix DC trace, using only the permitted source Eq. (82).

No band decomposition, diagonalization, projector geometry, candidate features,
or final source conductivity weighting appears in this label backend.
"""
import numpy as np

def inverse_2x2(a):
    a=np.asarray(a,dtype=np.complex128)
    det=a[...,0,0]*a[...,1,1]-a[...,0,1]*a[...,1,0]
    out=np.empty_like(a)
    out[...,0,0]=a[...,1,1];out[...,1,1]=a[...,0,0]
    out[...,0,1]=-a[...,0,1];out[...,1,0]=-a[...,1,0]
    return out/det[...,None,None]

def green_functions(hamiltonian,energy,mu,gamma):
    """Invert the full subsystem-basis resolvents, with energy axis first."""
    if gamma<=0:raise ValueError('Positive broadening required')
    h=np.asarray(hamiltonian).reshape(-1,2,2)
    z=np.asarray(energy).reshape(-1,1,1,1)+mu
    eye=np.eye(2)
    ar=(z+1j*gamma)*eye-h[None]
    aa=(z-1j*gamma)*eye-h[None]
    return inverse_2x2(ar),inverse_2x2(aa)

def spectral_matrix(gr,ga):
    return -(gr-ga)/(2j*np.pi)

def symmetric_dc_integrand(hamiltonian,velocity,nodes,weights,temperature,mu,gamma,chunk=16):
    """Return y(k)=-pi int f'(eps) tr[A vx A vx] and raw matrix diagnostics."""
    if temperature<=0:raise ValueError('Positive temperature required')
    shape=hamiltonian.shape[:-2];h=np.asarray(hamiltonian).reshape(-1,2,2)
    vx=np.asarray(velocity).reshape(-1,2,2)
    label=np.zeros(len(h),dtype=np.complex128)
    qa=dict(inverse_residual_max=0.,spectral_hermitian_max=0.,spectral_min_eigenvalue=float('inf'))
    for start in range(0,len(nodes),chunk):
        en=np.asarray(nodes[start:start+chunk]);qw=np.asarray(weights[start:start+chunk])
        gr,ga=green_functions(h,en,mu,gamma)
        for sign,g in ((1,gr),(-1,ga)):
            operator=(en[:,None,None,None]+mu+sign*1j*gamma)*np.eye(2)-h[None]
            qa['inverse_residual_max']=max(qa['inverse_residual_max'],float(np.max(np.abs(operator@g-np.eye(2)))))
        a=spectral_matrix(gr,ga)
        qa['spectral_hermitian_max']=max(qa['spectral_hermitian_max'],float(np.max(np.abs(a-np.swapaxes(a.conj(),-1,-2)))))
        # Eigenvalue of a Hermitian 2x2 matrix, solely a positivity diagnostic of A.
        d0,d1=a[...,0,0].real,a[...,1,1].real
        minimum=.5*(d0+d1-np.sqrt((d0-d1)**2+4*np.abs(a[...,0,1])**2))
        qa['spectral_min_eigenvalue']=min(qa['spectral_min_eigenvalue'],float(minimum.min()))
        av=a@vx[None]
        tr=np.trace(av@av,axis1=-2,axis2=-1)
        minus_fprime=1/(4*temperature*np.cosh(en/(2*temperature))**2)
        label += np.pi*np.sum((qw*minus_fprime)[:,None]*tr,axis=0)
    qa.update(label_imaginary_max=float(np.max(np.abs(label.imag))),label_minimum=float(label.real.min()))
    return label.reshape(shape),qa
