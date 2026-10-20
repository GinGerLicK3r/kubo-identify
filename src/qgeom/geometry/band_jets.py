"""Gauge-invariant band geometry and energy jets, independent of responses."""
import numpy as np
from .projectors import (spectral_projector_derivative,
    quantum_metric_from_projector_derivatives, berry_curvature_from_projector_derivatives)


def band_jet_geometry(bands, second_derivatives):
    """Return P,dP,g,Omega,v,h for isolated bands and analytic Hamiltonian jets.

    second_derivatives has shape (..., dimension, dimension, bands, bands).
    Geometry/energy tensors have trailing (band, spatial indices...).
    """
    e,u=bands.energies,bands.vectors
    d=len(bands.derivatives);nb=e.shape[-1];dd=np.asarray(second_derivatives)
    if dd.shape!=e.shape[:-1]+(d,d,nb,nb) or not np.isfinite(dd).all():
        raise ValueError('Finite Hamiltonian Hessian with matching batch/spatial/band axes required')
    if not np.allclose(dd,dd.swapaxes(-1,-2).conj(),rtol=0,atol=1e-11):
        raise ValueError('Hamiltonian Hessian must be Hermitian')
    if not np.allclose(dd,dd.swapaxes(-4,-3),rtol=0,atol=1e-11):
        raise ValueError('Hamiltonian mixed derivatives must commute')
    p=bands.projectors;adj=u.swapaxes(-1,-2).conj()
    matrix_elements=[adj@v@u for v in bands.derivatives]
    velocity=np.stack([np.diagonal(v,axis1=-2,axis2=-1).real for v in matrix_elements],axis=-1)
    dp=np.stack([np.stack([spectral_projector_derivative(e,u,v,n) for v in bands.derivatives],axis=-3) for n in range(nb)],axis=-4)
    metric=np.empty(e.shape+(d,d));omega=np.empty_like(metric);hessian=np.empty_like(metric)
    for n in range(nb):
        for i in range(d):
            for j in range(d):
                metric[...,n,i,j]=quantum_metric_from_projector_derivatives(dp[...,n,i,:,:],dp[...,n,j,:,:])
                omega[...,n,i,j]=berry_curvature_from_projector_derivatives(p[...,n,:,:],dp[...,n,i,:,:],dp[...,n,j,:,:])
                direct=(adj@dd[...,i,j,:,:]@u)[...,n,n].real
                virtual=sum(2*(matrix_elements[i][...,n,m]*matrix_elements[j][...,m,n]).real/(e[...,n]-e[...,m]) for m in range(nb) if m!=n)
                hessian[...,n,i,j]=direct+virtual
    return dict(energies=e,projectors=p,dprojectors=dp,metric=metric,curvature=omega,velocities=velocity,hessians=hessian)
