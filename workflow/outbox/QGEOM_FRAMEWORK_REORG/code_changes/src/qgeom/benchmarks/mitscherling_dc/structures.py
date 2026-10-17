"""Velocity-square and metric structures without spectral coefficient functions."""
import numpy as np
from qgeom.geometry.projectors import spectral_projector_derivative,quantum_metric_from_projector_derivatives
from qgeom.geometry.structures import StructuralChannel
from qgeom.discovery.grammar import StructureGrammar


def velocity_plus_squared(b,c):
    u=b.vectors[..., :,1]
    return np.einsum('...i,...ij,...j->...',u.conj(),b.derivatives[0],u).real**2


def velocity_minus_squared(b,c):
    u=b.vectors[..., :,0]
    return np.einsum('...i,...ij,...j->...',u.conj(),b.derivatives[0],u).real**2


def metric_xx(b,c):
    dp=spectral_projector_derivative(b.energies,b.vectors,b.derivatives[0],0)
    return quantum_metric_from_projector_derivatives(dp,dp)


def grammar():
    return StructureGrammar([StructuralChannel(n,('x','x'),2,f) for n,f in
        [('v_plus_squared',velocity_plus_squared),('v_minus_squared',velocity_minus_squared),('gxx',metric_xx)]],2)
