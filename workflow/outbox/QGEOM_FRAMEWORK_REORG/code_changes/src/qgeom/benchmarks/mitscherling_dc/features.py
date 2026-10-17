"""Independent eigensystem/projector features; no matrix Kubo label imports."""
import numpy as np
from qgeom.geometry.projectors import occupied_projector, spectral_projector_derivative, quantum_metric_from_projector_derivatives, SPECTRAL_GEOMETRY_VERSION
from qgeom.core.derivatives import difference
from qgeom.benchmarks.mitscherling_dc.spectral import primitive_integrals

def projector_metric(vectors,h):
    p=occupied_projector(vectors)
    px,py=difference(p,h,0),difference(p,h,1)
    tr=lambda a:np.trace(a,axis1=-2,axis2=-1).real
    return dict(gxx=.5*tr(px@px),gyy=.5*tr(py@py),gxy=.5*tr(px@py))

def band_geometry(hamiltonian,vx,vy,h=None,metric_backend='spectral_projector',gap_tol=1e-10):
    """Two-band DC structures; prefer spectral geometry when dH/dk is supplied.

    vx and vy are the actual Hamiltonian derivatives. The general spectral
    API lives in geometry.py; these particular velocity structures are two-band.
    Finite differences require a positive spacing on the two periodic axes.
    """
    if hamiltonian.shape[-2:] != (2,2):
        raise ValueError('DC candidate structures require two bands')
    energies,vectors=np.linalg.eigh(hamiltonian)
    if metric_backend=='spectral_projector':
        px=spectral_projector_derivative(energies,vectors,vx,0,gap_tol)
        py=spectral_projector_derivative(energies,vectors,vy,0,gap_tol)
        metric=dict(gxx=quantum_metric_from_projector_derivatives(px,px),
            gyy=quantum_metric_from_projector_derivatives(py,py),
            gxy=quantum_metric_from_projector_derivatives(px,py))
        version=SPECTRAL_GEOMETRY_VERSION
    elif metric_backend=='projector_fd':
        if h is None or not np.isfinite(h) or h<=0:
            raise ValueError('Projector finite differences require positive spacing')
        metric=projector_metric(vectors,h);version='centered_periodic_projector_fd_v1'
    else:
        raise ValueError('Unknown metric backend: '+str(metric_backend))
    velocities={}
    for name,vertex in [('x',vx),('y',vy)]:
        v=np.einsum('...in,...ij,...jn->...n',vectors.conj(),vertex,vectors).real
        velocities['vp'+name+'2']=v[...,1]**2
        velocities['vm'+name+'2']=v[...,0]**2
    return dict(energies=energies,vectors=vectors,gap=energies[...,1]-energies[...,0],
        structures=dict(**velocities,**metric),metric_backend=metric_backend,geometry_version=version)

def design_matrix(bands,condition,quadrature,library):
    nodes,weights=quadrature.nodes_weights()
    primitives=primitive_integrals(bands['energies'],nodes,weights,condition['temperature'],
        condition['chemical_potential'],condition['gamma'])
    return library.evaluate(primitives,bands['structures'],bands['gap']),primitives
