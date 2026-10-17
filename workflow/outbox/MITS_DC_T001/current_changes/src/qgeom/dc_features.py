"""Independent eigensystem/projector features; no matrix Kubo label imports."""
import numpy as np
from .geometry import occupied_projector
from .q1_geometry import difference
from .spectral import primitive_integrals

def projector_metric(vectors,h):
    p=occupied_projector(vectors)
    px,py=difference(p,h,0),difference(p,h,1)
    tr=lambda a:np.trace(a,axis1=-2,axis2=-1).real
    return dict(gxx=.5*tr(px@px),gyy=.5*tr(py@py),gxy=.5*tr(px@py))

def band_geometry(hamiltonian,vx,vy,h):
    energies,vectors=np.linalg.eigh(hamiltonian)
    velocities={}
    for name,vertex in [('x',vx),('y',vy)]:
        v=np.einsum('...in,...ij,...jn->...n',vectors.conj(),vertex,vectors).real
        velocities['vp'+name+'2']=v[...,1]**2
        velocities['vm'+name+'2']=v[...,0]**2
    return dict(energies=energies,vectors=vectors,gap=energies[...,1]-energies[...,0],
        structures=dict(**velocities,**projector_metric(vectors,h)))

def design_matrix(bands,condition,quadrature,library):
    nodes,weights=quadrature.nodes_weights()
    primitives=primitive_integrals(bands['energies'],nodes,weights,condition['temperature'],
        condition['chemical_potential'],condition['gamma'])
    return library.evaluate(primitives,bands['structures'],bands['gap']),primitives
