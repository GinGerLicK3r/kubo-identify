"""Supplied structural grammar, independent of the microscopic response path."""
import numpy as np
from qgeom.core.bands import diagonalize_state
from qgeom.geometry.projectors import spectral_projector_derivative,quantum_metric_from_projector_derivatives
from qgeom.geometry.structures import StructuralChannel
from qgeom.discovery.grammar import StructureGrammar


def band_state(model,state,config):
    bands=diagonalize_state(model,state,config)
    derivative=[spectral_projector_derivative(bands.energies,bands.vectors,j,0) for j in bands.derivatives]
    metric=lambda a,b:quantum_metric_from_projector_derivatives(derivative[a],derivative[b])
    adj=bands.vectors.swapaxes(-1,-2).conj()
    velocities=[np.diagonal(adj@j@bands.vectors,axis1=-2,axis2=-1).real for j in bands.derivatives]
    bands.context.update(gxx=metric(0,0),gyy=metric(1,1),gxy=metric(0,1),vx=velocities[0],vy=velocities[1])
    return bands


def gxx(b,c): return b.context['gxx']
def trace_metric(b,c): return b.context['gxx']+b.context['gyy']
def v_plus_x_squared(b,c): return b.context['vx'][...,1]**2
def v_minus_x_squared(b,c): return b.context['vx'][...,0]**2
def gxy(b,c): return b.context['gxy']
def v_plus_x_v_plus_y(b,c): return b.context['vx'][...,1]*b.context['vy'][...,1]
def v_minus_x_v_minus_y(b,c): return b.context['vx'][...,0]*b.context['vy'][...,0]


def grammar(component):
    if component=='xx': functions=[gxx,trace_metric,v_plus_x_squared,v_minus_x_squared];signature=('x','x')
    elif component=='sym_xy': functions=[gxy,v_plus_x_v_plus_y,v_minus_x_v_minus_y];signature=('sym_x','y')
    else: raise ValueError('Unknown tensor projection')
    # Never add gyy alongside gxx and trace_metric: that triple is dependent.
    return StructureGrammar([StructuralChannel(f.__name__,signature,2,f) for f in functions],2)
