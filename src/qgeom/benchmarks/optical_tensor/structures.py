"""All six admitted hypotheses, identically supplied to both scalar targets."""
import numpy as np
from qgeom.core.bands import diagonalize_state
from qgeom.geometry.projectors import (spectral_projector_derivative,quantum_metric_from_projector_derivatives,
                                      berry_curvature_from_projector_derivatives)
from qgeom.geometry.structures import StructuralChannel
from qgeom.discovery.grammar import StructureGrammar

PARITY=dict(g_xx='even',g_yy='even',g_xy='even',Omega_xy='odd',v_lower_x_sq='even',v_upper_x_sq='even')


def band_state(model,state,config):
    bands=diagonalize_state(model,state,config)
    a,b=[spectral_projector_derivative(bands.energies,bands.vectors,j,0) for j in bands.derivatives]
    lower=bands.vectors[..., :,0];p=lower[..., :,None]*lower.conj()[...,None,:]
    adj=bands.vectors.swapaxes(-1,-2).conj()
    vx=np.diagonal(adj@bands.derivatives[0]@bands.vectors,axis1=-2,axis2=-1).real
    bands.context.update(g_xx=quantum_metric_from_projector_derivatives(a,a),
        g_yy=quantum_metric_from_projector_derivatives(b,b),g_xy=quantum_metric_from_projector_derivatives(a,b),
        Omega_xy=berry_curvature_from_projector_derivatives(p,a,b),v_lower_x_sq=vx[...,0]**2,v_upper_x_sq=vx[...,1]**2)
    return bands


def g_xx(b,c): return b.context['g_xx']
def g_yy(b,c): return b.context['g_yy']
def g_xy(b,c): return b.context['g_xy']
def Omega_xy(b,c): return b.context['Omega_xy']
def v_lower_x_sq(b,c): return b.context['v_lower_x_sq']
def v_upper_x_sq(b,c): return b.context['v_upper_x_sq']


def grammar():
    functions=[g_xx,g_yy,g_xy,Omega_xy,v_lower_x_sq,v_upper_x_sq]
    signatures=[('x','x'),('y','y'),('sym_x','y'),('antisym_x','y'),('x','x'),('x','x')]
    return StructureGrammar([StructuralChannel(f.__name__,t,2,f) for f,t in zip(functions,signatures)],2)


def channel_metadata():
    return [dict(**p.definition(),complex_conjugation_parity=PARITY[p.name],band='lower' if p.name[:2] in ('g_','Om') else p.name.split('_')[1],
                 curvature_convention='A=i<u|du>; Omega=i Tr(P[dPx,dPy])' if p.name=='Omega_xy' else None)
            for p in grammar().primitives]
