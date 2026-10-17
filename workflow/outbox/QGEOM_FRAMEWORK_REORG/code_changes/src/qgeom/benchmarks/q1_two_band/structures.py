"""Numerical projector structures; energy factors remain separate coordinates."""
import numpy as np
from qgeom.core.bands import diagonalize_state
from qgeom.geometry.structures import StructuralChannel
from qgeom.discovery.grammar import StructureGrammar
from .q1_geometry import evaluate,difference


def band_state(model,state,config):
    bands=diagonalize_state(model,state,config)
    h=config['grid_spacing']
    geometry=evaluate(bands.vectors,h)
    geometry['dygxx']=difference(geometry['gxx'],h,1)
    bands.context['geometry']=geometry
    sums=[np.trace(d,axis1=-2,axis2=-1).real for d in bands.derivatives]
    bands.context['spectral_coordinates']=dict(Delta=bands.energies[...,1]-bands.energies[...,0],Sx=sums[0],Sy=sums[1])
    return bands


def gxy(b,c): return b.context['geometry']['gxy'].real
def gxx(b,c): return b.context['geometry']['gxx'].real
def dgxy(b,c): return b.context['geometry']['dgxy'].real
def dygxx(b,c): return b.context['geometry']['dygxx'].real


def grammar():
    return StructureGrammar([StructuralChannel(n,t,o,f) for n,t,o,f in
        [('gxy',('x','y'),2,gxy),('gxx',('x','x'),2,gxx),('dx_gxy',('x','x','y'),3,dgxy),('dy_gxx',('y','x','x'),3,dygxx)]],3)
