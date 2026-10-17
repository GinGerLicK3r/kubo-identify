"""Tiny structural pipeline demonstration; no research experiment or refit."""
import numpy as np
from qgeom.core.model import PointState
from qgeom.core.domain import periodic_grid
from qgeom.discovery.pipeline import build_discovery_dataset
from .models import Q1Model
from .observable import Q1Observable
from .structures import grammar,band_state


def smoke(n=8):
    if n<4 or n>16: raise ValueError('This example is restricted to a tiny 4-16 grid')
    params=dict(case_id='H1',s=.85,tx=.9,ty=1.1,u=.15,v=-.1,m=3.35,zx=.9,zy=.75,zm=.2,a=.16,b=-.11,c=.08)
    x,y=periodic_grid(n)
    state=PointState(np.stack((x,y),axis=-1),params,'Q1_smoke','train')
    return build_discovery_dataset(Q1Model(),Q1Observable(),grammar(),[state],dict(grid_spacing=2*np.pi/n),band_state)
