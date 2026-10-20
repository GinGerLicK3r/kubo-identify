"""Explicit straight-bond magnetic source and independent current audit."""
import numpy as np


def _area(positions):
    r=np.asarray(positions,dtype=float)
    if r.ndim!=2 or r.shape[1]!=2 or not np.isfinite(r).all():
        raise ValueError('Require finite planar orbital positions')
    return r[:,0,None]*r[None,:,1]-r[:,1,None]*r[None,:,0]


def peierls_hamiltonian(hamiltonian, positions, field, charge=-1.):
    """Source phase along b->a: exp[i q B (x_b y_a-y_b x_a)/2]."""
    return np.asarray(hamiltonian)*np.exp(-.5j*charge*field*_area(positions))


def magnetic_moment(hamiltonian, positions, charge=-1.):
    """-dH/dB at fixed positions and fixed straight paths, including every bond."""
    return .5j*charge*_area(positions)*np.asarray(hamiltonian)


def velocity(hamiltonian, position):
    h,x=np.asarray(hamiltonian),np.asarray(position)
    return 1j*(h@x-x@h)


def bond_current_moment(hamiltonian, x, y, charge=-1.):
    """Independent q/4 ({X,v_y}-{Y,v_x}), valid in any constant basis."""
    vx,vy=velocity(hamiltonian,x),velocity(hamiltonian,y)
    return charge/4*(x@vy+vy@x-y@vx-vx@y)
