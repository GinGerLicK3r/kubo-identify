"""The prescribed two open flakes, adapted to the generic finite lattice API."""
import numpy as np
from qgeom.core.embedded_lattice import open_rectangular_lattice
from qgeom.observables.harmonics import extract_harmonics


def calibration_model(config,size,scalar_sign=0):
    p=config['parent_lattice']['parameters']
    sx=np.array([[0,1],[1,0]],complex);sy=np.array([[0,-1j],[1j,0]]);sz=np.diag([1.,-1.])
    onsite=p['m']*sz+p['t0']*sx
    tx=(p['bx']*sz+p['ux']*sx+1j*p['lx']*sy)/2
    ty=(p['by']*sz+p['uy']*sx+1j*p['ly']*sy)/2
    if scalar_sign:
        if scalar_sign not in (-1,1):raise ValueError('Scalar hopping sign must be +/-1')
        scalar=config['scalar_hopping']
        tx=tx+scalar_sign*scalar['tx']*np.eye(2)/2
        ty=ty+scalar_sign*scalar['ty']*np.eye(2)/2
    return open_rectangular_lattice(size,config['parent_lattice']['positions'],onsite,[((1,0),tx),((0,1),ty)])


def drive(x,y,polarization,charge=-1.):
    dx,dy=-charge*x,-charge*y
    if polarization=='x_linear':v=dx/2
    elif polarization=='y_linear':v=dy/2
    elif polarization in ('circular_plus','circular_minus'):
        v=(dx+1j*(1 if polarization=='circular_plus' else -1)*dy)/2
    else:raise ValueError('Unknown polarization')
    parts=extract_harmonics(v,'exp(-iwt)')
    return v,dict(time_convention='exp(-iwt)',full_real_drive='2 Re[Vplus exp(-iwt)]',
        cosine=2*parts['cosine'],sine=2*parts['sine'])
