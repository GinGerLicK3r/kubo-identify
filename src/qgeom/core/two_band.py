"""Reusable numerical helper; the model protocol has no band-count restriction."""
import numpy as np

def matrix(scalar,dx,dy,dz):
    h=np.empty(scalar.shape+(2,2),dtype=np.complex128)
    h[...,0,0],h[...,1,1]=scalar+dz,scalar-dz
    h[...,0,1],h[...,1,0]=dx-1j*dy,dx+1j*dy
    return h
