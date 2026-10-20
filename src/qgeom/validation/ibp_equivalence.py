"""Periodic finite differences and tensor-valued divergences, without physics."""
import numpy as np


def periodic_difference(values, axis, spacing):
    a=np.asarray(values)
    if a.dtype.kind not in 'fiu' or not np.isfinite(a).all() or not np.isfinite(spacing) or spacing<=0:
        raise ValueError('Finite real values and positive spacing required')
    if not isinstance(axis,int) or not 0<=axis<a.ndim or a.shape[axis]<3:
        raise ValueError('Valid periodic axis with at least three points required')
    return (np.roll(a,-1,axis=axis)-np.roll(a,1,axis=axis))/(2*spacing)


def periodic_divergence(vector_field, spacings):
    """Input has leading grid axes then a vector axis, then optional tensor axes."""
    a=np.asarray(vector_field);d=len(spacings)
    if a.ndim<d+1 or a.shape[d]!=d:raise ValueError('Vector dimension must follow grid axes')
    return sum(periodic_difference(np.take(a,i,axis=d),i,float(spacings[i])) for i in range(d))
