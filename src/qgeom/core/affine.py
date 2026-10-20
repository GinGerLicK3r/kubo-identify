"""Positive affine jet transforms and homogeneous tensor rescaling."""
import numpy as np


def affine_jets(h0, first, second, *, center, base_center, scale):
    """H' = center I + scale (H-base_center I), with constant positive scale."""
    h0, first, second = map(np.asarray, (h0,first,second))
    if not np.isfinite([center,base_center,scale]).all() or scale<=0:
        raise ValueError('Finite centers and a positive constant scale required')
    if h0.ndim<2 or h0.shape[-1]!=h0.shape[-2] or first.ndim!=h0.ndim+1 or second.ndim!=h0.ndim+2:
        raise ValueError('Require matching matrix, gradient and Hessian jet axes')
    batch=h0.shape[:-2];n=h0.shape[-1];d=first.shape[-3]
    if first.shape!=batch+(d,n,n) or second.shape!=batch+(d,d,n,n):
        raise ValueError('Jet shape mismatch')
    if not all(np.isfinite(a).all() for a in (h0,first,second)):
        raise ValueError('Finite jets required')
    return dict(H0=center*np.eye(n)+scale*(h0-base_center*np.eye(n)),
                J=scale*first,Hessian=scale*second)


def rescale_homogeneous(tensors, scale, degrees, channel_axis=-4):
    """Rescale supplied tensor columns by their declared structural degrees."""
    tensors=np.asarray(tensors);degrees=np.asarray(degrees)
    axis=channel_axis % tensors.ndim
    if not np.isfinite(scale) or scale<=0 or degrees.ndim!=1 or tensors.shape[axis]!=len(degrees):
        raise ValueError('Positive scale and one degree per tensor channel required')
    if not np.isfinite(tensors).all() or not np.isfinite(degrees).all():
        raise ValueError('Finite tensors and degrees required')
    shape=[1]*tensors.ndim;shape[axis]=len(degrees)
    return tensors*np.power(scale,degrees).reshape(shape)
