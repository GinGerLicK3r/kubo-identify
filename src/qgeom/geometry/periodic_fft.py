"""Spectral derivatives on uniform periodic momentum grids (independent check path).

Samples must cover one full period 2*pi along every differentiated axis,
k[j] = k0 + 2*pi*j/N. The error falls exponentially with N for smooth periodic
functions such as gauge-invariant projectors, but roundoff grows like (N/2)**p
for a p-th derivative. Prefer projector_jets when analytic jets exist.
"""
import numpy as np


def periodic_derivative(values, orders, axes=(0, 1)):
    """Return d^orders values along the given grid axes (period 2*pi)."""
    values = np.asarray(values)
    if len(orders) != len(axes) or any(int(o) != o or o < 0 for o in orders):
        raise ValueError('One nonnegative integer order per grid axis required')
    if not np.isfinite(values).all():
        raise ValueError('Nonfinite periodic samples')
    spectrum = np.fft.fftn(values, axes=axes)
    for axis, order in zip(axes, orders):
        if order == 0:
            continue
        n = values.shape[axis]
        wave = np.fft.fftfreq(n, d=1./n)
        if order % 2 and n % 2 == 0:
            wave[n//2] = 0.  # the Nyquist mode has no odd-derivative partner
        shape = [1]*values.ndim
        shape[axis] = n
        spectrum = spectrum*((1j*wave)**order).reshape(shape)
    result = np.fft.ifftn(spectrum, axes=axes)
    return result if np.iscomplexobj(values) else result.real


def periodic_projector_jets(projector, indices, axes=(0, 1)):
    """Return {(): P, I: d^I P} from P sampled on the full periodic grid.

    Multi-index entries number the momentum axes; axes maps them to grid axes.
    """
    out = {(): np.asarray(projector)}
    for index in indices:
        index = tuple(sorted(index))
        out[index] = periodic_derivative(projector, tuple(index.count(a) for a in range(len(axes))), axes)
    return out
