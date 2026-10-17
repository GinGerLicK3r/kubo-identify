"""Reusable numerical helper; the model protocol has no band-count restriction."""
import numpy as np

def difference(a, h, axis):
    return (np.roll(a, -1, axis=axis)-np.roll(a, 1, axis=axis))/(2*h)
