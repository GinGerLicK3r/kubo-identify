"""Periodic momentum grids for the two-band Q1 workflow."""
import numpy as np


def periodic_grid(n):
    """Return kx, ky with axis 0 = kx, axis 1 = ky; endpoint excluded."""
    points = -np.pi + 2 * np.pi * np.arange(n) / n
    return np.meshgrid(points, points, indexing="ij")
