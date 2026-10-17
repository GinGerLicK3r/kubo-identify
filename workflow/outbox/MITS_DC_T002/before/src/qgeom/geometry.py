"""Occupied projector shared by the Q1 numerical geometry path."""
import numpy as np


def occupied_projector(eigenvectors):
    lower = eigenvectors[..., :, 0]
    return lower[..., :, None] * lower.conj()[..., None, :]
