"""Source mapping used only after the immutable model-selection record exists."""
import numpy as np


def source_vector():
    b=np.zeros(12,dtype=np.float64);b[[0,3,7]]=[1.,-1.,-1.]
    return b
