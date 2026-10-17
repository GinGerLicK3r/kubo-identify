"""Shared deterministic quadrature, independent of labels and features."""
from dataclasses import dataclass
import numpy as np

@dataclass(frozen=True)
class EnergyQuadrature:
    order: int
    lower: float = -4.
    upper: float = 4.

    def nodes_weights(self):
        if self.order < 2 or self.lower >= self.upper:raise ValueError('Invalid quadrature')
        x,w=np.polynomial.legendre.leggauss(self.order)
        return (self.upper+self.lower)/2+(self.upper-self.lower)/2*x, (self.upper-self.lower)/2*w
