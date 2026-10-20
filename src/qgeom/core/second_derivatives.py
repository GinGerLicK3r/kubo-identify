"""Optional analytic Hessian capability; existing derivative helpers are unchanged."""
from typing import Protocol
import numpy as np


class SecondDerivativeModel(Protocol):
    def second_derivative(self, k, axis_b, axis_c, params) -> np.ndarray: ...
