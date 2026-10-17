"""Independent raw-label protocol. Geometry and learners must not enter here."""
from typing import Protocol, Mapping
import numpy as np


class RawObservable(Protocol):
    def evaluate_pointwise(self, model, state, config) -> np.ndarray: ...

    def tensor_metadata(self) -> Mapping: ...
