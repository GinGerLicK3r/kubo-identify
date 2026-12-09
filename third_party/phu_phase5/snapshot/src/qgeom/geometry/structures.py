"""Named, coefficient-free structural channels supplied by the user."""
from dataclasses import dataclass
from typing import Callable, Protocol
import numpy as np


class Structure(Protocol):
    name: str
    tensor_signature: tuple
    derivative_order: int

    def evaluate(self, band_state, config) -> np.ndarray: ...


@dataclass(frozen=True)
class StructuralChannel:
    name: str
    tensor_signature: tuple
    derivative_order: int
    evaluator: Callable

    def evaluate(self, band_state, config):
        return self.evaluator(band_state,config)

    def definition(self):
        return dict(name=self.name,tensor_signature=list(self.tensor_signature),derivative_order=self.derivative_order)
