"""Bounded manual registry; no implicit combinatorial candidate generation."""
import numpy as np


class StructureGrammar:
    def __init__(self, primitives, max_derivative_order, symmetry_constraints=()):
        self.primitives=tuple(primitives)
        self.max_derivative_order=max_derivative_order
        self.symmetry_constraints=tuple(symmetry_constraints)
        names=[p.name for p in self.primitives]
        if not names or len(names)!=len(set(names)):
            raise ValueError('Require unique nonempty structure names')
        for p in self.primitives:
            if not 0<=p.derivative_order<=max_derivative_order:
                raise ValueError('Structure exceeds derivative-order cap')
            if self.symmetry_constraints and tuple(p.tensor_signature) not in self.symmetry_constraints:
                raise ValueError('Structure violates allowed tensor signatures')

    @property
    def names(self): return [p.name for p in self.primitives]

    def evaluate(self,band_state,config):
        columns=[np.asarray(p.evaluate(band_state,config)) for p in self.primitives]
        if any(np.iscomplexobj(c) and np.max(np.abs(c.imag))>1e-10 for c in columns):
            raise ValueError('This tomography API requires real structural channels')
        result=np.stack([c.real for c in columns],axis=-1)
        if not np.isfinite(result).all(): raise ValueError('Nonfinite structure')
        return result
