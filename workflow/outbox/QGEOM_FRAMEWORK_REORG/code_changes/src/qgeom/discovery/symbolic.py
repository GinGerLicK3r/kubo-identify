"""Future symbolic interface; numerical coefficient recovery is not a proof."""
from typing import Protocol


class SymbolicDistiller(Protocol):
    def fit(self,coefficient_function,domain,config): ...


class UnimplementedSymbolicDistiller:
    def fit(self,coefficient_function,domain,config):
        raise NotImplementedError('No validated generic symbolic distillation backend is available')
