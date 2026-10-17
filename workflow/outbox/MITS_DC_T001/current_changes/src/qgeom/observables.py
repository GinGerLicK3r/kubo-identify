"""Observable specification, separated from candidate construction."""
from dataclasses import dataclass
from .quadrature import EnergyQuadrature
from .kubo import symmetric_dc_integrand

@dataclass(frozen=True)
class DCSymmetricConductivity:
    alpha: str = 'x'
    beta: str = 'x'
    temperature: float = .15
    gamma: float = .18
    chemical_potential: float = -1.5
    label_backend: str = 'raw_matrix_kubo'
    quadrature: EnergyQuadrature | None = None

    def evaluate(self,hamiltonian,velocity):
        if (self.alpha,self.beta)!=('x','x') or self.label_backend!='raw_matrix_kubo':
            raise ValueError('This validated backend is scoped to symmetric xx')
        if self.quadrature is None:raise ValueError('Freeze a converged energy quadrature first')
        nodes,weights=self.quadrature.nodes_weights()
        return symmetric_dc_integrand(hamiltonian,velocity,nodes,weights,
            self.temperature,self.chemical_potential,self.gamma)
