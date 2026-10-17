"""Observable specification, separated from candidate construction."""
from dataclasses import dataclass
from qgeom.core.quadrature import EnergyQuadrature
from qgeom.observables.kubo import symmetric_dc_integrand

@dataclass(frozen=True)
class DCSymmetricConductivity:
    alpha: str = 'x'
    beta: str = 'x'
    temperature: float = .15
    gamma: float = .18
    chemical_potential: float = -1.5
    label_backend: str = 'raw_matrix_kubo'
    quadrature: EnergyQuadrature | None = None

    def evaluate_pointwise(self,model,state,config):
        return self.evaluate(model.hamiltonian(state.k,state.params),
                             model.derivative(state.k,0,state.params))[0]

    def tensor_metadata(self):
        return dict(kernel='pi integral (-df/de) Tr[A vx A vx]',component=[self.alpha,self.beta],
                    momentum_limit='q=0',frequency_limit='dc',symmetrization='symmetric xx',
                    occupation='Fermi-Dirac',temperature=self.temperature,gamma=self.gamma,
                    chemical_potential=self.chemical_potential,units='e=hbar=1',
                    target_extraction='pointwise energy integral',label_backend=self.label_backend,
                    quadrature=None if self.quadrature is None else vars(self.quadrature))

    def evaluate(self,hamiltonian,velocity):
        if (self.alpha,self.beta)!=('x','x') or self.label_backend!='raw_matrix_kubo':
            raise ValueError('This validated backend is scoped to symmetric xx')
        if self.quadrature is None:raise ValueError('Freeze a converged energy quadrature first')
        nodes,weights=self.quadrature.nodes_weights()
        return symmetric_dc_integrand(hamiltonian,velocity,nodes,weights,
            self.temperature,self.chemical_potential,self.gamma)
