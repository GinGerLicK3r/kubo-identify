"""Source-defined quadratic DC orbital-matrix trace, with no geometry inputs."""
from dataclasses import dataclass
import numpy as np
from qgeom.core.quadrature import EnergyQuadrature


def axis_index(axis):
    if axis in ('x', 'y', 'z'):
        return ('x', 'y', 'z').index(axis)
    if isinstance(axis, (int, np.integer)) and not isinstance(axis, bool) and axis >= 0:
        return int(axis)
    raise ValueError('Axis must be x, y, z or a nonnegative integer')


def _matrices(*arrays):
    matrices = [np.asarray(a, dtype=np.complex128) for a in arrays]
    h = matrices[0]
    if h.ndim < 2 or h.shape[-1] != h.shape[-2] or h.shape[-1] < 1:
        raise ValueError('Expected square matrix arrays')
    for a in matrices:
        if a.shape != h.shape or not np.isfinite(a).all():
            raise ValueError('All matrix vertices must have identical finite shapes')
        if not np.allclose(a, a.swapaxes(-1, -2).conj(), rtol=0, atol=1e-11):
            raise ValueError('Hamiltonian and derivative vertices must be Hermitian')
    return matrices


def retarded_green(hamiltonian, energy, chemical_potential, gamma):
    """Full orbital inverse at one scalar energy; arbitrary square band count."""
    if not np.isfinite([energy, chemical_potential, gamma]).all() or gamma <= 0:
        raise ValueError('Finite energies and strictly positive gamma required')
    h = np.asarray(hamiltonian, dtype=np.complex128)
    return np.linalg.inv((energy + chemical_potential + 1j*gamma)*np.eye(h.shape[-1]) - h)


def spectral_density(gr):
    """Unit-integral spectral matrix; Im is the matrix anti-Hermitian part."""
    ga = np.swapaxes(gr.conj(), -1, -2)
    return -(gr-ga)/(2j*np.pi)


def quadratic_dc_at_energy(hamiltonian, ha, hb, hc, hbc, *, energy, chemical_potential, gamma):
    """Re tr[A Ha (-GR^2) (Hb GR Hc + Hc GR Hb + Hbc)].

    hbc is the symmetric analytic Hessian contact vertex. Exchange is included
    for equal as well as distinct inputs; no coefficient/factorial is absorbed.
    """
    h, ha, hb, hc, hbc = _matrices(hamiltonian, ha, hb, hc, hbc)
    gr = retarded_green(h, energy, chemical_potential, gamma)
    bracket = hb @ gr @ hc + hc @ gr @ hb + hbc
    ordered = spectral_density(gr) @ ha @ (-gr @ gr) @ bracket
    return np.trace(ordered, axis1=-2, axis2=-1).real


def minus_fermi_derivative(energy, temperature):
    if not np.isfinite(temperature) or temperature <= 0:
        raise ValueError('Positive finite temperature required for energy quadrature')
    z = np.exp(-np.abs(np.asarray(energy, dtype=float))/temperature)
    return z/(temperature*(1+z)**2)


@dataclass(frozen=True)
class NonlinearDCGreenFunction:
    output_axis: str = 'y'
    input_axes: tuple = ('x', 'x')
    temperature: float = 0.
    gamma: float = .18
    chemical_potential: float = -2.90
    spectral_normalization: str = 'unit_integral'
    contact_vertex: bool = True
    backend: str = 'raw_orbital_matrix'
    quadrature: EnergyQuadrature | None = None

    def __post_init__(self):
        axis_index(self.output_axis)
        if len(self.input_axes) != 2:
            raise ValueError('Exactly two input axes required')
        for axis in self.input_axes:
            axis_index(axis)
        if not np.isfinite([self.temperature, self.gamma, self.chemical_potential]).all() or self.temperature < 0 or self.gamma <= 0:
            raise ValueError('Require T>=0, gamma>0 and finite chemical potential')
        if self.spectral_normalization != 'unit_integral' or not self.contact_vertex or self.backend != 'raw_orbital_matrix':
            raise ValueError('Validated observable requires unit_integral normalization, contact vertex and raw orbital backend')
        if self.temperature > 0 and self.quadrature is None:
            raise ValueError('Freeze an explicit energy quadrature for positive temperature')

    def evaluate_pointwise(self, model, state, config):
        if not callable(getattr(model, 'second_derivative', None)):
            raise TypeError('An explicit analytic second_derivative capability is required')
        a = axis_index(self.output_axis)
        b, c = map(axis_index, self.input_axes)
        h = model.hamiltonian(state.k, state.params)
        ha = model.derivative(state.k, a, state.params)
        hb = model.derivative(state.k, b, state.params)
        hc = model.derivative(state.k, c, state.params)
        hbc = model.second_derivative(state.k, b, c, state.params)
        hcb = model.second_derivative(state.k, c, b, state.params)
        if not np.allclose(hbc, hcb, rtol=0, atol=1e-11):
            raise ValueError('Mixed analytic derivatives must commute')
        return self.evaluate(h, ha, hb, hc, .5*(hbc+hcb))

    def evaluate(self, h, ha, hb, hc, hbc):
        vertices = _matrices(h, ha, hb, hc, hbc)
        kwargs = dict(chemical_potential=self.chemical_potential, gamma=self.gamma)
        if self.temperature == 0:
            return quadratic_dc_at_energy(*vertices, energy=0., **kwargs)
        nodes, weights = self.quadrature.nodes_weights()
        if not np.isfinite(nodes).all() or not np.isfinite(weights).all():
            raise ValueError('Finite energy quadrature required')
        result = np.zeros(vertices[0].shape[:-2], dtype=float)
        for energy, weight in zip(nodes, weights*minus_fermi_derivative(nodes, self.temperature)):
            result += weight*quadratic_dc_at_energy(*vertices, energy=float(energy), **kwargs)
        return result

    def tensor_metadata(self):
        return dict(construction='noninteracting_constant_broadening_quadratic_dc',
                    source_equation='Ulrich et al. DOI 10.1103/4z8z-4kch Eq.(2)/S1; spectral S8',
                    component=[self.output_axis, *self.input_axes], external_q=0, electric_field_order=2,
                    operator_order='ReTr[A Ha (-GR GR) (Hb GR Hc + Hc GR Hb + Hbc)]',
                    spectral_normalization=self.spectral_normalization, normalization_status='provisional_S8_unit_integral',
                    printed_main_definition_factor='pi^2 times unit_integral; not silently matched',
                    input_symmetry='b<->c exchange included, also for equal inputs', contact_vertex=True,
                    units='e=hbar=kB=1', charge='electron -e, e>0',
                    temperature=self.temperature, chemical_potential=self.chemical_potential, gamma=self.gamma,
                    integration_mode='delta_energy_at_zero' if self.temperature == 0 else 'finite_interval_Gauss_Legendre',
                    quadrature=None if self.quadrature is None else vars(self.quadrature),
                    approximation='source DC constant scalar imaginary self energy; no vertex corrections',
                    pointwise_convention='ordered source trace before BZ integration; no integration by parts',
                    backend=self.backend)
