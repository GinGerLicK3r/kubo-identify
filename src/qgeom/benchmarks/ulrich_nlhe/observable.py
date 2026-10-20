"""Source-specific configuration of the shared RawObservable implementation."""
from qgeom.observables.nonlinear_dc import NonlinearDCGreenFunction


def configured_observable(config, chemical_potential, *, gamma=None, temperature=0., quadrature=None):
    spec = config['observable']
    return NonlinearDCGreenFunction(output_axis=spec['a'], input_axes=(spec['b'],spec['c']),
        chemical_potential=chemical_potential, gamma=spec['gamma'] if gamma is None else gamma,
        temperature=temperature, quadrature=quadrature,
        spectral_normalization=spec['spectral_normalization'], contact_vertex=spec['contact_vertex_required'])
