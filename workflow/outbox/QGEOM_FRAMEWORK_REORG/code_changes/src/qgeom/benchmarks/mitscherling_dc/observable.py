"""Explicit fixed DC conventions, constructed without geometric information."""
from qgeom.observables.dc_conductivity import DCSymmetricConductivity
from qgeom.core.quadrature import EnergyQuadrature


def observable(order=64):
    return DCSymmetricConductivity(temperature=.15,gamma=.18,chemical_potential=0.,quadrature=EnergyQuadrature(order))
