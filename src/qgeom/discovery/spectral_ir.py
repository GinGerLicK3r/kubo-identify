"""Small serializable ordered operator IR; no geometry or coefficient targets.

This is a declarative adapter, not a Python parser. Derivatives of simple
resolvents are supported; general derivative and thermal graphs are rejected.
"""
from dataclasses import dataclass
import math
import numpy as np


class UnsupportedTargetFamily(ValueError):
    status = 'UNSUPPORTED_TARGET_FAMILY'


@dataclass(frozen=True)
class SpectralGraph:
    declaration: dict

    @property
    def variables(self):
        return tuple(self.declaration['variables'])

    def resolve(self, node):
        seen = set()
        while isinstance(node, str):
            if node in seen:
                raise ValueError('Cyclic definition')
            seen.add(node)
            node = self.declaration['definitions'][node]
        if not isinstance(node, dict) or 'node' not in node:
            raise TypeError('Expected a typed node')
        return node

    def evaluate(self, matrices):
        """Evaluate bounded synthetic matrix fixtures; never diagonalize H."""
        settings = self.declaration['settings']
        def visit(node, energy):
            n = self.resolve(node)
            kind = n['node']
            if kind in ('ThermalIntegral', 'OccupationFactor'):
                raise UnsupportedTargetFamily(kind)
            if kind == 'EvaluateAtEnergy':
                if settings.get('temperature', 0) != 0 or n.get('reason') != 'T=0 minus Fermi derivative delta':
                    raise UnsupportedTargetFamily('Only explicit zero-temperature delta reduction')
                return visit(n['arg'], n['energy'])
            if kind == 'Resolvent':
                sign = {'retarded': 1, 'advanced': -1}[n['branch']]
                h = matrices['H']
                shift = n.get('energy_shift', 0.)
                return np.linalg.inv((energy+shift+settings.get('chemical_potential',0)+sign*1j*settings['gamma'])*np.eye(h.shape[-1])-h)
            if kind == 'Vertex':
                return matrices[tuple(n['axes'])]
            if kind == 'ScalarConstant':
                return n['value']
            if kind in ('SpectralVariable', 'FixedParameter'):
                return matrices[n['name']] if kind == 'SpectralVariable' else settings[n['name']]
            if kind == 'EnergyDerivative':
                arg = self.resolve(n['arg'])
                if arg['node'] != 'Resolvent':
                    raise UnsupportedTargetFamily('Composite energy derivative')
                order = n['order']
                if not isinstance(order,int) or order < 0:
                    raise ValueError('Nonnegative derivative order required')
                return (-1)**order*math.factorial(order)*np.linalg.matrix_power(visit(arg, energy), order+1)
            if kind in ('HermitianAdjoint', 'Conjugate'):
                value = visit(n['arg'], energy)
                return value.conj().T if kind == 'HermitianAdjoint' else np.conjugate(value)
            if kind == 'RealPart':
                return np.real(visit(n['arg'], energy))
            if kind == 'Trace':
                return np.trace(visit(n['arg'], energy))
            if kind == 'ScalarTimes':
                scalar = n['scalar']
                if scalar == '-1/(2*i*pi)':
                    scalar = -1/(2j*np.pi)
                if not isinstance(scalar, (int,float,complex)):
                    raise UnsupportedTargetFamily('Unknown scalar declaration')
                return scalar*visit(n['arg'], energy)
            if kind in ('Sum','MatrixSum','Subtract'):
                terms = [visit(x, energy) for x in n['args']]
                return sum(terms) if kind != 'Subtract' else terms[0]-terms[1]
            if kind in ('OrderedProduct', 'MatrixProduct'):
                args = [visit(x, energy) for x in n['args']]
                value = args[0]
                for arg in args[1:]:
                    value = value @ arg
                return value
            raise UnsupportedTargetFamily(kind)
        return visit(self.declaration['kernel'], settings.get('evaluation_energy',0))

    def ordered_words(self):
        """Distribute sums for pole counting, retaining all vertex ordering.

        Scalars are opaque non-pole numerators. Slots separated by vertices may
        use independent band indices. Adjacent propagators share an index.
        """
        settings = self.declaration['settings']
        def visit(node, path, energy):
            n = self.resolve(node); kind = n['node']
            if kind in ('ThermalIntegral','OccupationFactor'):
                raise UnsupportedTargetFamily(kind)
            if kind == 'EvaluateAtEnergy':
                if settings.get('temperature',0) != 0 or n.get('reason') != 'T=0 minus Fermi derivative delta':
                    raise UnsupportedTargetFamily('Unproved energy reduction')
                return visit(n['arg'],path+'/evaluate',n['energy'])
            if kind == 'Resolvent':
                return [[dict(kind='pole', branch=n['branch'], shift=energy+n.get('energy_shift',0.)+settings.get('chemical_potential',0.), source=path)]]
            if kind == 'Vertex':
                return [[dict(kind='vertex', axes=n['axes'], affine_degree=n['affine_degree'], source=path)]]
            if kind in ('ScalarConstant','SpectralVariable','FixedParameter'):
                return [[]]
            if kind == 'EnergyDerivative':
                arg = self.resolve(n['arg'])
                if arg['node'] != 'Resolvent' or not isinstance(n['order'],int) or n['order'] < 0:
                    raise UnsupportedTargetFamily('Composite or invalid energy derivative')
                slot = visit(arg,path+'/derivative',energy)[0]
                return [slot*(n['order']+1)]
            if kind in ('ScalarTimes','Trace'):
                return visit(n['arg'],path+'/'+kind,energy)
            if kind in ('Sum','MatrixSum','Subtract'):
                return [w for i,arg in enumerate(n['args']) for w in visit(arg,path+f'/{kind}{i}',energy)]
            if kind in ('OrderedProduct','MatrixProduct'):
                words = [[]]
                for i,arg in enumerate(n['args']):
                    words = [a+b for a in words for b in visit(arg,path+f'/slot{i}',energy)]
                return words
            if kind in ('HermitianAdjoint','Conjugate','RealPart'):
                words = visit(n['arg'],path+'/'+kind,energy)
                conjugates = [[dict(slot,branch={'retarded':'advanced','advanced':'retarded'}[slot['branch']])
                               if slot['kind']=='pole' else dict(slot)
                               for slot in (reversed(word) if kind in ('HermitianAdjoint','RealPart') else word)] for word in words]
                return words+conjugates if kind=='RealPart' else conjugates
            raise UnsupportedTargetFamily(kind)
        return visit(self.declaration['kernel'],'kernel',settings.get('evaluation_energy',0))
