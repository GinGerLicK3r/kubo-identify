"""Frozen periodic controls and analytic orbital-basis first/second derivatives."""
from dataclasses import dataclass
import re
import numpy as np
from qgeom.core.model import ModelMetadata

PAULI = np.array([[[1,0],[0,1]], [[0,1],[1,0]], [[0,-1j],[1j,0]], [[1,0],[0,-1]]], dtype=complex)


@dataclass
class PeriodicControl:
    model_id: str
    parameters: dict

    @property
    def metadata(self):
        return ModelMetadata(2, ((-np.pi,np.pi),(-np.pi,np.pi)),
                             dict(model_id=self.model_id, calibration=True, orbital_embedding='fixed coincident orbitals'), 2)

    def _terms(self, params):
        p = dict(self.parameters, **params)
        if self.model_id == 'UI':
            return [(0,p['d0'],(1,1),'cos'),(1,p['dx'],(1,0),'cos'),(2,p['dy'],(0,1),'cos'),
                    (3,p['m'],(0,0),'cos'),(3,p['zx'],(1,0),'cos'),(3,p['zy'],(0,1),'cos')]
        return [(0,p['a'],(1,0),'sin'),(0,p['b'],(0,1),'sin'),(0,p['c'],(1,1),'cos'),
                (1,p['tx'],(1,0),'sin'),(1,p['u'],(1,1),'sin'),
                (2,p['ty'],(0,1),'sin'),(2,p['v'],(1,-1),'sin'),
                (3,p['m'],(0,0),'cos'),(3,p['zx'],(1,0),'cos'),
                (3,p['zy'],(0,1),'cos'),(3,p['zm'],(1,1),'cos')]

    def _evaluate(self, k, params, axes=()):
        k = np.asarray(k, dtype=float)
        if k.shape[-1] != 2 or any(a not in (0,1) for a in axes):
            raise ValueError('The periodic controls are two dimensional')
        h = np.zeros(k.shape[:-1]+(2,2), dtype=complex)
        for component, amplitude, q, kind in self._terms(params):
            phase = k[...,0]*q[0]+k[...,1]*q[1]
            for axis in axes:
                amplitude *= q[axis]
            offset = len(axes)*np.pi/2
            f = np.sin(phase+offset) if kind == 'sin' else np.cos(phase+offset)
            h += (amplitude*f)[...,None,None]*PAULI[component]
        return h

    def hamiltonian(self, k, params):
        return self._evaluate(k, params)

    def derivative(self, k, axis, params):
        return self._evaluate(k, params, (axis,))

    def second_derivative(self, k, axis_b, axis_c, params):
        return self._evaluate(k, params, (axis_b,axis_c))


def controls(config):
    null = config['inversion_null_model']
    p = {}
    for name, argument in [('d0','kx\\+ky'), ('dx','kx'), ('dy','ky')]:
        match = re.fullmatch(r'([-+\d.]+)\*cos\('+argument+r'\)', null[name])
        if match is None:
            raise ValueError('Unexpected frozen inversion-control formula')
        p[name] = float(match.group(1))
    match = re.fullmatch(r'([-+\d.]+)\+([-+\d.]+)\*cos\(kx\)\+([-+\d.]+)\*cos\(ky\)', null['dz'])
    if match is None:
        raise ValueError('Unexpected frozen inversion-control mass formula')
    p.update(zip(('m','zx','zy'), map(float, match.groups())))
    return {row['id']: PeriodicControl(row['id'], row['params']) for row in config['calibration_models']} | {null['id']: PeriodicControl(null['id'], p)}


def momentum_grid(n):
    axis = np.linspace(-np.pi, np.pi, n, endpoint=False)
    return np.stack(np.meshgrid(axis, axis, indexing='ij'), axis=-1)
