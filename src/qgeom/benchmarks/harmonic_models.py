"""Explicit complete two-component, one-dimensional Peierls lattice models.

Both internal components occupy the same lattice site. There is no additional
intra-cell dipole matrix; this coupling is part of the model definition.
"""
import numpy as np

PAULI = np.asarray([np.eye(2), [[0,1],[1,0]], [[0,-1j],[1j,0]], [[1,0],[0,-1]]], dtype=complex)


def hamiltonian_derivative(model, k, order=0):
    if isinstance(order,bool) or int(order) != order or order < 0:
        raise ValueError('Nonnegative integer derivative order required')
    k = np.asarray(k, dtype=float)
    if k.size != 1 or not np.isfinite(k).all():
        raise ValueError('This benchmark is one-dimensional')
    x = float(k.ravel()[0])
    d = np.asarray(model['constant'], dtype=float).copy() if order == 0 else np.zeros(4)
    for term in model['terms']:
        m = term['harmonic']
        angle = m*x+order*np.pi/2
        d += m**order*(np.asarray(term['cos'])*np.cos(angle)+np.asarray(term['sin'])*np.sin(angle))
    return np.einsum('a,aij->ij',d,PAULI)


def hamiltonian_jets(model, k, max_order=6):
    return np.asarray([hamiltonian_derivative(model,k,r) for r in range(max_order+1)])
