"""Periodic flat-spectrum two-band textures and independent geometric inputs.

H(k)=gap*n(k).sigma/2, n=(sin(theta)cos(phi),sin(theta)sin(phi),cos(theta)).
Angles have at most three Fourier harmonics and integer azimuthal winding.
The direct Hamiltonian/current callbacks use trigonometry and the first chain
rule; higher derivatives use Taylor-series arithmetic independently. This file
contains no optical-response formula, response fit, or coefficient oracle.

Momentum may be a real scalar or have shape (..., 1). Pointwise derivative
arrays have shape (order+1, 2, 2); batch axes follow the derivative axis.
"""
from math import factorial

import numpy as np

from qgeom.geometry.projector_jets import projector_jets


def _scalar(value, name):
    a = np.asarray(value)
    if a.shape != () or np.iscomplexobj(a):
        raise ValueError(f'{name} must be a real scalar')
    value = float(a)
    if not np.isfinite(value):
        raise ValueError(f'{name} must be finite')
    return value


def _parameters(model, k, gap):
    momentum = np.asarray(k)
    if np.iscomplexobj(momentum):
        raise ValueError('Momentum must be real')
    momentum = np.asarray(momentum, dtype=float)
    if momentum.ndim:
        if momentum.shape[-1] != 1 or any(size == 0 for size in momentum.shape):
            raise ValueError('Use a scalar momentum or shape (..., 1)')
        momentum = momentum[..., 0]
    if not np.isfinite(momentum).all():
        raise ValueError('Momentum must be finite')
    gap = _scalar(gap, 'gap')
    if gap <= 0:
        raise ValueError('gap must be positive')
    parameters = {name: _scalar(model.get(name, 0.), name)
                  for name in ('theta0', 'phi0', 'winding')}
    if parameters['winding'] != int(parameters['winding']):
        raise ValueError('Integer winding is required for periodic textures')
    for name in ('theta_cos', 'theta_sin', 'phi_cos', 'phi_sin'):
        values = np.asarray(model.get(name, []))
        if np.iscomplexobj(values) or values.ndim != 1 or len(values) > 3:
            raise ValueError(f'{name} must list at most three real Fourier coefficients')
        values = np.asarray(values, dtype=float)
        if not np.isfinite(values).all():
            raise ValueError(f'{name} must be finite')
        parameters[name] = values
    return parameters, momentum, gap


def _direct_angles(parameters, k):
    theta = np.zeros_like(k)+parameters['theta0']
    phi = parameters['phi0']+parameters['winding']*k
    dtheta = np.zeros_like(k)
    dphi = np.zeros_like(k)+parameters['winding']
    for j in range(1, 4):
        cosine, sine = np.cos(j*k), np.sin(j*k)
        for prefix in ('theta', 'phi'):
            c = parameters[prefix+'_cos']
            s = parameters[prefix+'_sin']
            c = c[j-1] if j <= len(c) else 0.
            s = s[j-1] if j <= len(s) else 0.
            if prefix == 'theta':
                theta = theta+c*cosine+s*sine
                dtheta = dtheta+j*(-c*sine+s*cosine)
            else:
                phi = phi+c*cosine+s*sine
                dphi = dphi+j*(-c*sine+s*cosine)
    return theta, phi, dtheta, dphi


def _pauli_matrix(x, y, z):
    x, y, z = np.broadcast_arrays(x, y, z)
    matrix = np.empty(x.shape+(2, 2), dtype=complex)
    matrix[..., 0, 0], matrix[..., 1, 1] = z, -z
    matrix[..., 0, 1], matrix[..., 1, 0] = x-1j*y, x+1j*y
    if not np.isfinite(matrix).all():
        raise ValueError('Nonfinite Bloch matrix')
    return matrix


def flat_hamiltonian(model, k, gap):
    """Direct trigonometric Hamiltonian, without Taylor jets."""
    parameters, k, gap = _parameters(model, k, gap)
    theta, phi, _, _ = _direct_angles(parameters, k)
    st = np.sin(theta)
    return (gap/2)*_pauli_matrix(st*np.cos(phi), st*np.sin(phi), np.cos(theta))


def flat_current(model, k, gap):
    """Direct J=-dH/dk by the first chain rule, without Taylor jets."""
    parameters, k, gap = _parameters(model, k, gap)
    theta, phi, dt, dp = _direct_angles(parameters, k)
    st, ct, sp, cp = np.sin(theta), np.cos(theta), np.sin(phi), np.cos(phi)
    return -(gap/2)*_pauli_matrix(dt*ct*cp-dp*st*sp,
                                  dt*ct*sp+dp*st*cp, -dt*st)


def _angle_series(parameters, k, prefix, order):
    coefficients = []
    for derivative in range(order+1):
        value = np.zeros_like(k)
        if derivative == 0:
            value = value+parameters[prefix+'0']
            if prefix == 'phi':
                value = value+parameters['winding']*k
        elif derivative == 1 and prefix == 'phi':
            value = value+parameters['winding']
        for harmonic in range(1, 4):
            c, s = parameters[prefix+'_cos'], parameters[prefix+'_sin']
            c = c[harmonic-1] if harmonic <= len(c) else 0.
            s = s[harmonic-1] if harmonic <= len(s) else 0.
            phase = harmonic*k+derivative*np.pi/2
            value = value+harmonic**derivative*(c*np.cos(phase)+s*np.sin(phase))
        coefficients.append(value/factorial(derivative))
    return np.stack(coefficients)


def _exponential_series(a):
    """If b=exp(a), b_n=sum_{j=1}^n j*a_j*b_(n-j)/n."""
    b = [np.exp(a[0])]
    for n in range(1, len(a)):
        b.append(sum(j*a[j]*b[n-j] for j in range(1, n+1))/n)
    return np.stack(b)


def _real_series(value, name):
    if not np.isfinite(value).all():
        raise ValueError(f'{name} is nonfinite')
    scale = max(1., float(np.max(np.abs(value.real))))
    if np.max(np.abs(value.imag)) > 1e-11*scale:
        raise ValueError(f'{name} lost reality in Taylor arithmetic')
    return value.real


def _sine_cosine_series(a):
    positive, negative = _exponential_series(1j*a), _exponential_series(-1j*a)
    return (_real_series((positive-negative)/(2j), 'sine series'),
            _real_series((positive+negative)/2, 'cosine series'))


def _multiply_series(a, b):
    return np.stack([sum(a[j]*b[n-j] for j in range(n+1)) for n in range(len(a))])


def flat_hamiltonian_jets(model, k, gap, max_order=6):
    """Actual derivatives d^rH/dk^r, r=0..max_order, not Taylor coefficients."""
    if (isinstance(max_order, (bool, np.bool_)) or
            not isinstance(max_order, (int, np.integer)) or not 0 <= max_order <= 6):
        raise ValueError('max_order must be an integer between zero and six')
    parameters, k, gap = _parameters(model, k, gap)
    theta = _angle_series(parameters, k, 'theta', max_order)
    phi = _angle_series(parameters, k, 'phi', max_order)
    st, ct = _sine_cosine_series(theta)
    sp, cp = _sine_cosine_series(phi)
    nx, ny = _multiply_series(st, cp), _multiply_series(st, sp)
    return np.stack([(gap/2)*factorial(r)*_pauli_matrix(nx[r], ny[r], ct[r])
                     for r in range(max_order+1)])


def projector_geometry_from_jets(jets):
    """Return pointwise real invariants from independent projector recursion.

    g=Tr(P1 P1)/2; Q=Tr(P2 P2)/2; R=Tr(P3 P3)/2;
    gprime=Tr(P1 P2); pseudoscalar=Im Tr(P1 P2 P3).
    P is the occupied lower-band projector. This helper requires a single
    momentum point; the caller owns any BZ integration or candidate dictionary.
    """
    jets = np.asarray(jets, dtype=complex)
    if jets.ndim != 3 or jets.shape[1:] != (2, 2) or len(jets) < 4:
        raise ValueError('Pointwise two-band Hamiltonian derivatives through order three are required')
    if not np.isfinite(jets).all() or not np.allclose(jets, jets.conj().swapaxes(-1, -2), atol=1e-12, rtol=1e-12):
        raise ValueError('Hamiltonian derivatives must be finite and Hermitian')
    energies, vectors = np.linalg.eigh(jets[0])
    mapping = {(0,)*r: jets[r] for r in range(4)}
    pj = projector_jets(energies, vectors, mapping, 0, [(0,), (0, 0), (0, 0, 0)])
    p1, p2, p3 = (pj[(0,)*r] for r in (1, 2, 3))
    raw = dict(g=.5*np.trace(p1@p1), Q=.5*np.trace(p2@p2), R=.5*np.trace(p3@p3),
               gprime=np.trace(p1@p2))
    result = {}
    for name, value in raw.items():
        if not np.isfinite(value) or abs(value.imag) > 1e-11*max(1., abs(value.real)):
            raise ValueError(f'{name} is nonfinite or not real')
        result[name] = float(value.real)
        if name in ('g', 'Q', 'R') and result[name] < 0:
            raise ValueError(f'{name} must be nonnegative')
    triple = np.trace(p1@p2@p3)
    if not np.isfinite(triple) or abs(triple.real) > 1e-11*max(1., abs(triple.imag)):
        raise ValueError('Projector pseudoscalar trace is nonfinite or not purely imaginary')
    result['pseudoscalar'] = float(triple.imag)
    return result
