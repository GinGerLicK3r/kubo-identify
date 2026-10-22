"""Q1 adapter connecting analytic jets to independent labels and both learners.

This module constructs local probes of genuine periodic Hamiltonians. It does
not contain the Q1 coefficient identity. Spectral coordinates and geometry are
returned separately, so a caller can choose supplied energy factors or learn
coefficient functions from raw coordinates.
"""
import numpy as np

from . import q1_isospectral_model as model
from . import q1_kernel as kernel
from qgeom.geometry.projector_jets import projector_jets
from qgeom.geometry.hermitian_forms import hermitian_form

GEOMETRY_NAMES = ('gxy', 'gxx', 'dx_gxy', 'dy_gxx')
SPECTRAL_NAMES = ('Delta', 'Sx', 'Sy')


def probe_matrices(texture, coordinates, k=(0., 0.)):
    """H=(Sx sin kx + Sy sin ky)/2 I + Delta/2 n(k).sigma.

    Input Sx/Sy parameterize the energy-derivative sums at k=(0,0). At other
    momenta, return measured spectral coordinates rather than reusing them.
    """
    coordinates = np.asarray(coordinates, dtype=float)
    if coordinates.ndim != 2 or coordinates.shape[1] != 3 or not np.isfinite(coordinates).all():
        raise ValueError('Require finite (samples,3) raw coordinates')
    if np.any(coordinates[:,0] <= 0):
        raise ValueError('Positive isolated gap required')
    x = np.full(len(coordinates), float(k[0])); y = np.full_like(x, float(k[1]))
    delta, sx, sy = coordinates.T
    spectrum = dict(scale=delta/2, tilt=[sx/2, sy/2, np.zeros_like(delta)])
    base = model.matrices(x, y, texture, spectrum, [1., 0., 0., 0.])
    base['energies'], base['vectors'] = np.linalg.eigh(base['H'])
    return base


def q1_jet_geometry(base):
    """Four coefficient-free Q1 structures from the attributed jet backend."""
    jets = {():base['H'], (0,):base['Jx'], (1,):base['Jy'],
            (0,0):base['Hxx'], (0,1):base['Hxy']}
    pj = projector_jets(base['energies'], base['vectors'], jets, 0,
                        [(0,), (1,), (0,0), (0,1)])
    return np.stack((hermitian_form('g',pj,'xy'), hermitian_form('g',pj,'xx'),
                     hermitian_form('g',pj,'xy','x'), hermitian_form('g',pj,'xx','y')), axis=-1)


def evaluate_probe(texture, coordinates, k=(0.,0.), geometry=True):
    """Independent raw Kubo labels; no geometric target expression used."""
    base = probe_matrices(texture, coordinates, k)
    raw = kernel.direct_derivative(base)
    sums = kernel.spectral_sums(base)
    measured = np.stack((raw['gap'], sums['Sx'].real, sums['Sy'].real), axis=-1)
    result = dict(labels=raw['Y_K'], coordinates=measured,
                  min_gap=float(np.min(raw['gap'])),
                  occupied_max=float(np.max(base['energies'][:,0])),
                  empty_min=float(np.min(base['energies'][:,1])))
    if geometry:
        result['structures'] = q1_jet_geometry(base)
    return result


def prescribed_features(structures, coordinates):
    """Preserved 12-term Q1 library; inverse gap is supplied in this arm only."""
    g = np.asarray(structures); z = np.asarray(coordinates)
    delta, sx, sy = z.T
    blocks = (sx*g[:,0], sy*g[:,1], g[:,2], g[:,3])
    return np.stack([block*weight for block in blocks
                     for weight in (1/delta, np.ones_like(delta), delta)], axis=-1)


def prescribed_coefficients(beta, coordinates):
    """Convert fitted dictionary constants to the same four geometry channels."""
    delta, sx, sy = np.asarray(coordinates).T
    weights = np.stack((1/delta, np.ones_like(delta), delta), axis=-1)
    coefficients = weights @ np.asarray(beta).reshape(4,3).T
    coefficients[:,0] *= sx; coefficients[:,1] *= sy
    return coefficients


def finite_q_label(texture, coordinates, step):
    """Independent literal +/-q diagnostic, currents evaluated at midpoint."""
    base = probe_matrices(texture, coordinates)
    values = []
    for sign in (1., -1.):
        shifted = probe_matrices(texture, coordinates, (sign*step, 0.))
        midpoint = probe_matrices(texture, coordinates, (sign*step/2, 0.))
        f = kernel.contractions(base['vectors'], shifted['vectors'], midpoint['Jx'], midpoint['Jy'])
        denominator = (base['energies'][:,0]-shifted['energies'][:,1])**2
        values.append(dict(Gxy=f['Fxy']/denominator, Gyx=f['Fyx']/denominator))
    return kernel.kernel(*values)['KS']/(1j*step)
