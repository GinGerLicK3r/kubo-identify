# Ported with attribution from Phu's feature/phu-phase2 contribution.
# Source: GinGerLicK3r/kubo-identify, commit 82601666d111b70e87805df7a5553cbe5b177708.
# Original file: src/qgeom/geometry/projector_jets.py
# Original SHA-256: 043588028f7686590451a8b921f16abac0cbd5a45ef9b0b5c690dbaf7eda8cd2
# Port scope: attribution only; the submitted mathematical implementation is unchanged.
"""Exact projector and energy jets from analytic Hamiltonian derivatives.

For an isolated band n, X_I = d^I P_n follows recursively from differentiating
P^2 = P and [H, P] = 0 with the Leibniz rule over the derivative positions of I:

    S_I = sum_{A+B=I; A,B nonempty} X_A X_B,   R_I = sum_{A+B=I; A nonempty} [H_A, X_B]
    P X_I P = -P S_I P,   Q X_I Q = Q S_I Q,   (X_I)_ab = -(R_I)_ab/(E_a-E_b) across P|Q

All products are formed in the eigenbasis at the same k, so no grid differences
or step sizes enter. Multi-indices are sorted axis tuples, e.g. (0, 0, 1) means
d_x d_x d_y, and () is the undifferentiated quantity. The first-order case equals
spectral_projector_derivative. Design: docs/design/phu_geometry_derivatives.md.
"""
import inspect
import itertools
import numpy as np
from qgeom.core.bands import diagonalize_state

JET_GEOMETRY_VERSION = 'projector_jets_v1'


def multi_indices(dimension, max_order, min_order=1):
    """Sorted multi-indices of total order min_order..max_order."""
    return [index for order in range(min_order, max_order+1)
            for index in itertools.combinations_with_replacement(range(dimension), order)]


def closure(indices):
    """Every nonempty sub-multi-index needed to build the requested derivatives."""
    needed = set()
    for index in indices:
        index = tuple(sorted(index))
        for order in range(1, len(index)+1):
            needed.update(itertools.combinations(index, order))
    return sorted(needed, key=lambda a: (len(a), a))


def _splits(index):
    """All (A, B) with A nonempty, splitting the positions of a sorted multi-index."""
    n = len(index)
    for mask in range(1, 2**n):
        yield (tuple(index[i] for i in range(n) if mask >> i & 1),
               tuple(index[i] for i in range(n) if not mask >> i & 1))


def model_jets(model, k, params, indices):
    """Return {(): H, A: d^A H} for the closure of the requested multi-indices.

    Uses model.hamiltonian_jet(k, axes, params) when the model provides it.
    Otherwise orders 0-2 come from the existing protocol: hamiltonian,
    derivative and second_derivative, in either the (k, axes, params) or the
    (k, axis_b, axis_c, params) signature. Higher orders then raise.
    """
    if hasattr(model, 'hamiltonian_jet'):
        get = lambda axes: model.hamiltonian_jet(k, axes, params)
    else:
        def get(axes):
            if len(axes) == 0:
                return model.hamiltonian(k, params)
            if len(axes) == 1:
                return model.derivative(k, axes[0], params)
            if len(axes) == 2 and hasattr(model, 'second_derivative'):
                if len(inspect.signature(model.second_derivative).parameters) == 3:
                    return model.second_derivative(k, tuple(axes), params)
                return model.second_derivative(k, axes[0], axes[1], params)
            raise ValueError(f'Model supplies no analytic derivative {axes}; provide hamiltonian_jet')
    return {axes: np.asarray(get(axes)) for axes in [()]+closure(indices)}


def _eigenbasis_jets(energies, vectors, jets, band_index, indices, gap_tol):
    energies, vectors = np.asarray(energies), np.asarray(vectors)
    if vectors.ndim < 2 or vectors.shape[-2] != vectors.shape[-1]:
        raise ValueError('Eigenvector array must end in a square matrix')
    nb = vectors.shape[-1]
    if energies.shape != vectors.shape[:-1] or np.iscomplexobj(energies):
        raise ValueError('Real energies must match eigenvector batch and band axes')
    if not isinstance(band_index, (int, np.integer)) or not 0 <= band_index < nb:
        raise ValueError('Invalid band index')
    if not np.isfinite(gap_tol) or gap_tol <= 0:
        raise ValueError('gap_tol must be positive and finite')
    if not (np.isfinite(energies).all() and np.isfinite(vectors).all()):
        raise ValueError('Nonfinite spectral inputs')
    inside = np.arange(nb) == band_index
    if np.any(np.abs(energies[..., band_index, None]-energies[..., ~inside]) <= gap_tol):
        raise ValueError('Degenerate or insufficiently isolated band: spectral derivative undefined')
    adjoint = np.swapaxes(vectors.conj(), -1, -2)
    across = inside[:, None] != inside[None, :]
    occupied = inside[:, None] & inside[None, :]
    empty = ~inside[:, None] & ~inside[None, :]
    gaps = np.where(across, energies[..., :, None]-energies[..., None, :], 1.)
    rotated = {}

    def h(axes):
        if axes not in rotated:
            if axes not in jets:
                raise KeyError(f'Missing Hamiltonian derivative {axes}')
            matrix = np.broadcast_to(np.asarray(jets[axes]), vectors.shape)
            if not np.isfinite(matrix).all():
                raise ValueError('Nonfinite Hamiltonian derivative')
            if not np.allclose(matrix, np.swapaxes(matrix.conj(), -1, -2), rtol=1e-12, atol=1e-12):
                raise ValueError('Hamiltonian derivative must be Hermitian')
            rotated[axes] = adjoint@matrix@vectors
        return rotated[axes]

    x = {(): np.zeros(vectors.shape, dtype=complex)}
    x[()][..., band_index, band_index] = 1

    def jet(index):
        if index not in x:
            zero = np.zeros_like(x[()])
            s = sum((jet(a)@jet(b) for a, b in _splits(index) if b), zero)
            r = sum((h(a)@jet(b)-jet(b)@h(a) for a, b in _splits(index)), zero)
            x[index] = np.where(across, -r/gaps, 0)+np.where(occupied, -s, 0)+np.where(empty, s, 0)
        return x[index]

    for index in indices:
        jet(tuple(sorted(index)))
    return x, h, adjoint


def projector_jets(energies, vectors, jets, band_index, indices, gap_tol=1e-10):
    """Return {(): P_n, I: d^I P_n} in the original basis, for I and its sub-indices.

    jets maps sorted multi-indices (including ()) to Hermitian d^A H with the
    batch shape of vectors; only the closure of `indices` is required.
    """
    x, _, adjoint = _eigenbasis_jets(energies, vectors, jets, band_index, indices, gap_tol)
    return {index: vectors@value@adjoint for index, value in x.items()}


def energy_jets(energies, vectors, jets, band_index, indices, gap_tol=1e-10):
    """Return {(): eps_n, I: d^I eps_n} using d^I Tr[H P_n] = sum_{A+B=I} Tr[H_A X_B]."""
    x, h, _ = _eigenbasis_jets(energies, vectors, jets, band_index, indices, gap_tol)
    energies = np.asarray(energies)
    out = {(): energies[..., band_index]}
    for index in indices:
        index = tuple(sorted(index))
        value = np.einsum('...a,...aa->...', energies, x[index])
        value = value+sum(np.trace(h(a)@x[b], axis1=-2, axis2=-1) for a, b in _splits(index))
        out[index] = value.real
    return out


def jet_band_state(model, state, config):
    """Diagonalize through core.bands and attach exact projector/energy jets.

    config: 'bands' (band indices), and either 'projector_indices' or
    'projector_order'; optional 'gap_tol'. Results are stored in
    context['projector_jets'][band] and context['energy_jets'][band].
    """
    bands = diagonalize_state(model, state, config)
    indices = config.get('projector_indices') or multi_indices(model.metadata.dimensionality, config['projector_order'])
    jets = model_jets(model, state.k, state.params, indices)
    gap_tol = config.get('gap_tol', 1e-10)
    bands.context['projector_jets'] = {b: projector_jets(bands.energies, bands.vectors, jets, b, indices, gap_tol)
                                       for b in config['bands']}
    bands.context['energy_jets'] = {b: energy_jets(bands.energies, bands.vectors, jets, b, indices, gap_tol)
                                    for b in config['bands']}
    return bands
