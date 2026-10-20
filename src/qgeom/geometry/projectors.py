"""Projector geometry, independent of response labels and candidate libraries.

Spectral routines accept a general finite-dimensional Hermitian eigensystem,
with eigenvectors in columns, arbitrary batch axes, and an isolated band.
They need explicitly supplied Hamiltonian derivatives, not k-grid differences.
"""
import numpy as np

SPECTRAL_GEOMETRY_VERSION = 'spectral_projector_v1'


def occupied_projector(eigenvectors):
    lower = eigenvectors[..., :, 0]
    return lower[..., :, None] * lower.conj()[..., None, :]


def _spectral_inputs(energies, vectors, dH, band_index, gap_tol):
    energies, vectors, dH = map(np.asarray, (energies, vectors, dH))
    if vectors.ndim < 2 or vectors.shape[-2] != vectors.shape[-1]:
        raise ValueError('Eigenvector array must end in a square matrix')
    n = vectors.shape[-1]
    if energies.shape != vectors.shape[:-1] or np.iscomplexobj(energies):
        raise ValueError('Real energies must match eigenvector batch and band axes')
    if not isinstance(band_index, (int, np.integer)) or not 0 <= band_index < n:
        raise ValueError('Invalid band index')
    if not np.isfinite(gap_tol) or gap_tol <= 0:
        raise ValueError('gap_tol must be positive and finite')
    if dH.ndim < 2 or dH.shape[-2:] != (n, n):
        raise ValueError('Hamiltonian derivative must end in the same square matrix')
    dH = np.broadcast_to(dH, vectors.shape)
    if not all(np.isfinite(a).all() for a in (energies, vectors, dH)):
        raise ValueError('Nonfinite spectral inputs')
    if not np.allclose(dH, np.swapaxes(dH.conj(), -1, -2), rtol=1e-12, atol=1e-12):
        raise ValueError('Hamiltonian derivative must be Hermitian')
    other = np.arange(n) != band_index
    gaps = energies[..., band_index, None] - energies[..., other]
    if np.any(np.abs(gaps) <= gap_tol):
        raise ValueError('Degenerate or insufficiently isolated band: spectral derivative undefined')
    return vectors, dH, other, gaps


def spectral_projector_derivative(energies, vectors, dH, band_index, gap_tol=1e-10):
    """Return dP_n = sum_m!=n (P_m dH P_n + P_n dH P_m)/(E_n-E_m).

    The input vectors must be orthonormal eigenvectors of the Hermitian H.
    Isolation is checked for the requested band at every batch point. An
    unrelated degenerate subspace does not invalidate an isolated P_n.
    """
    vectors, dH, other, gaps = _spectral_inputs(energies, vectors, dH, band_index, gap_tol)
    vn = vectors[..., :, band_index]
    vm = vectors[..., :, other]
    couplings = np.einsum('...im,...ij,...j->...m', vm.conj(), dH, vn)
    tangent = np.einsum('...im,...m->...i', vm, couplings/gaps)
    half = tangent[..., :, None] * vn.conj()[..., None, :]
    return half + np.swapaxes(half.conj(), -1, -2)


def quantum_metric_from_projector_derivatives(dP_i, dP_j):
    """Conventional band metric Re Tr[dP_i dP_j]/2."""
    return .5*np.einsum('...ij,...ji->...', dP_i, dP_j).real


def berry_curvature_from_projector_derivatives(projector,dP_i,dP_j):
    """Omega_ij = i Tr(P [dP_i,dP_j]), with A_i=i<u|partial_i u>.

    This convention is -2 Im <partial_i u|(1-P)|partial_j u>.
    It is a geometric primitive only; no response or spectral coefficient enters.
    """
    p,a,b=map(np.asarray,(projector,dP_i,dP_j))
    return (1j*np.einsum('...ij,...ji->...',p,a@b-b@a)).real


def quantum_metric_from_interband_matrix_elements(energies, vectors, dH_i, dH_j,
                                                 band_index, gap_tol=1e-10):
    """Independent matrix-element implementation, without forming dP."""
    vectors, dH_i, other, gaps = _spectral_inputs(energies, vectors, dH_i, band_index, gap_tol)
    _, dH_j, _, _ = _spectral_inputs(energies, vectors, dH_j, band_index, gap_tol)
    adjoint = np.swapaxes(vectors.conj(), -1, -2)
    ki = adjoint @ dH_i @ vectors
    kj = adjoint @ dH_j @ vectors
    terms = ki[..., band_index, other]*kj[..., other, band_index]/gaps**2
    return np.sum(terms, axis=-1).real
