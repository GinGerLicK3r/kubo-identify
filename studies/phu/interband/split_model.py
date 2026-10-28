"""Unoccupied-split Hamiltonians for the T3 invariance test (Phase 3b; addendum M6, T3).

H'[k] = sum_{nu occ} eps^nu[k] P^nu[k] + P^u[k] M[k] P^u[k] + E0 P^u[k],   P^u = 1 - sum_{nu occ} P^nu,
with M a random smooth Fourier Hermitian matrix. Every occupied projector and energy is kept exactly; the
unoccupied subspace is kept as a whole but split into new bands. The jets of H' follow exactly from the band jets
of H (multiband_jets, order + 1) and the analytic jets of M, by the Leibniz rule. Then band_jets(H') gives every
band of H' (occupied bands first, since E0 puts the unoccupied block above them).
"""
import itertools
import numpy as np
from qgeom.geometry.multiband_jets import model_band_jets, band_jets, leibniz_splits
from qgeom.geometry.projector_jets import model_jets, multi_indices
from multiband_model import random_parameters, build


def triple_leibniz(A, B, C, index):
    total = 0
    for a, rest in leibniz_splits(index):
        for b, c in leibniz_splits(rest):
            total = total+A[tuple(sorted(a))]@B[tuple(sorted(b))]@C[tuple(sorted(c))]
    return total


def split_context(model, k, occ, order, seed, e0_margin=2.0, min_gap=0.05, tries=20):
    """Band jets of H' at momenta k (occupied bands of H' first, in the order of occ), and the M parameters."""
    d = model.metadata.dimensionality
    base = model_band_jets(model, k, order+1)
    n = base['bands']
    rng = np.random.default_rng(seed)
    indices = [()]+multi_indices(d, order+1)
    eye = np.eye(n)
    Pocc = {I: sum(base['P'][b][I] for b in occ) for I in indices}
    Pu = {I: (eye if I == () else 0*eye)-Pocc[I] for I in indices}
    occ_part = {I: sum(base['eps'][b][a][..., None, None]*base['P'][b][c] for b in occ for a, c in leibniz_splits(I))
                for I in indices}
    e_occ_max = max(float(base['eps'][b][()].max()) for b in occ)
    for _ in range(tries):
        mp = random_parameters(rng, n, d, 0.5*(n-1), 0.3)
        M = model_jets(build(mp), k, {}, multi_indices(d, order+1))
        E0 = e_occ_max+e0_margin+float(np.abs(M[()]).sum(-1).max())
        hj = {I: occ_part[I]+triple_leibniz(Pu, M, Pu, I)+E0*Pu[I] for I in indices}
        e, u = np.linalg.eigh(hj[()])
        if (e[..., 1:]-e[..., :-1]).min() > min_gap:
            ctx = band_jets(hj, e, u, d, order)
            return ctx, dict(E0=E0, min_gap=float((e[..., 1:]-e[..., :-1]).min()))
    raise RuntimeError('no non-degenerate split found')


def subspace_context(model, k, occ, order, seed, min_gap=0.05, tries=20):
    """C2 test S4: keep only the occupied subspace P_occ[k] (not its bands or energies):
    H' = P_occ M1 P_occ + P^u (M2 + E0) P^u with random smooth Fourier M1, M2; E0 puts the unoccupied block above."""
    d = model.metadata.dimensionality
    base = model_band_jets(model, k, order+1)
    n = base['bands']
    rng = np.random.default_rng(seed)
    indices = [()]+multi_indices(d, order+1)
    eye = np.eye(n)
    Pocc = {I: sum(base['P'][b][I] for b in occ) for I in indices}
    Pu = {I: (eye if I == () else 0*eye)-Pocc[I] for I in indices}
    for _ in range(tries):
        M1 = model_jets(build(random_parameters(rng, n, d, 0.5*(n-1), 0.3)), k, {}, multi_indices(d, order+1))
        M2 = model_jets(build(random_parameters(rng, n, d, 0.5*(n-1), 0.3)), k, {}, multi_indices(d, order+1))
        E0 = 2.0+float(np.abs(M1[()]).sum(-1).max()+np.abs(M2[()]).sum(-1).max())
        hj = {I: triple_leibniz(Pocc, M1, Pocc, I)+triple_leibniz(Pu, M2, Pu, I)+E0*Pu[I] for I in indices}
        e, u = np.linalg.eigh(hj[()])
        if (e[..., 1:]-e[..., :-1]).min() > min_gap:
            return band_jets(hj, e, u, d, order), dict(E0=E0, min_gap=float((e[..., 1:]-e[..., :-1]).min()))
    raise RuntimeError('no non-degenerate split found')
